"""Answer OpenSSH authentication prompts from the local workbench."""

import os
import re
import secrets
import shlex
import socket
import subprocess
import tempfile
import threading
import time
from pathlib import Path

from .supercomputer_ssh import SSH_HOST, SupercomputerSSH, legacy_ssh_settings, save_ssh_settings


ASKPASS = Path(__file__).resolve().parents[1] / 'tools' / 'ssh_askpass.py'
LOGIN_TIMEOUT = 180
SSH_FORMAT = '填写 ssh cuttag，或填写 ssh 用户名@主机 -p 端口。'


def validate_destination(command, settings=None):
    if not isinstance(command, str) or len(command) > 400:
        raise ValueError(SSH_FORMAT)
    try:
        args = shlex.split(command)
    except ValueError:
        raise ValueError(SSH_FORMAT) from None
    if len(args) == 2 and args[0] == 'ssh':
        destination, port = args[1], None
    elif len(args) == 4 and args[0] == 'ssh' and args[1] == '-p':
        destination, port = args[3], args[2]
    elif len(args) == 4 and args[0] == 'ssh' and args[2] == '-p':
        destination, port = args[1], args[3]
    else:
        raise ValueError(SSH_FORMAT)
    match = re.fullmatch(r'(?:(?P<user>[A-Za-z0-9_][A-Za-z0-9_.-]*)@)?(?P<host>[A-Za-z0-9][A-Za-z0-9.-]*)',
                         destination)
    if not match or (port is not None and (not re.fullmatch(r'[0-9]{1,5}', port) or not 1 <= int(port) <= 65535)):
        raise ValueError(SSH_FORMAT)
    user, host = match.group('user', 'host')
    alias = host.lower() == (settings['host'].lower() if settings else SSH_HOST)
    if alias and user is None and port is None:
        return
    try:
        expected = settings or legacy_ssh_settings()
        expected_host = expected['hostname'].rstrip('.')
        expected_user = expected['user']
        expected_port = expected['port']
    except (OSError, ValueError, KeyError, subprocess.SubprocessError):
        raise ValueError('无法读取本机的 cuttag SSH 配置。') from None
    if ((not alias and host.lower().rstrip('.') != expected_host)
            or (user or (expected_user if alias else '')) != expected_user
            or (int(port) if port is not None else expected_port if alias else 22) != expected_port):
        raise ValueError('SSH 命令需与工作台中的主机、用户名和端口一致。')


def prompt_kind(prompt):
    if re.search(r'verification[ -]*code|one[ -]*time|passcode|\botp\b|验证码|动态密码|令牌', prompt, re.I):
        return 'code'
    if re.search(r'passphrase', prompt, re.I):
        return 'passphrase'
    if re.search(r'password|密码', prompt, re.I):
        return 'password'
    return None


class SupercomputerLogin:
    def __init__(self, root):
        self.root = root
        self.condition = threading.Condition()
        self.stop = threading.Event()
        self.worker = None
        self.phase = 'idle'
        self.message = ''
        self.prompt = None
        self.answer = None

    def status(self):
        with self.condition:
            return {'phase': self.phase, 'message': self.message, 'prompt': self.prompt}

    def configure(self, settings):
        with self.condition:
            if self.worker:
                raise ValueError('请完成或取消当前 SSH 登录，再保存配置。')
            try:
                old = SupercomputerSSH(self.root)
                save_ssh_settings(self.root, settings)
                if old.native and old.settings != settings:
                    old.control('exit')
            except OSError:
                raise ValueError('本机 SSH 配置暂时无法保存。') from None
            self.phase, self.message = 'idle', ''

    def disconnect(self):
        with self.condition:
            if self.worker:
                raise ValueError('请先取消当前 SSH 登录。')
            try:
                remote = SupercomputerSSH(self.root)
                if remote.connected() and not remote.control('exit'):
                    raise ValueError('SSH 会话暂时无法断开。')
            except (OSError, subprocess.SubprocessError):
                raise ValueError('SSH 会话暂时无法断开。') from None
            self.phase, self.message = 'idle', ''
            return self.status()

    def start(self, command=None):
        with self.condition:
            if self.worker:
                raise ValueError('已有一次 SSH 登录正在进行。')
            try:
                remote = SupercomputerSSH(self.root)
                if command is not None:
                    validate_destination(command, remote.settings)
                remote.prepare_socket()
                if remote.connected():
                    self.phase, self.message = 'connected', ''
                    return self.status()
            except (OSError, KeyError, TypeError, subprocess.SubprocessError):
                raise ValueError('无法准备本机 SSH 会话，请核对超算接入配置。') from None
            self.stop.clear()
            self.phase, self.message = 'connecting', ''
            self.worker = threading.Thread(target=self._run, args=(remote,), daemon=True)
            self.worker.start()
            return self.status()

    def respond(self, prompt_id, response):
        if not isinstance(response, str) or not 1 <= len(response) <= 1024 or any(char in response for char in '\r\n\0'):
            raise ValueError('请输入当前 SSH 验证所需的内容。')
        try:
            encoded = response.encode('utf-8')
        except UnicodeEncodeError:
            raise ValueError('SSH 验证输入格式无效。') from None
        if len(encoded) > 1024:
            raise ValueError('SSH 验证输入过长。')
        with self.condition:
            if not self.prompt or self.prompt['id'] != prompt_id:
                raise ValueError('这次验证已结束，请按当前 SSH 提示操作。')
            self.answer = encoded
            self.prompt = None
            self.phase = 'connecting'
            self.condition.notify_all()
            return self.status()

    def cancel(self):
        with self.condition:
            if self.worker:
                self.stop.set()
                self.answer = self.prompt = None
                self.phase, self.message = 'cancelling', ''
                self.condition.notify_all()
            return self.status()

    def _wait_for_answer(self, kind, process, deadline):
        with self.condition:
            if self.stop.is_set():
                return None
            self.phase = 'waiting'
            self.prompt = {'id': secrets.token_hex(12), 'kind': kind}
            while not self.stop.is_set() and self.answer is None and (process is None or process.poll() is None):
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    break
                self.condition.wait(min(remaining, .25))
            answer, self.answer = self.answer, None
            self.prompt = None
            if not self.stop.is_set():
                self.phase = 'connecting'
            return answer

    def _authenticate(self, remote, deadline):
        unsupported = False
        with tempfile.TemporaryDirectory(prefix='login-', dir=remote.socket.parent) as directory:
            address = str(Path(directory) / 'prompt')
            with socket.socket(socket.AF_UNIX, socket.SOCK_STREAM) as listener:
                listener.bind(address)
                listener.listen(1)
                listener.settimeout(.25)
                env = {key: os.environ[key] for key in ('PATH', 'HOME', 'USER', 'LOGNAME', 'SSH_AUTH_SOCK') if key in os.environ}
                env.update(SSH_ASKPASS=str(ASKPASS), SSH_ASKPASS_REQUIRE='force', CUTTAG_SSH_PROMPT_SOCKET=address)
                process = subprocess.Popen(remote.login_command(), stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                                           stderr=subprocess.DEVNULL, env=env, start_new_session=True)
                try:
                    while process.poll() is None and not self.stop.is_set() and time.monotonic() < deadline:
                        try:
                            client, _ = listener.accept()
                        except socket.timeout:
                            continue
                        try:
                            with client:
                                client.settimeout(1)
                                with client.makefile('rb') as stream:
                                    prompt = stream.read(2048).decode('utf-8', errors='replace')
                                kind = prompt_kind(prompt)
                                if not kind:
                                    unsupported = True
                                    continue
                                answer = self._wait_for_answer(kind, process, deadline)
                                if answer is not None and not self.stop.is_set():
                                    client.sendall(answer)
                                del answer
                        except (BrokenPipeError, ConnectionResetError, socket.timeout):
                            continue
                finally:
                    if process.poll() is None:
                        process.terminate()
                        try:
                            process.wait(timeout=2)
                        except subprocess.TimeoutExpired:
                            process.kill()
                            process.wait()
        return unsupported

    def _run(self, remote):
        deadline = time.monotonic() + LOGIN_TIMEOUT
        phase, message = 'failed', 'SSH 登录未完成。请核对认证信息、网络或主机指纹。'
        try:
            if remote.native:
                from . import native_ssh
                def ask(prompt):
                    kind = prompt_kind(prompt)
                    if not kind:
                        raise ValueError('超算要求额外的验证方式，请联系管理员。')
                    answer = self._wait_for_answer(kind, None, deadline)
                    if answer is None:
                        raise ValueError('超算登录已结束，请重新连接。')
                    return answer.decode('utf-8')
                try:
                    native_ssh.connect(self.root, remote.session_key, remote.settings, ask, self.stop, deadline)
                except (EOFError, native_ssh.paramiko.SSHException):
                    raise ValueError('超算验证未通过，请核对密码、验证码及网络后重新连接。') from None
                unsupported = False
            else:
                unsupported = self._authenticate(remote, deadline)
            if not self.stop.is_set() and remote.connected():
                phase, message = 'connected', ''
            elif time.monotonic() >= deadline:
                message = 'SSH 登录已超时，请重新连接。'
            elif unsupported:
                message = '此 SSH 验证提示需在终端处理。'
        except ValueError as exc:
            message = str(exc)
        except (OSError, subprocess.SubprocessError):
            message = '本机 SSH 登录未完成，请重试或用终端查看连接。'
        finally:
            with self.condition:
                if self.stop.is_set():
                    phase, message = 'cancelled', '已取消 SSH 登录。'
                self.phase, self.message = phase, message
                self.answer = self.prompt = self.worker = None
