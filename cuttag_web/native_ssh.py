"""Authenticated SSH channels for the portable Windows workbench."""
import base64
import hashlib
import io
import json
import socket
import subprocess
import threading
import time

import paramiko


_sessions = {}
_lock = threading.Lock()


def team_endpoint(root):
    path = root / '.local/windows_server.json'
    if not path.is_file():
        return {}
    if path.resolve() != path or path.stat().st_size > 4096:
        raise ValueError('团队超算配置文件无效。')
    value = json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(value, dict) or not isinstance(value.get('fingerprints'), list):
        raise ValueError('团队超算配置缺少服务器指纹。')
    return value


def control(key, action):
    with _lock:
        transport = _sessions.get(key)
        if transport is None:
            return False
        if action == 'check' and transport.is_active() and transport.is_authenticated():
            return True
        _sessions.pop(key)
    transport.close()
    return action == 'exit'


def connect(root, key, settings, ask, stopped, deadline):
    team = team_endpoint(root)
    if not settings or (settings['hostname'], settings['port']) != (team.get('hostname'), team.get('port')):
        raise ValueError('此工作台需要团队提供的超算地址和指纹。请检查部署包。')
    with socket.create_connection((settings['hostname'], settings['port']), timeout=10) as sock:
        # Transport owns its socket after a successful login.
        transport = paramiko.Transport(sock.dup())
    transport.auth_timeout = max(1, deadline - time.monotonic())
    def answers(_title, _instructions, prompts):
        return [ask(prompt) for prompt, _echo in prompts]
    try:
        transport.start_client(timeout=12)
        host_key = transport.get_remote_server_key()
        signature = base64.b64encode(hashlib.sha256(host_key.asbytes()).digest()).decode().rstrip('=')
        if 'SHA256:' + signature not in team['fingerprints']:
            raise ValueError('服务器指纹与团队记录不符。请联系超算管理员核对。')
        user = settings['user']
        try:
            methods = transport.auth_none(user)
        except paramiko.BadAuthenticationType as exc:
            methods = exc.allowed_types
        for _ in range(3):
            if stopped.is_set() or time.monotonic() >= deadline:
                raise ValueError('超算登录已结束，请重新连接。')
            if transport.is_authenticated():
                break
            if 'keyboard-interactive' in methods:
                methods = transport.auth_interactive(user, answers)
            elif 'password' in methods:
                methods = transport.auth_password(user, ask('Password:'), fallback=False)
            else:
                raise ValueError('此账号需要其他登录方式，请与超算管理员确认。')
        if not transport.is_authenticated() or stopped.is_set():
            raise ValueError('超算验证未完成，请重新连接。')
        transport.set_keepalive(30)
        with _lock:
            previous = _sessions.get(key)
            _sessions[key] = transport
        if previous is not None:
            previous.close()
    except BaseException:
        transport.close()
        raise


def execute(key, command, *, timeout, data=None, stream=None):
    with _lock:
        transport = _sessions.get(key)
    if transport is None or not transport.is_authenticated():
        return subprocess.CompletedProcess([], 255, b'', b'')
    output = io.BytesIO() if stream is None else stream
    error = io.BytesIO()
    expired = threading.Event()
    def abort():
        expired.set()
        channel.close()
    try:
        with transport.open_session(timeout=timeout) as channel:
            timer = threading.Timer(timeout, abort)
            timer.daemon = True
            timer.start()
            try:
                channel.exec_command(command)
                remaining = memoryview(data or b'')
                sent_eof = False
                while True:
                    if expired.is_set():
                        raise subprocess.TimeoutExpired('SSH', timeout)
                    if remaining and channel.send_ready():
                        remaining = remaining[channel.send(remaining[:32768].tobytes()):]
                    if not remaining and not sent_eof:
                        channel.shutdown_write()
                        sent_eof = True
                    progress = False
                    if channel.recv_ready():
                        output.write(channel.recv(65536))
                        progress = True
                    if channel.recv_stderr_ready():
                        error.write(channel.recv_stderr(65536))
                        progress = True
                    if not progress:
                        if (channel.eof_received or channel.closed) and channel.exit_status_ready():
                            break
                        time.sleep(.01)
                status = channel.recv_exit_status()
            finally:
                timer.cancel()
    except (EOFError, OSError, paramiko.SSHException):
        if expired.is_set():
            raise subprocess.TimeoutExpired('SSH', timeout) from None
        return subprocess.CompletedProcess([], 255, b'', b'')
    return subprocess.CompletedProcess([], status if status >= 0 else 255,
                                       output.getvalue() if stream is None else None, error.getvalue())
