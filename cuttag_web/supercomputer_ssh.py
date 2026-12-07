"""Workbench-owned SSH settings and multiplexed connections."""

import hashlib
import ipaddress
import json
import os
import re
import shlex
import stat
import subprocess
import tempfile
from pathlib import Path


SSH_SETTINGS = Path('.local/supercomputer_ssh.json')
SOCKET = Path('.local/ssh/cuttag-results.sock')
SSH_HOST = 'cuttag'
FIELDS = ('host', 'hostname', 'user', 'port')
# macOS has a 104-byte Unix socket address. OpenSSH appends a temp suffix
# before replacing its final control socket.
CONTROL_PATH_LIMIT = 85


def checked_settings(settings):
    if not isinstance(settings, dict) or set(settings) != set(FIELDS):
        raise ValueError('SSH 配置需要 HostName 和 User，可填写 Host 和 Port。')
    host, hostname, user, port = (settings[key] for key in FIELDS)
    name = r'[A-Za-z0-9][A-Za-z0-9_.-]{0,119}'
    if (not isinstance(host, str) or not re.fullmatch(name, host)
            or not isinstance(user, str) or not re.fullmatch(r'[A-Za-z0-9_][A-Za-z0-9_.-]{0,119}', user)
            or not isinstance(hostname, str) or type(port) is not int or not 1 <= port <= 65535):
        raise ValueError('请核对 SSH 配置中的别名、主机、用户名和端口。')
    if ':' in hostname:
        try:
            hostname = str(ipaddress.IPv6Address(hostname.removeprefix('[').removesuffix(']')))
        except ValueError:
            raise ValueError('SSH 主机地址无效。') from None
        if '%' in hostname:
            raise ValueError('SSH 主机地址无效。')
    elif not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9.-]{0,252}', hostname):
        raise ValueError('SSH 主机地址无效。')
    return {'host': host, 'hostname': hostname.lower(), 'user': user, 'port': port}


def parse_ssh_config(text):
    if not isinstance(text, str) or len(text) > 2000:
        raise ValueError('请填写一段 SSH 配置。')
    fields = {}
    for line in text.splitlines():
        line = re.sub(r'^(\s*[A-Za-z]+)\s*=\s*', r'\1 ', line)
        try:
            tokens = shlex.split(line, comments=True)
        except ValueError:
            raise ValueError('SSH 配置的引号未闭合。') from None
        if not tokens:
            continue
        key = tokens[0].lower()
        if len(tokens) != 2 or key not in FIELDS or key in fields:
            raise ValueError('请填写一组 Host、HostName、User 和 Port，每项一个值。')
        fields[key] = tokens[1]
    port = fields.pop('port', '22')
    if not re.fullmatch(r'[0-9]{1,5}', port):
        raise ValueError('SSH 端口应为 1 至 65535。')
    return checked_settings({'host': SSH_HOST, **fields, 'port': int(port)})


def config_text(settings):
    return (f"Host {settings['host']}\n    HostName {settings['hostname']}\n"
            f"    User {settings['user']}\n    Port {settings['port']}")


def legacy_ssh_settings():
    config = subprocess.run(['ssh', '-G', '-T', SSH_HOST], check=True, capture_output=True, text=True, timeout=5)
    fields = dict(line.split(maxsplit=1) for line in config.stdout.splitlines() if ' ' in line)
    return checked_settings({'host': SSH_HOST, 'hostname': fields['hostname'],
                             'user': fields['user'], 'port': int(fields['port'])})


def read_ssh_settings(root):
    path = root / SSH_SETTINGS
    if path.resolve() != path:
        raise ValueError('本机 SSH 配置路径越界。')
    if not path.exists():
        return None
    if path.stat().st_size > 4096:
        raise ValueError('本机 SSH 配置文件超出大小限制。')
    return checked_settings(json.loads(path.read_text(encoding='utf-8')))


def save_ssh_settings(root, settings):
    settings = checked_settings(settings)
    path = root / SSH_SETTINGS
    if path.resolve() != path:
        raise ValueError('本机 SSH 配置路径越界。')
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile('w', encoding='utf-8', prefix='.ssh-', dir=path.parent, delete=False) as stream:
        temporary = Path(stream.name)
        try:
            json.dump(settings, stream, ensure_ascii=False)
            stream.write('\n')
            stream.close()
            temporary.replace(path)
        finally:
            temporary.unlink(missing_ok=True)


class SupercomputerSSH:
    def __init__(self, root):
        self.settings = read_ssh_settings(root)
        self.identity = 'legacy'
        if self.settings:
            endpoint = [self.settings[key] for key in ('hostname', 'user', 'port')]
            self.identity = hashlib.sha256(json.dumps(endpoint).encode()).hexdigest()[:16]
        self.socket = root / SOCKET if not self.settings else root / SOCKET.parent / f's{self.identity}'
        self.native = os.name == 'nt'
        self.session_key = (root, self.identity)
        if self.native:
            return
        if len(os.fsencode(self.socket)) > CONTROL_PATH_LIMIT or '%' in str(self.socket):
            fingerprint = hashlib.sha256(os.fsencode(root)).hexdigest()[:16]
            directory = Path('/tmp').resolve() / f'cuttag-{os.getuid()}-{fingerprint}'
            directory.mkdir(mode=0o700, exist_ok=True)
            info = directory.lstat()
            if not stat.S_ISDIR(info.st_mode) or info.st_uid != os.getuid() or info.st_mode & 0o077:
                raise ValueError('本机 SSH 会话目录的所有者或权限不符。')
            self.socket = directory / self.socket.name

    def arguments(self, options):
        if not self.settings:
            return ['ssh', *options, SSH_HOST]
        return ['ssh', '-F', '/dev/null', *options, '-p', str(self.settings['port']),
                '-l', self.settings['user'], self.settings['hostname']]

    def connected(self):
        return (self.native or self.socket.is_socket()) and self.control('check')

    def control(self, action):
        if self.native:
            from .native_ssh import control
            return control(self.session_key, action)
        return subprocess.run(
            self.arguments(['-S', str(self.socket), '-O', action]),
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=5,
        ).returncode == 0

    def prepare_socket(self):
        if self.native:
            if not self.settings:
                raise ValueError('请先填写自己的超算用户名。')
            return
        if self.socket.parent.resolve() != self.socket.parent or self.socket.is_symlink():
            raise ValueError('SSH 会话目录路径越界')
        self.socket.parent.mkdir(mode=0o700, parents=True, exist_ok=True)

    def login_command(self):
        return self.arguments([
            '-MNTf', '-S', str(self.socket), '-o', 'ControlPersist=30m',
            '-o', 'ServerAliveInterval=30', '-o', 'ServerAliveCountMax=2',
            '-o', 'ConnectTimeout=10', '-o', 'ConnectionAttempts=1',
            '-o', 'StrictHostKeyChecking=yes', '-o', 'UpdateHostKeys=no',
            '-o', 'ForwardAgent=no', '-o', 'ForwardX11=no',
            '-o', 'ClearAllForwardings=yes', '-o', 'PermitLocalCommand=no',
            '-o', 'BatchMode=no',
        ])

    def connect(self):
        self.prepare_socket()
        if self.control('check'):
            return
        result = subprocess.run(self.login_command())
        if result.returncode or not self.control('check'):
            raise ValueError('超算登录未完成')
