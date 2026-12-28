"""Read checked display files through the existing SSH session without a disk cache."""
import io
import json
import re
import shlex
import subprocess
from pathlib import Path, PurePosixPath
from threading import BoundedSemaphore
from types import SimpleNamespace

from .supercomputer_ssh import SupercomputerSSH


IDENTIFIER = r'[A-Za-z0-9][A-Za-z0-9_.-]{0,119}'
CONFIG = Path('.local/supercomputer_results.json')
READ_BLOCK = 1024 * 1024
# IGV opens several tracks in parallel. Leave channels available for job polling.
READ_SLOTS = BoundedSemaphore(5)
REMOTE_INDEX = 'remote-index.json'


def read_index(path):
    if path.resolve() != path or path.stat().st_size > 8 * 1024 * 1024:
        raise ValueError('超算结果索引无效')
    data = json.loads(path.read_text(encoding='utf-8'))
    if not isinstance(data, dict) or not isinstance(data.get('files'), dict):
        raise ValueError('超算结果索引无效')
    return data


def relative_path(value):
    if not isinstance(value, str):
        raise ValueError('超算产物需要使用结果目录内的相对路径')
    path = PurePosixPath(value)
    if (path.as_posix() != value or path.is_absolute() or not path.parts
            or any(not re.fullmatch(IDENTIFIER, part) for part in path.parts)):
        raise ValueError('超算产物需要使用结果目录内的相对路径')
    return value


def configured_path(value):
    if not isinstance(value, str):
        raise ValueError('请填写超算上的目录路径。')
    try:
        relative_path(value.removeprefix('/'))
    except ValueError:
        raise ValueError('超算配置需使用规范的绝对路径或登录目录下的相对路径。') from None
    return value


def read_config(root):
    try:
        config = json.loads((root / CONFIG).read_text(encoding='utf-8'))
    except (UnicodeError, json.JSONDecodeError):
        raise ValueError('本机超算配置不是有效的 JSON，请检查 .local/supercomputer_results.json。') from None
    if not isinstance(config, dict):
        raise ValueError('本机超算配置需要一个 JSON 对象。')
    return config


def delivery_directories(config):
    main = configured_path(config.get('directory'))
    others = config.get('additional_deliveries', [])
    if not isinstance(others, list):
        raise ValueError('additional_deliveries 需要填写一组完整交付目录。')
    return tuple(dict.fromkeys([main, *(configured_path(path) for path in others)]))


def task_directory(config):
    source = PurePosixPath(configured_path(config.get('directory')))
    project = source.parent
    settings = config.get('rerun')
    if (len(source.parts) - int(source.is_absolute()) >= 3 and source.name == 'results'
            and isinstance(settings, dict)):
        expected = str(project.with_name(project.name + '_agent_reruns'))
        if settings.get('directory') == expected:
            return expected
    return None


class RemoteFileUnavailable(ValueError):
    """The registered remote file is unavailable."""


class SSHUnavailable(RemoteFileUnavailable):
    """The registered SSH session can be re-established."""


class RemoteDirectory(SupercomputerSSH):
    def __init__(self, root, directory, folder=''):
        super().__init__(root)
        self.directory = configured_path(directory)
        if folder and not re.fullmatch(IDENTIFIER, folder):
            raise ValueError('超算交付包目录名无效')
        self.folder = folder

    def command(self, script):
        directory = shlex.quote(self.directory)
        if not self.directory.startswith('/'):
            directory = f'"$HOME"/{directory}'
        enter = f'set -eu; export LC_ALL=C; cd -P -- {directory}; '
        if self.folder:
            folder = shlex.quote(self.folder)
            enter += f'subdir=$(realpath -e -- {folder}); test "$subdir" = "$PWD"/{folder}; cd -- "$subdir"; '
        return self.arguments(['-T', '-S', str(self.socket), '-o', 'ControlMaster=no',
                               '-o', 'ProxyCommand=false', '-o', 'BatchMode=yes',
                               '-o', 'ForwardAgent=no', '-o', 'ForwardX11=no']) + [enter + script]

    def execute(self, script, *, timeout, data=None, stream=None):
        command = self.command(script)
        if self.native:
            from .native_ssh import execute
            return execute(self.session_key, command[-1], timeout=timeout, data=data, stream=stream)
        return subprocess.run(command, input=data, stdout=subprocess.PIPE if stream is None else stream,
                              stderr=subprocess.PIPE, timeout=timeout)

    def source_record(self):
        return {'directory': self.directory, 'folder': self.folder, 'ssh_identity': self.identity}

    @classmethod
    def from_record(cls, root, record):
        try:
            config = read_config(root)
            base, *extra = delivery_directories(config)
            remote = cls(root, record['directory'], record.get('folder', ''))
            identity = record['ssh_identity']
        except (OSError, ValueError, KeyError, TypeError) as exc:
            raise RemoteFileUnavailable('请检查本机登记的超算结果目录。') from exc
        if remote.directory != base:
            tasks = task_directory(config)
            from_task = tasks and re.fullmatch(rf'{re.escape(tasks)}/run-[0-9a-f]{{12}}(?:/results)?', remote.directory)
            if remote.folder or not (remote.directory in extra or from_task):
                raise RemoteFileUnavailable('远端结果目录超出当前配置。')
        if remote.identity != identity:
            raise RemoteFileUnavailable('请切回登记结果时使用的 SSH 账号。')
        return remote

    def read_only(self, script, *, timeout, error):
        try:
            with READ_SLOTS:
                result = self.execute(script, timeout=timeout)
        except (OSError, subprocess.TimeoutExpired) as exc:
            raise SSHUnavailable('暂时无法读取超算，请检查 SSH 连接。') from exc
        if result.returncode == 255:
            raise SSHUnavailable('请先连接超算 SSH，再读取远端文件。')
        if result.returncode:
            raise RemoteFileUnavailable(error)
        return result.stdout

    def verify_files(self, files):
        if not files:
            return {}
        words = []
        for name, item in files.items():
            relative_path(name)
            if (type(item['bytes']) is not int or item['bytes'] < 0
                    or not re.fullmatch('[0-9a-f]{64}', item['sha256'])):
                raise ValueError('超算文件清单的大小或校验值无效')
            words.extend((name, str(item['bytes']), item['sha256']))
        script = (
            f'set -- {shlex.join(words)}; '
            'while [ "$#" -gt 0 ]; do name=$1; size=$2; checksum=$3; shift 3; '
            'file=$(realpath -e -- "$name"); test "$file" = "$PWD/$name"; test -f "$file"; '
            'stamp=$(stat -c "%s:%d:%i:%y" -- "$file"); test "${stamp%%:*}" = "$size"; '
            'digest=$(sha256sum -- "$file"); test "${digest%% *}" = "$checksum"; '
            'test "$(stat -c "%s:%d:%i:%y" -- "$file")" = "$stamp"; '
            'printf "%s\\t%s\\n" "$name" "$stamp"; done'
        )
        # Whole aligned libraries can require more than three minutes to hash on busy storage.
        size = sum(item['bytes'] for item in files.values())
        timeout = min(1800, max(180, 60 + size // (8 * 1024 * 1024)))
        raw = self.read_only(script, timeout=timeout, error='超算展示文件未通过校验。请检查交付版本和文件大小。')
        stamps = dict(line.split('\t', 1) for line in raw.decode('utf-8').splitlines())
        if stamps.keys() != files.keys():
            raise ValueError('超算文件校验结果不完整')
        return {name: {**item, 'stamp': stamps[name]} for name, item in files.items()}

    def read_range(self, name, stamp, offset, length):
        if type(offset) is not int or type(length) is not int or offset < 0 or not 0 <= length <= READ_BLOCK:
            raise ValueError('超算文件读取范围无效')
        name, stamp = shlex.quote(relative_path(name)), shlex.quote(stamp)
        assert_version = (
            f'file=$(realpath -e -- {name}); test "$file" = "$PWD"/{name}; test -f "$file"; '
            f'test "$(stat -c "%s:%d:%i:%y" -- "$file")" = {stamp}'
        )
        script = assert_version
        if length:
            script += (f'; dd if="$file" iflag=skip_bytes,count_bytes skip={offset} count={length} status=none; '
                       f'test "$(stat -c "%s:%d:%i:%y" -- "$file")" = {stamp}')
        data = self.read_only(script, timeout=35, error='远端文件已变化或不可读，请重新核对交付包。')
        if len(data) != length:
            raise RemoteFileUnavailable('远端文件读取不完整。')
        return data


class RemoteFile:
    def __init__(self, directory, name, record):
        self.directory = directory
        self.relative = relative_path(name)
        self.name = PurePosixPath(name).name
        self.suffix = PurePosixPath(name).suffix
        self.size = record['bytes']
        self.stamp = record['stamp']
        if (type(self.size) is not int or self.size < 0 or not isinstance(self.stamp, str)
                or not self.stamp.startswith(f'{self.size}:') or len(self.stamp) > 140):
            raise ValueError('已登记的超算文件版本无效')

    def stat(self):
        return SimpleNamespace(st_size=self.size)

    def read_range(self, offset, length):
        if offset + length > self.size:
            raise ValueError('读取范围超出远端文件大小')
        return self.directory.read_range(self.relative, self.stamp, offset, length)

    def open(self, mode='r', *, encoding=None, newline=None, block_size=READ_BLOCK):
        if mode not in ('r', 'rt', 'rb'):
            raise ValueError('超算结果文件通过只读方式打开')
        if type(block_size) is not int or not 1 <= block_size <= READ_BLOCK:
            raise ValueError('远端文件读取块大小无效')
        stream = io.BufferedReader(RemoteReader(self, block_size), buffer_size=block_size)
        return stream if mode == 'rb' else io.TextIOWrapper(stream, encoding=encoding, newline=newline)

    def read_text(self, *, encoding):
        with self.open(encoding=encoding) as stream:
            return stream.read()


class RemoteReader(io.RawIOBase):
    def __init__(self, file, block_size=READ_BLOCK):
        super().__init__()
        self.file = file
        self.block_size = block_size
        self.offset = 0
        self.block_start = 0
        self.block = b''

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.offset

    def seek(self, offset, whence=io.SEEK_SET):
        start = {io.SEEK_SET: 0, io.SEEK_CUR: self.offset, io.SEEK_END: self.file.size}[whence]
        if start + offset < 0:
            raise OSError('超算文件偏移无效')
        self.offset = start + offset
        return self.offset

    def readinto(self, buffer):
        if not len(buffer) or self.offset >= self.file.size:
            return 0
        if not self.block_start <= self.offset < self.block_start + len(self.block):
            self.block_start = self.offset // self.block_size * self.block_size
            wanted = min(self.block_size, self.file.size - self.block_start)
            self.block = self.file.read_range(self.block_start, wanted)
        start = self.offset - self.block_start
        length = min(len(buffer), len(self.block) - start)
        buffer[:length] = memoryview(self.block)[start:start + length]
        self.offset += length
        return length
