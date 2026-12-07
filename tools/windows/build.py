"""Build the public Windows x64 application from the checked-out Git revision."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import subprocess
import urllib.request
import zipfile


ROOT = Path(__file__).resolve().parents[2]
LAUNCHER = """@echo off
chcp 65001 >nul
cd /d "%~dp0"
if not exist "runtime\\python.exe" (
  echo 请先右键点击完整的 Windows 工作台压缩包，选择“全部解压”，再打开本文件。
  pause
  exit /b 1
)
set "workbench_mode="
if not exist ".local\\windows_server.json" if not exist ".local\\supercomputer_results.json" set "workbench_mode=--demo"
"runtime\\python.exe" -B -X utf8 app.py --desktop %workbench_mode% %*
set "workbench_status=%errorlevel%"
if not "%workbench_status%"=="0" pause
exit /b %workbench_status%
"""


def build(output):
    source = subprocess.check_output(['git', 'archive', '--format=zip', 'HEAD', '--', 'app.py',
                                      'cuttag_web', 'tools', 'web/dist', 'examples'], cwd=ROOT)
    with zipfile.ZipFile(output, 'w', compression=zipfile.ZIP_DEFLATED) as package:
        with zipfile.ZipFile(io.BytesIO(source)) as archive:
            for name in archive.namelist():
                if not name.endswith('/') and not name.startswith('tools/windows/'):
                    package.writestr(name, archive.read(name))
        for item in json.loads(Path(__file__).with_name('runtime.json').read_text(encoding='utf-8')):
            with urllib.request.urlopen(item['url'], timeout=90) as response:
                data = response.read()
            if hashlib.sha256(data).hexdigest() != item['sha256']:
                raise ValueError('运行组件校验失败。')
            prefix = 'runtime/lib/' if item['url'].endswith('.whl') else 'runtime/'
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                for name in archive.namelist():
                    if name.endswith('/'):
                        continue
                    content = archive.read(name)
                    if name == 'python313._pth':
                        content = b'python313.zip\r\n.\r\nlib\r\n..\r\n'
                    package.writestr(prefix + name, content)
        package.writestr('启动工作台.cmd', LAUNCHER.replace('\n', '\r\n').encode('utf-8'))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    build(parser.parse_args().output)
