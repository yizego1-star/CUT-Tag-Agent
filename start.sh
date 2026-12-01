#!/bin/bash
set -euo pipefail

cd -- "$(dirname -- "${BASH_SOURCE[0]}")"
if ! command -v python3 >/dev/null 2>&1; then
    printf '%s\n' '找不到 Python 3。请安装后再启动工作台。' >&2
    exit 1
fi

exec python3 -B app.py "$@"
