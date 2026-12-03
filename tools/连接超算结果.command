#!/bin/bash
set -euo pipefail
cd -- "$(dirname -- "$0")/.."
exec python3 -B -m cuttag_web.supercomputer_results "$@"
