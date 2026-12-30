#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v14core.py
python tests/v14soft_test.py
python tests/v14wall_test.py
python tests/v14a_test.py
echo 'v14 fast tests passed'
