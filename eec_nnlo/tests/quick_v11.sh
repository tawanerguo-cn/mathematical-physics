#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v11col_test.py
python tests/v11core.py
python tests/v11ang_test.py
python tests/v11a_test.py
echo 'v11 fast tests passed'
