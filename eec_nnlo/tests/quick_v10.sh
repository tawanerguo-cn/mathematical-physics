#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v10core.py
python tests/v10single_test.py
python tests/v10ell_test.py
python tests/v10a_test.py
echo 'v10 fast tests passed'
