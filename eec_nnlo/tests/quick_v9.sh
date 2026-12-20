#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v9core.py
python tests/v9ell_test.py
python tests/v9cone_test.py
python tests/v9ds_test.py
python tests/v9a_test.py
echo 'v9 fast tests passed'
