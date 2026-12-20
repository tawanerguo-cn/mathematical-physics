#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
python tests/v8core.py
python src/v8gram.py
python tests/v8ell_test.py
python tests/v8ds_test.py
python tests/v8six_test.py
python tests/v8b_test.py
echo 'v8 fast tests passed'
