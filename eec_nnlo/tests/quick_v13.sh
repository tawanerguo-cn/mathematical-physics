#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v13core.py
python tests/v13a_test.py
python tests/v13scheme_test.py
python tests/v13wall_test.py
python tests/v13series_test.py
echo 'v13 fast tests passed'
