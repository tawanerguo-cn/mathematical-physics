#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}" OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v17core.py
python tests/v17check_poles.py
python tests/v17joint_test.py
python tests/v17a_test.py
echo 'v17 fast tests passed'
