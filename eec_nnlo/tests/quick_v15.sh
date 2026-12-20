#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v15core.py
python tests/v15joint_test.py
python tests/v15wall_test.py
python tests/v15a_test.py
echo 'v15 fast tests passed'
