#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v16core.py
python tests/v16group_test.py
python tests/v16joint_test.py
python tests/v16a_test.py
echo 'v16 fast tests passed'
