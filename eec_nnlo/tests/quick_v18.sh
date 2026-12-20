#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}" OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v18core.py
python tests/v18joint_test.py
python tests/v18a_test.py
python tests/v18rv_test.py
echo 'v18 fast tests passed'
