#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}" OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v19core.py
python tests/v19q_test.py
python tests/v19a_test.py
python tests/v19rv_test.py
echo 'v19 fast tests passed'
