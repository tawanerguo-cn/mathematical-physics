#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
export PYTHONPATH="build/lib:src:$(printenv PYTHONPATH || true)"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v5ad_check.py
python tests/v5ds_test.py
python src/v5d5_tail.py
python tests/v5c_check.py
python tests/v5dp_test.py
python tests/v5cp_test.py
python tests/v5uv_test.py
python tests/v5join_test.py
if [ "$(printenv V5_SLOW || true)" = 1 ]; then
    python src/v5d4_build.py
    python tests/v5d4_check.py
    python src/v5d5_build.py
    python tests/v5d5_check.py
    python tests/v5c_check.py --proof
fi
echo 'v5 tests passed'
