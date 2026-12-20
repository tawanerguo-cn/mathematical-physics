#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
export PYTHONPATH="build/lib:src:$(printenv PYTHONPATH || true)"
export OPENBLAS_NUM_THREADS=1
python tests/v4core_test.py
python tests/v4q_test.py
python tests/v4g_exact.py
python tests/v4g_pp_check.py
python tests/v4test_check.py
python tests/v4b_test.py
python tests/v4b_loop_test.py
python tests/v4f_test.py
python tests/v4r_test.py
echo 'v4 tests passed'
