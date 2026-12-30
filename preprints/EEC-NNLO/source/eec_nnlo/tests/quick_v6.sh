#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
export PYTHONPATH="build/lib:src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python tests/v6ab_test.py
python tests/v6ds_test.py
python tests/v6c_check.py
python tests/v6ff_check.py
python src/v6sing_collect.py --check
python src/v6gram.py
python src/v6ab_summary.py
python src/v6ab_shell.py
python src/v6nf2.py
python src/v6ordered.py
python src/v6fixed.py
python src/v6green.py
python src/v6join.py
python tests/v6join_test.py
if [ "${V6_SLOW:-0}" = 1 ]; then
    python src/v5d4_build.py
    python src/v6rv_build.py
    python tests/v6rv_check.py
    V6DS_FULL=1 python tests/v6ds_test.py
    python src/v5d5_build.py
    python src/v6angle.py build
    python src/v6peak.py
    python src/v6mis.py test
    python src/v6green.py run >build/v6green.log
    python tests/v6join_test.py
fi
echo 'v6 tests passed'
