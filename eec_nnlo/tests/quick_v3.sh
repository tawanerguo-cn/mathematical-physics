#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
export PYTHONPATH="build/lib:src:$(printenv PYTHONPATH || true)"
export OPENBLAS_NUM_THREADS=1
python tests/mi3_test.py
python tests/si3test.py
python tests/ex3_checks.py -v
python tests/audit3_test.py
python tests/test_series3.py
python tests/singlet3_test.py
python src/rv_cancel3.py
python src/rv_boundary3.py
python src/verify_poly3.py
python tests/idt5_test.py
python tests/pure5_test.py
python tests/abel5_test.py
python tests/cdrg5_test.py
python tests/cdri5_test.py
python tests/cdrq5_test.py
python tests/ca3_verify.py
python tests/cdr_phase_test.py
echo 'v3 regression passed'
