#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
export PYTHONPATH="build/lib:src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
python src/lo.py
python tests/test_algebra.py
python tests/test_endpoints.py
python tests/test_moments.py
python tests/test_singlet_fixed.py
python tests/quick_values.py
python tests/test_abss.py
python tests/test_primary_ss.py
python tests/quick_secondary.py
python tests/test_primary_match.py
python tests/test_primary_beta.py
