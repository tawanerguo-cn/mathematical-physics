#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p build
export PYTHONPATH="build/lib:src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
for test in primary_fixed primary_match abvp longps longps_delta polar_tree abmom abmom_higher abrr primary_sub primary_ss exch abss_contact
do
  echo "Testing $test"
  python "tests/test_$test.py"
done
python tests/test_abss.py --report
python tests/quick_secondary.py
python tests/test_nsref.py
python src/assemble_secondary.py
python src/assemble_primary.py
python src/assemble_beta.py
python tests/test_primary_beta.py
python tests/test_angle_flow.py
python src/assemble_flow.py
python tests/test_flow_result.py
