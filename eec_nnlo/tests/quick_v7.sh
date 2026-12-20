#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
export PYTHONPATH="build/lib:src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
mkdir -p build
python src/v7a_table.py >build/v7a_summary.log
python src/v7a_window_table.py >build/v7a_windows.log
python src/v7a_balance.py >build/v7a_balance.log
python tests/v7a_test.py
python tests/v7ds_test.py
python tests/v7rv_test.py
python tests/v7ward_test.py
python tests/v7ward_shared_test.py
python tests/v7ward_six_test.py
python src/v7ref.py >build/v7ref.log
python src/v7ref_jet.py >build/v7ref_jet.log
python src/v7join.py
python tests/v7all.py
echo 'v7 fast tests passed'
