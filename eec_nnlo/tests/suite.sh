#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
export PYTHONPATH="build/lib:src${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1
for p in tests/test_*.py; do
  case "$p" in
    tests/test_distribution.py) continue ;;
  esac
  echo "=== $p"
  python "$p"
done
python src/assemble.py
