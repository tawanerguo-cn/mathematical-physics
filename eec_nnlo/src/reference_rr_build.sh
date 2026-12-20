#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
mkdir -p build
python src/reference_rr_gen.py
g++ -O3 -std=c++17 -fPIC -shared -Ibuild src/reference_rr.cpp -o build/reference_rr.so
g++ -O3 -std=c++17 -fPIC -shared -Ibuild src/reference_rr_mom.cpp -o build/reference_rr_mom.so
