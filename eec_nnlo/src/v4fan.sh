#!/usr/bin/env bash
set -eu
mkdir -p build
python src/v4global.py
g++ -O3 -std=c++17 src/v4fan.cpp -o build/v4fan
pids=()
for i in 0 1 2 3 4 5; do
    build/v4fan 6 "$i" build/v4rays"$i" build/v4cells"$i" <build/v4global.in >build/v4fan"$i" &
    pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done
wc -l build/v4fan[0-5] build/v4cells[0-5]
