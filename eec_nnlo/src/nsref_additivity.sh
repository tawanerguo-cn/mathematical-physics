#!/usr/bin/env bash
# Fix the same VEGAS grid and seed for every separate colour and the full rate.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
work=${NSREF_WORK:-"$root/build/nsref/additivity"}
base=${NSREF_BASE:-"$root/refs/reference/baseline"}
mkdir -p "$work"
cd "$work"
for channel in RR RV VV;do
    max=6
    if [[ "$channel" = RR ]];then max=5;fi
    for k in $(seq 0 "$max");do
        sed "s/layer = 0/layer = $k/" "$root/data/reference_eerad/exploratory/$channel.card" > "$channel$k.card"
        if [[ $k -eq 0 ]];then
            "$base" -i "${channel}0.card" -s 3701 -n 80 -w 1 -p 0 > "${channel}grid.log"
        else
            for file in "Zqq.3j.$channel.0."*;do
                cp "$file" "Zqq.3j.$channel.$k.${file##*.0.}"
            done
        fi
        "$base" -i "$channel$k.card" -s 3700 -n 80 -w 0 -p 2 > "$channel$k.log"
    done
done
