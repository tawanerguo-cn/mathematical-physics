#!/usr/bin/env bash
# Run from eec_nnlo, output to a fresh work directory.
# REFERENCE_CACHE in src/reference_run.sh supplies build products if needed.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
mkdir -p "$root/build/nsref"
work=${NSREF_WORK:-$(mktemp -d "$root/build/nsref/replica.XXXXXXXX")}
mkdir -p "$work"
work=$(cd "$work" && pwd)
base=${NSREF_BASE:-"$root/refs/reference/baseline"}
beta=${NSREF_BETA:-"$root/build/nsref/tree/bin/eerad3"}
vvdir=${NSREF_VVDIR:-"$root/refs/reference"}
export GFORTRAN_UNBUFFERED_ALL=1 OPENBLAS_NUM_THREADS=1
function campaign(){
    local channel=$1 folder=$2 exec=$3 seed=$4 shots=$5 warm=$6 prod=$7 layers=$8
    mkdir -p "$work/$folder"
    cd "$work/$folder"
    for k in $layers; do
        if [[ "$PWD" != "$root/data/nsref/$folder" ]];then
            cp "$root/data/nsref/$folder/$channel$k.card" .
        fi
        "$exec" -i "$channel$k.card" -s "$((seed+k))" -n "$shots" -w "$warm" -p "$prod" > "$channel$k.log"
    done
}
function standard(){
    local channel=$1 shots=10000 offset=3100
    if [[ "$channel" = RV ]]; then shots=30000; offset=3200; fi
    campaign "$channel" smoke "$base" "$((offset-400))" 1000 1 4 '5 3 4 1 2'
    campaign "$channel" run "$base" "$offset" "$shots" 3 15 '5 3 2 1 4'
}
function vv(){
    python "$root/src/nsref_beta.py" "$vvdir"
    python "$root/src/nsref_vv.py" "$vvdir"
}
function leading(){
    campaign RV lc "$beta" 3500 45000 4 20 '1'
}
function extra(){
    for cut in 7 6; do
        campaign RR "beta$cut" "$beta" "$((3300+10*cut))" 10000 3 15 '5'
        campaign RV "beta$cut" "$beta" "$((3400+10*cut))" 30000 3 15 '5'
    done
}
echo "NSREF replay directory $work"
case ${1:-all} in
    all)
        NSREF_WORK="$work/additivity" NSREF_BASE="$base" bash "$root/src/nsref_additivity.sh"
        standard RR & rpid=$!
        standard RV
        vv
        extra
        leading
        wait "$rpid"
        python "$root/src/nsref.py" "$work"
        ;;
    RR|RV) standard "$1";;
    vv) vv;;
    extra) extra;;
    leading) leading;;
    *) echo 'Use RR, RV, vv, extra, leading or all.' >&2; exit 1;;
esac
