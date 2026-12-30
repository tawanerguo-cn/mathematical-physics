#!/usr/bin/env bash
# From eec_nnlo. Replays the EERAD3 campaigns, retaining the shipped raw runs.
# Modes: smoke (default); vv (direct colour-projected three-body); fast (skip slow baseline RV and NS); all.
set -euo pipefail
mode=${1:-smoke}
case "$mode" in smoke|fast|all|vv) ;; *) echo 'Use smoke, fast, vv, or all.' >&2; exit 1;; esac
root=$(cd "$(dirname "$0")/.." && pwd)
cache=${REFERENCE_CACHE:-$root/refs/reference}
mkdir -p "$cache"
cache=$(cd "$cache" && pwd)
base=$(mktemp -d "$cache/replica.XXXXXXXX")
echo "Replay in $base"
commit=36ebb48299a6f8299d7eb9ccdc3a9b4ac7d1efe9
if [[ ! -s "$cache/eerad.tar.gz" ]];then
    curl --fail --location --retry 2 "https://gitlab.com/eerad-team/releases/-/archive/$commit/releases-$commit.tar.gz" -o "$cache/eerad.tar.gz"
fi
echo "1c813ee2e80145b17afc65d1db1eec0e0346d3f31f81dd630f0218b4d82f60fb  $cache/eerad.tar.gz" | sha256sum --check
mkdir "$base/tree"
tar -xzf "$cache/eerad.tar.gz" --strip-components=1 -C "$base/tree"
fc=${FC:-gfortran}
if [[ "$fc" = gfortran ]] && ! command -v gfortran >/dev/null && [[ -x /usr/bin/x86_64-linux-gnu-gcc-14 && -f /usr/lib/x86_64-linux-gnu/libgfortran.so.5 ]]; then
    # Optional, unprivileged fallback used on Debian 13 x86_64 with GCC 14.
    for deb in gfortran-14-x86-64-linux-gnu libgfortran-14-dev; do
        if [[ ! -s "$cache/$deb.deb" ]]; then
            curl -fsSL --retry 2 "https://deb.debian.org/debian/pool/main/g/gcc-14/${deb}_14.2.0-19_amd64.deb" -o "$cache/$deb.deb"
        fi
    done
    echo "520b3283edc193b75644d655654834662f56f9006a78751d91feb882b74ca684  $cache/gfortran-14-x86-64-linux-gnu.deb" | sha256sum --check
    echo "8460dfd941d9f60e92516e5c4e3f8bb08e60983e7526f376a7c87969a8a2dbfb  $cache/libgfortran-14-dev.deb" | sha256sum --check
    for deb in gfortran-14-x86-64-linux-gnu libgfortran-14-dev; do
        dpkg-deb -x "$cache/$deb.deb" "$base/local"
    done
    mkdir -p "$base/local/usr/lib/x86_64-linux-gnu"
    ln -s /usr/lib/x86_64-linux-gnu/libgfortran.so.5 "$base/local/usr/lib/x86_64-linux-gnu/libgfortran.so.5"
    fc="$base/local/usr/bin/x86_64-linux-gnu-gfortran-14 -B/usr/lib/gcc/x86_64-linux-gnu/14/ -B/usr/libexec/gcc/x86_64-linux-gnu/14/"
fi
if [[ $mode = vv ]]; then
    cd "$base/tree"
    read -ra compiler <<< "$fc"
    opts=(-O3 -fno-automatic -cpp -fPIC)
    "${compiler[@]}" "${opts[@]}" -c src/core/hplog.f src/core/tdhpl.f
    "${compiler[@]}" "${opts[@]}" -shared -o "$base/vv_orig.so" hplog.o tdhpl.o src/Zqq/vvirtZQ.f
    "${compiler[@]}" "${opts[@]}" -shared -fdefault-real-8 -fdefault-double-8 -o "$base/vv_real8.so" hplog.o tdhpl.o src/Zqq/vvirtZQ.f
    python "$root/src/reference_vv.py" "$base"
    python "$root/src/reference_vv_mom.py" "$base"
    exit 0
fi
for variant in baseline fast; do
    flags=()
    if [[ $variant = fast ]]; then flags=(--fast);fi
    python "$root/src/reference_prepare.py" "$base/tree" "${flags[@]}"
    (cd "$base/tree" && make FC="$fc" ANALYSIS=reference_eec.f90 eerad3) > "$base/$variant.build.log" 2>&1
    cp "$base/tree/bin/eerad3" "$base/$variant"
done
for folder in run smoke cut exploratory; do
    mkdir "$base/$folder"
    cp "$root/data/reference_eerad/$folder/"*.card "$base/$folder"
done
cd "$base/smoke"
../baseline -i run1.card -s 51 > lo_smoke.log
../baseline -i RV.card -s 321 -n 50000 -p 10 > rv_smoke.log
../baseline -i VV.card -s 43 -n 1000 -p 6 > vv_smoke.log
cd "$base/run"
../fast -i VV.card -s 43 -n 1000 -p 6 > VVsmoke.log
../fast -i RV.card -s 321 -n 50000 -p 10 > RVsmoke.log
if [[ $mode != smoke ]]; then
    ../fast -i LO.card -s 1200 -n 750000 -w 4 -p 20 > LO.log
    ../fast -i V.card -s 1201 -n 750000 -w 4 -p 20 > V.log
    ../fast -i VV.card -s 1202 -n 750000 -w 4 -p 20 > VV.log
    if [[ $mode = all ]]; then
        ../baseline -i RV.card -s 1251 -n 180000 -w 4 -p 28 > RV.log
    fi
    ../baseline -i R.card -s 1252 -n 85000 -w 4 -p 28 > R.log
    cd "$base/cut"
    for k in 10 7 9 8 6; do
        ../fast -i "RV$k.card" -s "$((1500+k))" -n 180000 -w 4 -p 20 > "RV$k.log"
    done
    for k in 10 9 7 6; do
        ../fast -i "VV$k.card" -s "$((1600+k))" -n 750000 -w 4 -p 20 > "VV$k.log"
    done
fi
if [[ $mode = all ]]; then
    cd "$base/exploratory"
    for channel in VV RV RR; do
        ../baseline -i "$channel.card" -s 2204 -n 3000 -w 2 -p 4 > "$channel.log"
    done
    ../baseline -i VV.card -s 2201 -n 12000 -w 3 -p 10 > VV2201.log
    ../baseline -i RV.card -s 2202 -n 7000 -w 3 -p 10 > RV2202.log
fi
# Compare to shipped histograms. Executable and random-grid variations may
# require comparing distributions statistically, not bitwise.
python - "$base" "$root/data/reference_eerad" <<'PY'
import numpy as np
from pathlib import Path
import sys
base,raw=map(Path,sys.argv[1:])
for folder in ('smoke','run','cut','exploratory'):
    for path in sorted((base/folder/'results').glob('*.dat')):
        old=(raw/folder/('' if folder=='smoke' else 'results')/path.name)
        x,y=np.loadtxt(path),np.loadtxt(old)
        print(folder,path.name,'max diff',np.max(np.abs(x[:,2]-y[:,2])))
PY
