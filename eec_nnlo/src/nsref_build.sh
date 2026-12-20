#!/usr/bin/env bash
# Clean-room EERAD3 builds in a new directory. Same pinned sources as
# src/reference_run.sh. No global installation, package or project changes.
set -euo pipefail
root=$(cd "$(dirname "$0")/.." && pwd)
cache=${REFERENCE_CACHE:-$root/build/nsref/cache}
mkdir -p "$cache"
cache=$(cd "$cache" && pwd)
base="${NSREF_BUILD:-$root/build/nsref/replay}"
mkdir -p "$base"
base=$(cd "$base" && pwd)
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
cd "$base/tree"
read -ra compiler <<< "$fc"
opts=(-O3 -fno-automatic -cpp -fPIC)
"${compiler[@]}" "${opts[@]}" -c src/core/hplog.f src/core/tdhpl.f
"${compiler[@]}" "${opts[@]}" -shared -o "$base/vv_orig.so" hplog.o tdhpl.o src/Zqq/vvirtZQ.f
python "$root/src/reference_prepare.py" "$base/tree"
make FC="$fc" ANALYSIS=reference_eec.f90 eerad3 > "$base/baseline.build.log" 2>&1
cp "$base/tree/bin/eerad3" "$base/baseline"
python "$root/src/nsref_prepare.py" "$base/tree"
make FC="$fc" ANALYSIS=reference_eec.f90 eerad3 > "$base/beta.build.log" 2>&1
cp "$base/tree/bin/eerad3" "$base/beta"
echo "Built $base/baseline, $base/beta, $base/vv_orig.so"
