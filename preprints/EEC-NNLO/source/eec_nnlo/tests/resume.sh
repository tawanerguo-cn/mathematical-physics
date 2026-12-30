#!/usr/bin/env bash
# Run from an extracted EEC project. All tests use local data.
set -euo pipefail
cd "$(dirname "$0")/.."
if [[ -f SHA256SUMS ]] && [[ "${CHECK_MANIFEST:-1}" = 1 ]]; then
    sha256sum --quiet -c SHA256SUMS
fi
mkdir -p build
export PYTHONPATH="$PWD/build/lib:$PWD/src:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1
if ! python -c 'import flint, numpy, scipy, sympy, mpmath' 2>/dev/null; then
    python -m pip install --no-deps --target build/lib $(python - <<'PY'
import importlib.util
for line in open('requirements.txt'):
    name=line.partition('==')[0].strip().replace('python-flint','flint')
    if name and not importlib.util.find_spec(name):print(line.strip())
PY
)
fi
bash tests/quick.sh
bash tests/quick_v3.sh
V4B_SLOW=1 bash tests/quick_v4.sh
bash tests/quick_v5.sh
bash tests/quick_v6.sh
bash tests/quick_v7.sh
bash tests/quick_v8.sh
bash tests/quick_v9.sh
bash tests/quick_v10.sh
bash tests/quick_v11.sh
bash tests/quick_v12.sh
bash tests/quick_v13.sh
bash tests/quick_v14.sh
bash tests/quick_v15.sh
bash tests/quick_v16.sh
bash tests/quick_v17.sh
bash tests/quick_v18.sh
bash tests/quick_v19.sh
