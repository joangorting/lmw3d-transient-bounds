#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export TZ=UTC LC_ALL=C SOURCE_DATE_EPOCH=1700000000 PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
unset PYTHONHOME PYTHONPATH LEAN_PATH LEAN_SRC_PATH
# iaea-rc1 is the preinstalled Python environment shared by the benchmarks.
export PATH="${LEAN_BIN:-$HOME/.elan/toolchains/leanprover--lean4---v4.36.0/bin}:${LMW_DEPS:-$HOME/venvs/iaea-rc1}/bin:$PATH"
tmp=$(mktemp -d "${TMPDIR:-/tmp}/lmw-rc2.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
export CLANG_MODULE_CACHE_PATH="$tmp/clang"
echo '[1/6] Inventory, environment, cross-checks'
python3 -IB guard.py manifest
cp MANIFEST.sha256 "$tmp/manifest"
python3 -IB - <<'PY'
import sys,platform
from importlib.metadata import version
if sys.byteorder!='little' or platform.system()!='Darwin':raise SystemExit('host')
for line in open('requirements.txt'):
    key,pin=line.strip().split('==')
    if version(key)!=pin:raise SystemExit(key)
PY
python3 -B bridge.py
python3 -B figure.py
echo '[2/6] Pure Lean, fresh checker, nanoda and verified con-ron'
cp -R lean "$tmp/lean"
/usr/bin/time -l bash kernels.sh "$tmp/lean" 2>"$tmp/klog" || { cat "$tmp/klog";exit 1; }
cat "$tmp/klog"
awk '/maximum resident set size/ {ok=($1>0 && $1<=2000000000)} END{exit !ok}' "$tmp/klog"
python3 -IB guard.py export "$tmp/lean/core.ndjson"
echo '[3/6] Cached PDF builds'
bash paper/build.sh "$tmp" check
echo '[4/6] Regenerate and check the continuous witnesses'
bash compile.sh "$tmp"
export ASAN_OPTIONS=halt_on_error=1:quarantine_size_mb=32 UBSAN_OPTIONS=halt_on_error=1
python3 -B replay.py "$tmp"
echo '[5/6] Mutation controls'
for mode in normal optimized; do
 flags=(-B)
 if test "$mode" = optimized; then flags=(-O -B);fi
 python3 "${flags[@]}" tamper.py "$tmp/fast" "$tmp/sample" > "$tmp/$mode"
 cmp "$tmp/$mode" results/tamper.txt
 tail -1 "$tmp/$mode"
 python3 "${flags[@]}" bridge.py
done
echo '[6/6] Final inventory'
cmp MANIFEST.sha256 "$tmp/manifest"
python3 -IB guard.py manifest
echo 'PASS lmw3d-transient-bounds v1.0.0 RC2'
