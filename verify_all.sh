#!/usr/bin/env bash
# Offline certificate replay for v2.1.0. Run from any directory; no build output in the tree.
# Usage:
#   bash verify_all.sh                # Full v1 + v2 suite (requires numpy, scipy, python-flint)
#   bash verify_all.sh --stdlib-only  # All v1 checks + v2 order-6/8 symmetry, variance, and parity (stdlib only)
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

stdlib_only=0
if [[ ${1:-} == "--stdlib-only" ]]; then
  stdlib_only=1
elif [[ $# -gt 0 ]]; then
  echo "Usage: bash verify_all.sh [--stdlib-only]" >&2
  exit 2
fi

python3 -I -B - <<'PY'
import hashlib
from pathlib import Path
import sys

if sys.version_info < (3, 10):
    raise SystemExit("Python 3.10 or newer is required")
lines = Path("SHA256SUMS").read_text(encoding="utf-8").splitlines()
seen = set()
for line in lines:
    digest, filename = line.split("  ", 1)
    path = Path(filename)
    if path in seen or path.is_absolute() or ".." in path.parts:
        raise SystemExit(f"Invalid manifest entry: {filename}")
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise SystemExit(f"SHA-256 mismatch: {filename}")
    seen.add(path)
expected = {
    Path("certificates") / name
    for name in (
        "quartic.json.gz",
        "logical-eight.json.gz",
        "general-26.json.gz",
        "factorized.json.gz",
        "uniform.json.gz",
        "pure-central.json.gz",
        "pure-lo.json.gz",
        "pure-hi.json.gz",
        "pure-rains.json.gz",
        "biased-cuts.json.gz",
        "biased-lo.json.gz",
        "biased-hi.json.gz",
        "biased-rains.json.gz",
        "next-cut.json",
        "next-values.json",
    )
}
if not expected <= seen:
    raise SystemExit(f"Incomplete certificate manifest: missing {sorted(map(str, expected - seen))}")
print(f"SHA-256: {len(lines)} files match")
PY

build=$(mktemp -d)
trap 'rm -f -- "$build/orders" "$build/orders68"; rmdir -- "$build"' EXIT
compiler=${CXX:-}
if [[ -z $compiler ]]; then
  if command -v g++ >/dev/null; then
    compiler=g++
  else
    compiler=c++
  fi
fi
"$compiler" -std=c++17 -O3 -Wall -Wextra -Werror src/verify_orders.cpp -o "$build/orders"
"$compiler" -std=c++17 -O3 -Wall -Wextra -Werror src/verify_orders_6_8.cpp -o "$build/orders68"

# v1 exact replays and regression tests
python3 -I -B src/check_quartic.py
python3 -I -B src/check_lift.py
python3 -I -B src/check_dual.py
"$build/orders"
python3 -I -B src/check_adversarial.py

# v2 order-6/8 symmetry sieves, joint8 diagonal involutions, single-orbit variances, and parity
"$build/orders68"
python3 -I -B src/verify_symmetry_v2.py

if [[ $stdlib_only -eq 1 ]]; then
  printf '%s\n' 'PASS: all stdlib v1 and v2 symmetry/variance/parity replays completed.'
  exit 0
fi

# v2 coupled site-resolved, repeated-frame, impure erasure, and spectral-gap exact replays
python3 -I -B src/standalone.py --only pure
python3 -I -B src/standalone.py --only bias
printf '%s\n' 'PASS: all v1 and v2 exact replays and regression tests completed.'
