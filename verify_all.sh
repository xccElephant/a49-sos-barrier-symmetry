#!/usr/bin/env bash
# Offline certificate replay. Run from any directory; no build output in the tree.
set -euo pipefail
cd -- "$(dirname -- "${BASH_SOURCE[0]}")"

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
expected = {Path("certificates") / name for name in
            ("quartic.json.gz", "logical-eight.json.gz", "general-26.json.gz")}
if not expected <= seen:
    raise SystemExit("Incomplete certificate manifest")
print(f"SHA-256: {len(lines)} files match")
PY

build=$(mktemp -d)
trap 'rm -f -- "$build/orders"; rmdir -- "$build"' EXIT
compiler=${CXX:-}
if [[ -z $compiler ]]; then
  if command -v g++ >/dev/null; then
    compiler=g++
  else
    compiler=c++
  fi
fi
"$compiler" -std=c++17 -O3 -Wall -Wextra -Werror src/verify_orders.cpp -o "$build/orders"

python3 -I -B src/check_quartic.py
python3 -I -B src/check_lift.py
python3 -I -B src/check_dual.py
"$build/orders"
python3 -I -B src/check_adversarial.py
printf '%s\n' 'PASS: all exact replays and regression tests completed.'
