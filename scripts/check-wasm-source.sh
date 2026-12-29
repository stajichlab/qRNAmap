#!/usr/bin/env bash
# Check that a WebAssembly package was built from the sources in this checkout: check-wasm-source.sh <package dir>
# Run from the repository root. Exit 1: the package is missing or was built from other sources. No BASH_SOURCE is used.
set -euo pipefail
pkg="${1:?usage: check-wasm-source.sh <package dir>}"
for f in qrnamap_wasm.js qrnamap_wasm_bg.wasm; do
  test -f "$pkg/$f" || { echo "$pkg is missing: run pixi run build-wasm-web first" >&2; exit 1; }
done
built="$(cat "$pkg/source.sha1" 2>/dev/null || true)"
now="$(bash scripts/wasm-source-hash.sh)"
if [ "$built" != "$now" ]; then
  echo "$pkg was built from other sources (it says '${built:-nothing}', the sources are $now): run pixi run build-wasm-web again" >&2
  exit 1
fi
