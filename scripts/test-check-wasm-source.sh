#!/usr/bin/env bash
# Tests of check-wasm-source.sh on a small copy of the source layout. Run from the repository root. No BASH_SOURCE is used.
set -euo pipefail
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
mkdir -p "$work/scripts" "$work/pkg"
cp scripts/wasm-source-hash.sh scripts/check-wasm-source.sh scripts/build-wasm-pkg.sh "$work/scripts/"
cp Cargo.toml Cargo.lock "$work/"
for c in qseq-io genome-catalog qrnamap-core qrnamap-wasm; do
  mkdir -p "$work/crates/$c/src" "$work/crates/$c/tests"
  echo "[package]" > "$work/crates/$c/Cargo.toml"
  echo "// $c" > "$work/crates/$c/src/lib.rs"
done
cd "$work"
expect() { # expect <ok|bad> <what>
  if bash scripts/check-wasm-source.sh pkg 2> err; then got=ok; else got=bad; fi
  [ "$got" = "$1" ] || { echo "FAIL: $2: expected $1, got $got ($(cat err))" >&2; exit 1; }
}
expect bad "no package"
touch pkg/qrnamap_wasm.js pkg/qrnamap_wasm_bg.wasm
expect bad "a package without source.sha1"
bash scripts/wasm-source-hash.sh > pkg/source.sha1
expect ok "a fresh package"
echo "// test" > crates/qrnamap-core/tests/a.rs
expect ok "a changed test file is not a source of the package"
echo "// edit" >> crates/qrnamap-core/src/lib.rs
expect bad "an edited source file"
grep -q "run pixi run build-wasm-web again" err || { echo "FAIL: the message does not name the fix" >&2; exit 1; }
bash scripts/wasm-source-hash.sh > pkg/source.sha1
mv crates/qseq-io/src/lib.rs crates/qseq-io/src/main.rs
expect bad "a renamed source file"
echo "ok: check-wasm-source tests passed"
