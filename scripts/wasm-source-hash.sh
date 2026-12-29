#!/usr/bin/env bash
# Print one SHA-1 of the sources that go into the WebAssembly package (names and content of the four crates, Cargo.toml,
# Cargo.lock and the build script). Run from the repository root. No BASH_SOURCE is used.
# build-wasm-pkg.sh writes it to <package>/source.sha1, and check-wasm-source.sh compares it.
set -euo pipefail
# sha1sum (Linux, macOS 14+) or shasum (older macOS): the same digest.
if command -v sha1sum >/dev/null; then sha1() { sha1sum; }; else sha1() { shasum -a 1; }; fi
crates="crates/qseq-io crates/genome-catalog crates/qrnamap-core crates/qrnamap-wasm"
{
  for c in $crates; do
    printf '%s\n' "$c/Cargo.toml"
    for d in src data; do if [ -d "$c/$d" ]; then find "$c/$d" -type f ! -name '.*'; fi; done
  done
  printf '%s\n' Cargo.toml Cargo.lock scripts/build-wasm-pkg.sh
} | LC_ALL=C sort | while IFS= read -r f; do printf '%s\n' "$f"; cat "$f"; done | sha1 | cut -c1-40
