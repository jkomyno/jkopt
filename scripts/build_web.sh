#!/usr/bin/env sh
# Builds the browser example into examples/web/pkg, ready to serve:
#
#   scripts/build_web.sh && python3 -m http.server --directory examples/web
#
# Needs the wasm32-unknown-unknown target and a wasm-bindgen CLI of the same
# version as the wasm-bindgen crate in Cargo.lock. WASM_BINDGEN names it.
set -eu

cd "$(dirname "$0")/.."
mise exec -- cargo build --locked --release --target wasm32-unknown-unknown \
    --features wgpu --example web
"${WASM_BINDGEN:-wasm-bindgen}" --target web --out-dir examples/web/pkg \
    target/wasm32-unknown-unknown/release/examples/web.wasm
