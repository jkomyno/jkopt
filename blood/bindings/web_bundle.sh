#!/bin/sh
# The release example server only serves web.js and web_bg.wasm. Bundle
# the generated calls and lazily initialized WebGPU driver into web.js.
# Run from the repository root after staging the regular Wasm bindings.
set -eu
out=${1:-.cache/blood-port/dist}
stage=$(mktemp -d "$out/web.XXXXXXXX")
trap 'rm -r "$stage"' EXIT
cp blood/bindings/web.js "$out"/jkopt.mjs "$out"/abi.mjs "$out"/webgpu.mjs "$stage/"
bun build "$stage/web.js" --target browser --format esm --outfile "$stage/bundle.js"
cp "$out/jkopt.wasm" "$stage/web_bg.wasm"
mv "$stage/bundle.js" "$out/web.js"
mv "$stage/web_bg.wasm" "$out/web_bg.wasm"
