#!/bin/sh
set -eu
out=$PWD/.cache/blood-port/matched/bindings
mkdir -p "$out"
stage=$(mktemp -d "$out/build.XXXXXX")
trap 'rm -r "$stage"' EXIT
if [ "$(uname -s)" = Darwin ]; then
    SDKROOT=$(xcrun --show-sdk-path)
    export SDKROOT BLOOD_CC=/usr/bin/clang
    ext=dylib
else
    ext=so
fi
if [ -z "${BLOOD_WASM_LD:-}" ] && ! command -v wasm-ld >/dev/null 2>&1; then
    host=$(rustc -vV | sed -n 's/^host: //p')
    BLOOD_WASM_LD="$(rustc --print sysroot)/lib/rustlib/$host/bin/gcc-ld/wasm-ld"
    export BLOOD_WASM_LD
fi
# Only these math functions are imported by the browser module.
printf '%s\n' log exp log10 pow > "$stage/math-imports"
export REFERENCE_LD=${BLOOD_WASM_LD:-$(command -v wasm-ld)}
cat > "$stage/wasm-ld" <<'SH'
#!/bin/sh
exec "$REFERENCE_LD" --allow-undefined-file="$PWD/math-imports" "$@"
SH
chmod +x "$stage/wasm-ld"
export BLOOD_WASM_LD="$stage/wasm-ld"
cp blood/model.blood blood/mps.blood blood/reference/*.blood blood/reference/bindings/export.blood "$stage/"
cat > "$stage/package.blood" <<'BLOOD'
Package {
    name: "jkopt"
    version: "0.1.3"
    caps: [.Clock, .Stdio, .Env, .Fs]
    ffi: Ffi { symbols: ["jkopt_reference", "log", "exp", "log10", "pow"] }
}
BLOOD
(
    cd "$stage"
    blood check
    blood build jkopt --release --emit cdylib --emit-header "$out/reference.h" -o "$out/libreference.$ext"
    blood build jkopt --target wasm32 --release --emit cdylib -o "$out/reference.wasm"
)
(
    cd blood/bindings/generator
    blood check
    blood build --release -o "$out/generate"
    "$out/generate" "$out/reference.h" "$out/_abi.py" "$out/abi.mjs" --reference
)
cp blood/reference/bindings/_buffers.py blood/reference/bindings/reference.mjs "$out/"
