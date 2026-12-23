#!/bin/sh
# Run from the repository root through mise.
set -eu
root=$PWD
out="$root/.cache/blood-port/dist"
pkg="$out/python/jkopt"
mkdir -p "$pkg"
case $(uname -s) in
    Darwin)
        SDKROOT=$(xcrun --show-sdk-path)
        export SDKROOT BLOOD_CC=/usr/bin/clang
        ext=dylib ;;
    Linux) ext=so ;;
    *) echo "Unsupported native host" >&2; exit 1 ;;
esac
if [ -z "${BLOOD_WASM_LD:-}" ] && ! command -v wasm-ld >/dev/null 2>&1; then
    host=$(rustc -vV | sed -n 's/^host: //p')
    BLOOD_WASM_LD="$(rustc --print sysroot)/lib/rustlib/$host/bin/gcc-ld/wasm-ld"
    export BLOOD_WASM_LD
fi
# The browser entry excludes all native handles, OS services and worker pools.
stage=$(mktemp -d "$out/wasm.XXXXXXXX")
trap 'rm -r "$stage"' EXIT
for file in blood/*.blood; do
    case "$file" in
        blood/accelerator.blood|blood/main.blood|blood/package.blood|blood/capi*.blood|blood/solver.blood|blood/control.blood|blood/native.blood|blood/metal*.blood|*_tests.blood) continue ;;
    esac
    cp "$file" "$stage/"
done
echo 'Package { name: "jkopt", version: "0.1.3-dev", ffi: Ffi { symbols: ["jkopt_*"] } }' > "$stage/package.blood"
(cd "$stage" && blood build jkopt --target wasm32 --release --emit cdylib -o "$out/jkopt.wasm")

# The C ABI is CPU-only. Keep Apple frameworks out of the static archive.
cp blood/accelerator.blood blood/bindings/accelerator.c blood/bindings/accelerator.h "$stage/"
cp blood/native.blood blood/control.blood blood/capi*.blood blood/bindings/handles.c "$stage/"
cat > "$stage/package.blood" <<'BLOOD'
Package {
    name: "jkopt"
    version: "0.1.3-dev"
    caps: [.Scheduler, .Clock]
    ffi: Ffi {
        symbols: ["jkopt_*", "malloc", "free"]
        common: Link { c_sources: ["handles.c", "accelerator.c"] }
    }
}
BLOOD
(
    cd "$stage"
    blood build jkopt --release --emit cdylib --emit-header "$out/blood.h" -o "$pkg/libjkopt.$ext"
    blood build jkopt --release --emit staticlib -o "$out/libjkopt.a"
)
(
    cd blood/bindings/generator
    blood check
    blood build --release -o "$out/generate"
    "$out/generate" "$out/blood.h" "$pkg/_abi.py" "$out/abi.mjs"
)
# Stage the repository's public Python package without the Rust extension.
cp python/jkopt/*.py python/jkopt/*.pyi python/jkopt/py.typed "$pkg/"
cp blood/bindings/_native.py blood/bindings/_buffers.py "$pkg/"
cp capi/include/jkopt.h blood/bindings/jkopt.mjs "$out/"
cp blood/bindings/web*.mjs "$out/"
sh blood/bindings/web_bundle.sh "$out"
