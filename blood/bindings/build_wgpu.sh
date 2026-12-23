#!/bin/sh
# Use the matching WebGPU C headers and runtime bundled together in the wheel.
set -eu
out=$1
src=$(dirname "$0")
dir=$(uv run --no-project --python 3.12 --with wgpu==0.33.0 python -c 'from pathlib import Path; import wgpu; print(Path(wgpu.__file__).parent / "resources")')
case $(uname -s) in
    Darwin)
        cp "$dir/libwgpu_native-release.dylib" "$out/libwgpu_native.dylib"
        set -- -mmacosx-version-min=15.0 -dynamiclib -Wl,-rpath,@loader_path -o "$out/jkopt-wgpu.dylib"
        ;;
    Linux)
        cp "$dir/libwgpu_native-release.so" "$out/libwgpu_native.so"
        set -- -shared -fPIC '-Wl,-rpath,$ORIGIN' -o "$out/jkopt-wgpu.so"
        ;;
    *) echo "Unsupported native host" >&2; exit 1 ;;
esac
cc -std=c11 -O3 -Wall -Werror -I"$dir" "$src/wgpu.c" -L"$out" -lwgpu_native "$@"
