#!/bin/sh
# Assemble local macOS arm64 artifacts from the same staged ABI and drivers.
set -eu
[ "$(uname -sm)" = "Darwin arm64" ] || { echo "Expected macOS arm64" >&2; exit 1; }
out="$PWD/.cache/blood-port"
dist="$out/dist"
stage=$(mktemp -d "$out/package.XXXXXXXX")
trap 'rm -r "$stage"' EXIT
pkg="$stage/jkopt-blood-macos-arm64"
lib="$pkg/python/jkopt"
info="$pkg/python/jkopt-0.1.3+blood.dist-info"
mkdir -p "$lib" "$info/licenses"
cp LICENSE examples/demo.mps blood/jkopt blood/jkopt-metal.dylib "$pkg/"
cp blood/bindings/WGPU-NATIVE-LICENSE.MIT "$pkg/"
compiler=$(dirname "$(command -v blood)")
cp "$compiler/LICENSE" "$pkg/BLOOD-LICENSE"
cp "$compiler/UNICODE-LICENSE.txt" "$pkg/"
cp "$compiler/THIRD-PARTY-NOTICES.md" "$pkg/BLOOD-NOTICES.md"
wgpu_license=$(uv run --no-project --python 3.12 --with wgpu==0.33.0 python -c '
from importlib.metadata import distribution
d = distribution("wgpu")
print(next(d.locate_file(f) for f in d.files if str(f).endswith("licenses/LICENSE")))
')
cp "$wgpu_license" "$pkg/WGPU-PY-LICENSE"
for file in jkopt.h blood.h libjkopt.a abi.mjs jkopt.mjs jkopt.wasm web.js web-worker.mjs webgpu.mjs; do
    cp "$dist/$file" "$pkg/"
done
ln "$pkg/jkopt.wasm" "$pkg/web_bg.wasm"
for file in python/jkopt/*.py python/jkopt/*.pyi python/jkopt/py.typed blood/bindings/_native.py blood/bindings/_buffers.py; do
    cp "$dist/python/jkopt/$(basename "$file")" "$lib/"
done
cp "$dist/python/jkopt/_abi.py" "$dist/python/jkopt/libjkopt.dylib" "$lib/"
chmod 644 "$pkg/abi.mjs" "$lib/_abi.py"
for file in jkopt-wgpu.dylib libwgpu_native.dylib; do
    cp "blood/$file" "$pkg/"
    ln "$pkg/$file" "$lib/$file"
done
cp "$pkg/"*LICENSE* "$pkg/BLOOD-NOTICES.md" "$info/licenses/"
cat > "$info/WHEEL" <<'WHEEL'
Wheel-Version: 1.0
Generator: jkopt-blood
Root-Is-Purelib: false
Tag: py3-none-macosx_15_0_arm64
WHEEL
uv run --no-project --python 3.12 python - > "$info/METADATA" <<'PY'
import tomllib
from pathlib import Path
project = tomllib.loads(Path("pyproject.toml").read_text())["project"]
print("Metadata-Version: 2.3")
print("Name: jkopt")
print("Version: 0.1.3+blood")
print("Summary:", project["description"])
print("Requires-Python:", project["requires-python"])
for requirement in project["dependencies"]:
    print("Requires-Dist:", requirement)
for extra, requirements in project["optional-dependencies"].items():
    print("Provides-Extra:", extra)
    for requirement in requirements:
        print(f'Requires-Dist: {requirement}; extra == "{extra}"')
PY
uv run --no-project --python 3.12 --with wheel wheel pack "$pkg/python" --dest-dir "$out"
cat > "$pkg/README.txt" <<'TXT'
Development build for macOS arm64. See blood/RESULTS.md in the source tree
for measured coverage and known differences from jkopt 0.1.3.

Try ./jkopt solve demo.mps --method milp
or ./jkopt solve demo.mps --relax --device wgpu --precision f32.
For Python set PYTHONPATH to the absolute path of this python directory
and install NumPy. For C use jkopt.h and libjkopt.a. For browser use
web.js with web_bg.wasm or jkopt.mjs with abi.mjs and jkopt.wasm.
TXT
COPYFILE_DISABLE=1 tar -czf "$stage/archive.tar.gz" -C "$stage" jkopt-blood-macos-arm64
mv "$stage/archive.tar.gz" "$out/jkopt-blood-macos-arm64.tar.gz"
