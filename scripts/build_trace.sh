#!/bin/sh
# Use mise exec cmake@3.31.12 -- sh scripts/build_trace.sh from the repository root.
set -eu
out=.cache/trace
src=benchmarks/harnesses/trace
mkdir -p "$out/bin"
cmake -S references/HiGHS -B "$out/highs" -DCMAKE_BUILD_TYPE=Release \
    -DBUILD_SHARED_LIBS=OFF -DBUILD_TESTING=OFF -DFAST_BUILD=ON \
    -DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF
cmake --build "$out/highs" --target highs --parallel 3
cc -O2 -Wall -Wextra -Werror -dynamiclib "$src/sample.c" -o "$out/bin/sample.dylib"
c++ -std=c++17 -O3 -Ireferences/HiGHS/highs -Ireferences/HiGHS/extern -I"$out/highs" \
    "$src/highs.cpp" "$out/highs/lib/libhighs.a" -lz -o "$out/bin/highs-run"
python3 - <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, "scripts")
from bench_binary import build
out = Path(".cache/trace/bin")
build(out, "trace", ["direct"]).replace(out / "jkopt")
PY
