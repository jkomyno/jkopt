#!/bin/sh
set -eu
out="$PWD/.cache/blood-port/dist"
lib="$out/python/jkopt"
cc -std=c99 -Wall -Wextra -Werror capi/tests/smoke.c -L"$lib" -Wl,-rpath,"$lib" -ljkopt -lm -o "$out/check-c"
c++ -x c++ -std=c++11 -Wall -Wextra -Werror capi/tests/smoke.c -x none "$out/libjkopt.a" -lm -lpthread -o "$out/check-cpp"
cc -std=c99 -Wall -Wextra -Werror blood/bindings/repeat.c -L"$lib" -Wl,-rpath,"$lib" -ljkopt -lm -o "$out/repeat"
cc -std=c11 -Wall -Wextra -Werror -I"$out" blood/bindings/generated.c -L"$lib" -Wl,-rpath,"$lib" -ljkopt -lm -o "$out/generated"
"$out/generated"
c++ -std=c++17 -Wall -Wextra -Werror blood/bindings/test_cuda_math.cpp -o "$out/check-cuda-math"
"$out/check-cuda-math"
"$out/check-c"
"$out/check-cpp"
"$out/repeat"
node blood/bindings/test.mjs "$out/jkopt.wasm"
export PYTHONPATH="$out/python"
uv run --no-project --python 3.12 --with numpy --with scipy --with cvxpy --with torch==2.15.0 \
    python blood/bindings/test_python.py
