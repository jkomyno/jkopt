#!/bin/sh
# From the repository root with mise exec github:anomalyco/blood@0.0.19.
set -eu
src=blood/reference/engine_bench
out=$PWD/.cache/blood-port/engine-bench
mkdir -p "$out"
git diff --exit-code v0.1.3 -- Cargo.toml Cargo.lock src
mise exec -- cargo build --locked --release --lib
mise exec -- rustc --edition 2024 -O "$src/runner.rs" \
    --extern jkopt=target/release/libjkopt.rlib -L dependency=target/release/deps \
    -o "$out/rust"
stage=$(mktemp -d "$out/build.XXXXXX")
trap 'rm -r "$stage"' EXIT
cp blood/model.blood blood/mps.blood blood/reference/scaling.blood blood/reference/math.blood \
    blood/reference/ref_engine.blood blood/reference/ref_split.blood \
    blood/reference/ref_engine_tests.blood "$src/runner.blood" "$src/package.blood" "$stage/"
if [ "$(uname -s)" = Darwin ]; then
    SDKROOT=$(xcrun --show-sdk-path)
    export SDKROOT BLOOD_CC=/usr/bin/clang
fi
cd "$stage"
blood test --release --guard
blood check
blood lint
blood build --release -o "$out/blood"
