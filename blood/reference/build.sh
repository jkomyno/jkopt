#!/bin/sh
# Invoked from the repository root with the pinned mise toolchain.
set -eu
out=$PWD/.cache/blood-port/matched
mkdir -p "$out"
git diff --exit-code v0.1.3 -- Cargo.lock Cargo.toml src
cargo build --release --locked --features hooks --lib
rustfmt --check --edition 2024 blood/reference/trace.rs
rustc --edition 2024 -O -D warnings --extern jkopt=target/release/libjkopt.rlib \
    -L dependency=target/release/deps blood/reference/trace.rs -o "$out/trace"
cargo build --release --locked --lib
rustfmt --check --edition 2024 blood/reference/runner.rs
rustc --edition 2024 -O -D warnings --extern jkopt=target/release/libjkopt.rlib \
    -L dependency=target/release/deps blood/reference/runner.rs -o "$out/rust"
stage=$(mktemp -d "$out/build.XXXXXXXX")
trap 'rm -r "$stage"' EXIT
cp blood/model.blood blood/mps.blood blood/blood-lint.json blood/reference/*.blood "$stage/"
if [ "$(uname -s)" = Darwin ]; then
    SDKROOT=$(xcrun --show-sdk-path)
    export SDKROOT BLOOD_CC=/usr/bin/clang
fi
cd "$stage"
blood test --release --guard
blood check
blood lint
blood build --release -o "$out/blood"
