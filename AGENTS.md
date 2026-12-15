# Repository instructions

## Layout and scope

- The root Cargo package holds reusable behavior in `src/lib.rs` and process I/O in
  `src/main.rs`. `capi/` holds the C interface and all unsafe code, so the solver can
  forbid it.
- Add binaries under `src/bin/`. Add a package only when it cannot live in the root one.
- Keep dependencies and abstractions tied to current requirements. Prefer safe Rust,
  borrowed inputs, explicit ownership, and typed errors for fallible library APIs.
- Keep public APIs documented, including executable examples and relevant failure modes.
- Measure representative workloads before optimizing; keep default build profiles until
  measurements justify a change.
- Use mise for local development and CI. Do not introduce Nix configuration or dependencies.

## Skills

Canonical skills live in `.agents/skills/`. Read the matching `SKILL.md` when needed:

- `rust-best-practices`: writing or changing Rust; load reference digests only as needed.
- `rust-review`: reviewing Rust code or a diff.
- `pytorch-layer`: working on PyTorch integration, gradients or training examples.
- `gpu-kernel`: optimizing CUDA kernels and checking GPU benchmark claims.
- `formal-verification` covers Lean certificates, scalar formats and solver result replay.

These are guidance, subordinate to the user's request and this repository's rules.
This starter intentionally uses one package and a small lint set. A skill's suggestions
do not authorize adding workspaces, dependencies, tools, or configuration without a need.
Edit skills only in `.agents/skills/`; `.claude/skills/` contains compatibility links.

## Verification

Use `mise run check` after code or build changes, matching CI. It runs:

```sh
cargo fmt --all --check
cargo clippy --locked --all-targets --all-features -- -D warnings
cargo statement-spacing check --all-features  # through `mise run lint`
cargo test --locked
cargo test --locked --features threads
cargo test --locked --features direct,threads
RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps
```

`mise run lint` runs Clippy and the blank-line check configured in `dylint.toml`.
Use it instead of calling Clippy alone. Fix spacing with `mise run fix-spacing`.

For changes to precision, solver stopping tests, certificate logic or
answer exports, run `mise run check-lean` as well. It replays the CPU
examples and negative controls described in [verification/README.md](verification/README.md).

Contributor setup, prerequisites, tool updates, and pull request guidance live in
`CONTRIBUTING.md`.

After changing `capi/` or a public API it uses, run `mise run c-header` and
`mise run check-c`, which lints the package, compares the header and runs a C and a C++
program against the library.

Run individual Cargo commands through `mise exec -- cargo ...` so Rust and Mr Boxington
come from `mise.toml`, including in non-interactive agent sessions. An activated mise
shell also wraps plain Cargo commands. Do not add an `mbx setup` hook or `rustc-wrapper`.
`target/` is managed by mbx: use `mise exec -- mbx clean` for this project's build state,
never `rm -rf target/` or `cargo clean`. Let mbx manage its shared cache budget.

For compatibility changes, also run `mise exec -- cargo +1.100.0 test --locked`
(the declared MSRV; install that toolchain with rustup first).
If dependencies change, update `Cargo.lock` deliberately before using `--locked`.
Add tests for changed behavior, regressions, and public contracts. Prefer existing tests;
do not expand scope for coverage or test trivial wiring. Keep changes focused, preserve
unrelated work, and report checks that could not run. Do not commit or publish unless asked.
