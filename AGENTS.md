# Repository instructions

Apply shared instructions from `~/.agents/AGENTS.md` when present. Check
`AGENTS.local.md` for local guidance. Preserve unrelated work and keep local
instructions private. Commit, push or publish only when asked.

## Where to work

| Area | Source and tests |
| --- | --- |
| Rust library and CLI | Public exports in `src/lib.rs`, process I/O in `src/main.rs`, additional binaries in `src/bin/` |
| Models and solvers | `src/problem.rs`, `src/sparse.rs`, `src/mps.rs`, `src/pdlp/` and integration tests in `tests/` |
| Smooth nonlinear optimization | `src/nlp.rs`, `src/nlp/`, `tests/nlp.rs` and `benchmarks/harnesses/nlp.rs` |
| Bindings and embedded targets | `capi/` for the C ABI, `src/python.rs` and `python/` for Python, `embedded/` for allocation-free kernels |
| Comparisons | `bench/` runs and renders comparisons. `benchmarks/` holds Rust harnesses, manifests and results. `scripts/` holds input and verification tools. |
| Certificates | `verification/` holds Lean proofs, replay scripts and negative controls. |

The Cargo workspace contains the root package, `jkopt-capi` and
`jkopt-embedded`. Keep unsafe FFI code in `capi/`. The solver and embedded
kernels forbid unsafe Rust. Prefer borrowed inputs, explicit ownership and
typed errors. Document public APIs with runnable examples and failure modes.
Add dependencies, abstractions or packages only for concrete needs.

## Skills

Read the relevant `SKILL.md` under `.agents/skills/` before working in its area.
Edit skills there. The entries under `.claude/skills/` are compatibility links.

- Use `rust-best-practices` for Rust changes and `rust-review` for reviews.
- Use `pytorch-layer` for PyTorch integration, gradients and training examples.
- Use `gpu-kernel` for CUDA kernels and GPU performance claims.
- Use `formal-verification` for scalar formats, certificates and solver replay.

## Build and verify

Use mise for local development and CI. Run individual Cargo commands through
`mise exec -- cargo ...` so they use the Rust toolchain and Mr Boxington from
[mise.toml](mise.toml). Do not add Nix, an `mbx setup` hook or `rustc-wrapper`.
Use `mise exec -- mbx clean` for project build state. Never remove `target/`
manually or run `cargo clean`. Let mbx manage its shared cache budget.

Add focused regression tests and run them first. After code or build changes,
run `mise run check`. It covers formatting, lint, default and threaded tests,
`direct,threads`, embedded targets, the plan example, selected hook tests and
rustdoc. Use `mise run lint` for Clippy and statement spacing together.
Use `mise run fix-spacing` to apply the spacing rules.

| When changing | Additional checks |
| --- | --- |
| Precision, stopping criteria, certificates or exported answers | `mise run check-lean` and the relevant solver tests. [Lean replay](verification/README.md) covers LP, QP, SOCP and MILP witnesses. |
| C API or public interfaces used by C | `mise run c-header` followed by `mise run check-c` |
| Python or PyTorch | `mise run check-python` |
| Browser example | `mise run check-web` |
| Benchmark runner, renderer or site | `mise run bench-test` |
| Release workflows or distribution configuration | `mise run check-release` |
| Rust compatibility | `mise exec -- cargo +1.100.0 test --locked` with the declared MSRV installed |

Measure representative workloads before optimizing. Preserve default build
profiles unless measurements justify a change. Follow the [benchmark guide](benchmarks/README.md)
and compare verified coverage and residuals under the same budgets before
reporting speedups. Keep timeouts and rejected answers visible.

Update `Cargo.lock` deliberately for dependency changes. Report checks that
could not run. See [CONTRIBUTING.md](CONTRIBUTING.md) for setup and CI details.
