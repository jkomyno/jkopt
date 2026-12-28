# Contributing

## Prerequisites

- [Git](https://git-scm.com/downloads)
- [mise](https://mise.jdx.dev/getting-started.html) **2026.9.2 or newer** on `PATH`
- A native C compiler and linker:

| Platform | Native build tools |
| --- | --- |
| macOS | Xcode Command Line Tools (`xcode-select --install`) |
| Debian / Ubuntu | `sudo apt install build-essential` |
| Other Linux | Distribution C compiler, linker, and development headers |
| Windows | Visual Studio Build Tools with **Desktop development with C++** and Windows SDK |

On Windows, enable Developer Mode and clone with `git -c core.symlinks=true clone <url>`
to preserve the shared agent-skill links.

## Set up development

Clone the repository and run:

```sh
git clone --recurse-submodules https://github.com/jkomyno/jkopt
cd jkopt
mise trust
mise run setup
mise run check
```

`mise run setup` checks out benchmark submodules, installs the pinned tools
(Rust 1.100.0, rustfmt, Clippy, Mr Boxington, release tools), and fetches or
generates the small benchmark inputs into `.cache/` (verified by SHA-256).
Nix is not used. `Cargo.toml` declares the minimum supported Rust version (1.100).

## Available commands

| Command | Purpose |
| --- | --- |
| `mise run check` | Run all required stable-Rust checks (fmt, lint, tests, docs). |
| `mise run check-c` | Lint, verify `jkopt.h`, and run C and C++ smoke tests. |
| `mise run check-python` | Build and test the Python/PyTorch wheel and training examples. |
| `mise run check-lean` | Replay Lean 4 LP, QP, SOCP, and MILP certificates. |
| `mise run check-release` | Validate GitHub Actions workflows and `dist` packaging. |
| `mise run setup` | Prepare a fresh clone: submodules, benchmark tools, and small inputs. |
| `mise run bench-test` | Test the benchmark runner, renderer, page and paired solver reports with saved inputs. |
| `mise run bench-fetch -- --large` | Also fetch MIPLIB 2017, its subsets, and the stress set. |
| `mise run bench -- --profile sample` | Check the [108-model sample](benchmarks/sampling.md). Use `calibrated` for closer comparisons. |
| `mise run bench` | Run or resume all native solver comparisons and render reports in `benchmarks/runs/`. See the [runner guide](bench/README.md). |
| `mise run bench-render` | Render recorded runs into [benchmarks/report](benchmarks/report/README.md). |
| `mise run bench-site` | Build and serve the benchmark page with in-browser WebGPU. |
| `mise run references` | Check out reference solver sources under `references/`. |
| `mise run build-web` | Build the WebGPU browser example into `examples/web/pkg`. |
| `mise exec -- cargo run --release -- solve <FILE.mps>` | Solve a model from the CLI. |
| `mise exec -- cargo test --features wgpu` | Run tests that require a GPU. |
| `mise exec -- cargo doc --locked --no-deps --open` | Build and open API documentation. |

Use `mise exec -- cargo ...` in terminals, editors, and agent sessions so tools
and the Mr Boxington Cargo wrapper come from `mise.toml`.

### Build for the local CPU

For long CPU runs, the optional `speed` profile uses optimization level 3,
one code generation unit and whole-program LTO. To also use the build
host's instruction set, run

```sh
RUSTFLAGS="-C target-cpu=native" mise exec -- cargo build --locked --profile speed --features direct --bin jkopt
target/speed/jkopt --help
```

Keep native artifacts on compatible CPUs. The [paired measurements](benchmarks/speed.md#cargo)
show mixed results, so measure the intended workload before paying for the longer link.
Portable releases and distribution settings are unchanged.

## Make a change

Keep each change focused on one problem. Put reusable behavior in `src/lib.rs`
and process I/O in `src/main.rs`. Add dependencies only when the change needs them.

Document public APIs with runnable examples and relevant error or panic
conditions. Add or update tests for changed behavior, bug regressions, or public
contracts. Prefer existing tests over duplicate coverage.

Use `#[cfg(test)] mod tests` for private internals, `tests/` for public API
integration tests, and rustdoc examples for usage. Avoid tests that only check
trivial wiring or implementation details.

## Run checks

Before submitting a code or build change, run:

```sh
mise run check
```

The task checks formatting, runs Clippy on all targets and features, runs tests
including doc tests, and builds documentation. Clippy and rustdoc warnings fail
the check. To fix formatting, run `mise exec -- cargo fmt --all`.

Clippy cannot load external lints, so `mise run lint` runs it together with
[rust-statement-spacing](https://github.com/zigai/rust-statement-spacing), which
checks blank lines between statements. `mise run check` includes both. Run
`mise run fix-spacing` to insert missing blank lines; `dylint.toml` holds the rules.
The first run installs Dylint and a pinned nightly compiler. When updating, change
the revision in both `mise.toml` and `Cargo.toml`, and match the nightly to the
lint's `rust-toolchain.toml`.

For a change to the C interface in `capi/`, regenerate its header with
`mise run c-header`, then run `mise run check-c`.

### Fuzz testing

`mise run check-python` includes 48 reproducible sparse batches in CI. It
compares the Rust and PyTorch device algorithms against a dense KKT solve
and its autograd derivatives on CPU, then corrupts the CSR structure.
Increase the case count locally or replay the failing seed printed by unittest.

```sh
JKOPT_FUZZ_CASES=10000 mise run check-python
JKOPT_FUZZ_SEED=42 JKOPT_FUZZ_CASES=1 mise run check-python
```

Run the separate coverage-guided libFuzzer target for MPS and QPS parsing
with AddressSanitizer. The task generates its harness under `.fuzz/`, keeps
the evolving corpus there and seeds it from `scripts/fuzz/seeds/`. It checks
agreement on linear models, dimensions, transpose round trips and Hessian
symmetry. Save failures from `.fuzz/artifacts/models/` as regression tests.

```sh
mise exec -- rustup toolchain install nightly-2026-08-25 --profile minimal
mise run fuzz                         # 20,000 executions
JKOPT_FUZZ_RUNS=100000 mise run fuzz
```

### Minimum Rust version

For compatibility changes, also test the declared MSRV:

```sh
mise exec -- rustup toolchain install 1.100.0 --profile minimal
mise exec -- cargo +1.100.0 test --locked
```

[CI](.github/workflows/ci.yml) runs on pushes to `main`, pull requests and
manual dispatches. For a branch without a PR, use
`gh workflow run ci.yml --ref <branch>`. CI splits the Rust tests into default,
threaded, direct with threads, and example, hook and documentation jobs.
When the project compiler matches the MSRV, one default test run covers
both. Clippy and formatting, statement spacing, C/C++ and packaging,
WebAssembly, Python and Lean run independently. Lean and its Rust inputs
build in parallel before strict replay. The required `check` job verifies
all results. Local `mise run check` runs the same Rust tasks sequentially.

Linux CI omits debug symbols and incremental state on disposable runners.
Debug assertions and overflow checks stay enabled in test builds.
Mr Boxington's GitHub action transports Cargo targets per job. The spacing
job caches its pinned nightly, driver and build dependencies separately
and reruns the lint. Changing an unrelated mise task leaves the compiled
C and spacing tool caches intact. CI compiles disposable header and lint
tools at optimization level zero. Lean controls and strict replay can run
concurrently once their respective inputs are ready. Python wheels use the
default release optimization.
Both packages select the `jkopt` cdylib so maturin skips the web example.

The [archive workflow](.github/workflows/binary-build.yml) previews all six
targets on PRs touching packaging, workflows, toolchain, dependencies or CLI
entry points. Check platform-specific changes on the affected platform and
report what you tested.

## Manage dependencies and build storage

Use `mise exec -- cargo add <crate>` when adding a dependency. Include the
resulting `Cargo.toml` and `Cargo.lock` changes together. Keep `Cargo.lock` under
version control, including for library development. The `--locked` checks reject
unrecorded dependency changes.

mise's `mr_boxington = true` option wraps Cargo with mbx. Use `mise exec -- cargo
...` in non-interactive sessions, or activate mise in your shell. Editors should
inherit the same environment. Do not add `mbx setup` hooks or a `rustc-wrapper`.

mbx manages `target/` as a symlink and collects old build state automatically.
Inspect the cache with `mise exec -- mbx cache stats`. Clear this project's build
state with `mise exec -- mbx clean`. Do not use `cargo clean` or delete `target/`
directly. A remote compilation cache is not configured.

## Update tools and skills

Change tool selections in `mise.toml`, then run `mise install`
and `mise run check`. Keep Rust pinned to an exact release so local development
and CI use the same compiler, and update the documented version alongside it.

If the MSRV changes, update `Cargo.toml`, the CI job, and the documented commands
in README, AGENTS, and this file together. Test the new minimum toolchain.

Keep skill content in `.agents/skills/`. For a new skill, add a relative link in
`.claude/skills/`, following the existing links. Preserve the upstream license
and revision when updating vendored skills. The update procedure is recorded in
[`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md).

## Submit a pull request

Explain the problem, resulting behavior, and checks you ran. Include a reproducer
for a bug fix. Note any checks you could not run and any public API or MSRV changes.
Use small Conventional Commits, such as `fix: preserve empty input`.

Measure representative workloads before claiming a performance improvement.

## Coding agents

[`AGENTS.md`](AGENTS.md) holds repository instructions. Canonical skills live
in [`.agents/skills/`](.agents/skills/).

| Agent | Instructions | Skills |
| --- | --- | --- |
| Codex | `AGENTS.md` | Discovers `.agents/skills/`. |
| Claude Code | `CLAUDE.md` imports `AGENTS.md`. | `.claude/skills/` links to canonical skill directories. |
| Pi | `AGENTS.md` | Discovers `.agents/skills/`. |

Edit skills only in `.agents/skills/`. Vendored revisions and licenses are
recorded in [`THIRD-PARTY-NOTICES.md`](THIRD-PARTY-NOTICES.md).

## Release workflow

Run `mise run check-release` after changing a workflow or packaging configuration.
It runs actionlint, offline routing tests and dist configuration checks. To inspect a local archive:

```sh
mise exec -- dist build --artifacts=local --target <your-host-triple>
```

The release tools are pinned in `mise.toml`; keep the dist version there and in
`dist-workspace.toml` aligned. `dist-workspace.toml` describes distribution only;
the project remains a single Cargo package. CI is maintained in `.github/workflows/`
to use mise and Mr Boxington throughout. dist's CI generation is disabled.
release-plz is scoped to `mise run release-plz -- <command>` so packaging runners
do not install the controller. Its pinned release has no Intel macOS binary.
A stable version bump on `main` starts read-only archive builds alongside CI.
For a merge with an identical second-parent tree, the workflow builds the
release PR head because release-plz can tag that commit. Otherwise it builds
the main commit. A push that leaves the version unchanged skips this work.

The **Binaries** controller accepts a staged build only from the archive
workflow on the checked main push. It matches the tag and exact commit for
all six targets. A miss starts a fresh build. The controller polls every
15 seconds for up to 30 minutes. If a macOS job is still queued without a
runner after 150 seconds, it requests Intel builds only for the waiting
architectures, at most once per target. Each architecture can use the first
successful archive from the two pools. Late runners can still do duplicate
work. If CI outlasts GitHub’s 15-minute queue limit, the controller can
recover a failed staged run when only unassigned macOS jobs timed out.
An assigned runner's build failure does not trigger failover. Intel hosts use the Rust version in the tagged
`mise.toml` because Mr Boxington has no Intel macOS release asset.

To force Intel for a fresh build, first verify the tag has no release or
draft, then run
`gh workflow run release.yml --ref main -f "tag=$TAG" -f macos_intel=true`.
For a build without publication, use
`gh workflow run binary-build.yml --ref main -f "tag=$TAG"`.

After a release PR merges, Release-plz publishes `jkopt` to crates.io via OIDC
and tags `v<version>`. The crates.io trusted publisher must match the
`release-plz.yml` workflow and its `crates-io` environment.
`release-plz.yml` then dispatches `release.yml`
(GitHub Release + CLI binaries), `python-wheels.yml` (`jkopt` on PyPI), and
`python-cuda-wheels.yml` (`jkopt-cuda` on PyPI). You can also run
`release-all.yml` manually for an existing tag with per-target toggles.
`jkopt-capi` and `jkopt-embedded` are built from source. Release-plz skips
both so only `jkopt` owns the shared version tag.
Conventional Commit subjects determine version bumps and changelog categories;
review the generated release PR before merging. The first release is `0.1.0`.
Later releases compare against matching `v<version>` tags.
Library API comparison is disabled for this binary release flow; declare breaking
changes with `!` or a `BREAKING CHANGE:` footer in the Conventional Commit.

Enable **Allow GitHub Actions to create and approve pull requests** in the
repository's Actions settings. When **CI** succeeds on a push to `main`,
**Release-plz** dispatches itself with the CI run ID. The publishing job checks
the run's workflow, repository, branch, event and result before checking out
its tested commit. This keeps PR code out of the publisher and uses an event
supported by crates.io trusted publishing. To retry before tagging, set
`CI_RUN_ID` to the successful push's CI run ID and run
`gh workflow run release-plz.yml --ref main -f "ci_run_id=$CI_RUN_ID"`.
Bot-created release PRs receive an explicit **CI** dispatch because
`GITHUB_TOKEN` pushes do not trigger normal PR workflows. On a main merge,
CI can reuse a successful same-repository `ci.yml` dispatch on a
`release-plz-*` branch only when its exact head is the second parent and
the entire merged tree matches. This includes the workflow and tool pins.
PR event results, changed trees and missing evidence run the full suite.
The main push still records a required check result. Stable tags likewise
receive an explicit **Binaries** dispatch. Only that workflow publishes releases,
after confirming the tag still points to the built commit, verifying the
six platform manifests and checksums, and validating the global checksum file.
Main-branch CI runs are preserved so a later push cannot cancel the check that
triggers a release. Tagging runs separately from the serialized, rolling release
PR updates. Tagging uses the exact checked commit; PR preparation starts from
the latest `main`, and the resulting release PR receives its own checks.

If tagging succeeds but a binary build fails, rerun the failed **Binaries** run,
or dispatch it from `main` with the existing tag. The tag must name a commit
reachable from `main`, and its version must match `Cargo.toml`. If publication
left a draft, inspect and delete that incomplete draft before rerunning; keep
the tag. Never replace assets on an already-published stable release: fix the
problem and release a new version. If PR creation fails, check the repository
setting above, then rerun **Release-plz**.

After the first release, verify installation using the command in the README
on each supported platform. Before that release exists, local archive checks
and PR artifacts prove packaging; they do not prove hosted mise installation.
