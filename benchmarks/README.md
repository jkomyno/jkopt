# Benchmarks

[Recorded comparisons](report/README.md) · [Runner options](../bench/README.md) · [Raw results](results/) · [Twenty solver regressions](solver-regressions.md) · [Experiment history](experiments.md)

## Run a benchmark

From the repository root, run `mise trust` once in a fresh clone.

| Goal | Command |
| --- | --- |
| [Check games, LPs, QPs and MILPs against known optima](problems.md) | `mise exec -- cargo bench --locked --bench known_optima --features direct -- games` (also `continuous` or `mixed`) |
| [Compare cold and warm trajectory solves](../docs/trajectory.md#measure-repeated-solves) | `mise exec -- cargo bench --locked --bench trajectory` |
| Test the nonlinear solver without downloads | `mise exec -- cargo bench --locked --bench nlp` |
| [Check accuracy on ill-conditioned NLPs, LPs and QPs](conditioning.md) | `mise exec -- cargo bench --locked --bench conditioning` |
| [Test dense rows and coupled nonlinear objectives](coupling.md) | `mise exec -- cargo bench --locked --bench coupling` |
| Preview a short CPU comparison | `mise run bench -- --quick --cpu --dry-run` |
| Run the short CPU comparison | `mise run bench -- --quick --cpu` |
| Run or resume the full native comparison | `mise run bench` |

The native runner fetches inputs as needed. A full run can take several GB
and hours to days. Repeat the same command to resume. Open
`benchmarks/runs/<run>/report/README.md` for per-instance results.
The Rust harnesses above run separately and print TSV to standard output.

## Find results by problem

| Family | Start here | More detail |
| --- | --- | --- |
| Smooth nonlinear | [SQP and L-BFGS](nlp.md) | [Large constrained problems](nlp.md#large-constrained-problems) |
| Linear | [Netlib](netlib.md) | [Simplex](netlib.md#simplex) · [Infeasibility checks](netlib.md#independent-infeasibility-checks) |
| Quadratic | [Maros–Mészáros](maros.md) | [Solver comparisons](maros-comparison.md) |
| Second-order cone | [CBLIB](conic.md) | [Certificates](socp-certificates.md) |
| Mixed integer | [MIPLIB](milp.md) | [Gap comparisons](solver-recovery.md#mixed-integer-results) · [Holdout](holdout.md) |
| Control | [MPC and clearance](control.md) | [Robust MPC](robust-mpc.md) |
| PyTorch | [Layers](layers.md) | [Higher derivatives](layers.md#higher-derivatives-and-replay) · [H100](layers.md#h100-paired-layer-runs) |
| GPU and browser | [Device comparisons](devices.md) | [Repeated solves](devices.md#repeated-solves) · [Browser](devices.md#browser) |

## Read a comparison

Start with [coverage and remaining timeouts](solver-recovery.md) for the
latest paired LP, QP, cone and MILP results. Check the tolerance, time
limit, hardware and verification criteria before comparing timings.
A small median gap can hide missing results. Check shared cases and the
ranking with missing results last. For nonlinear models, a small KKT
residual measures first-order stationarity and feasibility.

When recording results, save the revision, machine, limits and trial count.
Stage local measurements in `.cache/runs/` and include the raw rows for
published comparisons under [results/](results/).
