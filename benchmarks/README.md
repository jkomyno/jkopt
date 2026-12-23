# Benchmarks

Rust benchmarks use the public interface of the crate. Downloaded inputs
live in the untracked `.cache/` directory.

[Solver coverage and optimality gaps](solver-gaps.md) compares four solvers
on 72 integer models and reports LP, QP and cone verification results.

[Solver accuracy and performance review](solver-precision.md) covers
ten changes, independent block checks and the Netlib comparisons with
Gurobi and HiGHS.

[Peak assignments, grid loads and fleet scheduling](peak-and-grid.md)
reports a closed assignment bound, faster large grid solves and
two scheduling replays with independently checked costs.

[HSD witnesses and archive agreement](hsd-exact.md) separates
60 verified binary64 results from 58 archive matches and includes
the four new witnesses for independent replay.

[Packing proofs, simplex updates and fixed-radius plates](packing-and-plates.md)
reports two MILP comparisons, LP certificate recovery, conic memory
measurements and independent checks of both 180 grids.

[Plate loads and exact bounds](plates.md) checks disputed archive values,
compares solvers in original units and measures sparse Newton memory.

[LP proofs, unit balls and fleet scheduling](recovery.md) reports
verified improvements, remaining timeouts and the sparse solver's memory cost.

[Pivot selection, LP proofs, cones and fleet scheduling](solver-progress.md)
reports row-order tests, certificate recovery and held-out schedules.

[MILP basis rebuilds](pivots.md) compares pivot traces, heap allocation
and solve time at fixed node limits.

[Sparse LPs, schedule packing and unbounded LPs](solver-replay.md)
reports paired timings, allocation traces and certificate replays.

[M5 Pro speed, accuracy and memory](speed.md) compares Netlib, Maros,
MILP search, dense Metal auctions and host control experiments.

[SOCP certificates](socp-certificates.md) compare verified witnesses with
Clarabel and SCS. [MIPLIB 2017 Infeas](miplib-infeas.md) measures verified
infeasibility and unboundedness certificates from PDHG, automatic selection
and the homogeneous self-dual method of H-PDLP. [Robust MPC](robust-mpc.md) tests disturbances and
replays control QPs with OSQP and Clarabel. [Fleet scheduling](fleet.md)
compares initial schedules and search with HiGHS and SCIP.

[Exact and split quadratic steps](qp-splitting.md) measure the cuPDQPx
primal steps for QPs on all 138 Maros QPs, and a rejected PDHCG-II step.

[Solver family experiments](solver-families.md) compare simplex pricing,
sparse QP refinement and square epigraph elimination with HiGHS and Clarabel.
The [H100 experiment](#h100-paired-layer-runs) compares CUDA and CPU layers.

[Netlib follow-up](netlib-follow-up.md) covers automatic LP selection on
wide equalities and HSD refinement across 154 model and tolerance pairs.

[CPU traces](tracing.md) pair each model with its native hotspots,
peer timings and accuracy checks. Use the per-case table to find losses
and the repeated runs to check whether the timing ranges overlap.

[Structured solves](structured-solves.md) compares compact control QPs,
independent quotas and long cones. It also checks local feasibility on
Maros QPs and reports the limits of each comparison.

The [cross-suite comparison](pareto.md) reports checked coverage and paired
solve times for LPs, MILPs, quadratic programs and conic problems.
Start with the [remaining gaps](pareto.md#next-three-priorities) and
the [one-second Netlib comparison](pareto.md#netlib-trials).
To recompute the LP and QP sweeps and both QP retests
from the repository root, run

```sh
python3 -B scripts/pareto_report.py --suite netlib-trials --suite netlib-steps --suite netlib-repeat --suite maros-accuracy --suite maros-accuracy-focus --suite maros-accuracy-repeat
python3 -B scripts/pareto_report.py --suite netlib-trials --suite netlib-steps --suite netlib-repeat --suite maros-accuracy --suite maros-accuracy-focus --suite maros-accuracy-repeat --quality
python3 -B scripts/pareto_report.py --suite netlib-trials --suite netlib-steps --suite netlib-repeat --suite maros-accuracy --suite maros-accuracy-focus --suite maros-accuracy-repeat --ranges
```

The first command counts median timing wins. The second includes
the primal residual, dual residual and gap. The third counts only
nonoverlapping timing ranges as wins or losses. The retests reuse
models from the full QP sweep, so keep those counts separate.

At one second on [178 development models](conflict-cuts.md#one-second-comparison-with-highs-and-scip),
jkopt proved 20, HiGHS 5 and SCIP 4. On [60 held-out models](holdout.md#december-15-follow-up)
at 60 seconds, the counts were 11, 23 and 17 respectively. The same 60
models later guided development. In a
[ten-second regression run](holdout.md#project-replay), jkopt proved
24 cases. On the 52 shared inputs it proved 18 and HiGHS proved 10.
Seven HiGHS inputs failed to load and one more HiGHS result failed
the bound audit. A [later replay](pareto.md#mandatory-integer-costs)
reproduced 23 of those 24 proofs in both jkopt builds.
Two [integer pricing replays](pareto.md#integer-pricing) recovered
all 24 within the same budget, each with one trial per solver per model.
The [conflict learning and root cut study](conflict-cuts.md) also measures
incumbent quality at fixed LP budgets.

The [MILP presolve comparison](milp-presolve.md) measures fixed-column
elimination, coefficient tightening and reliability branching on capacity
models and MIPLIB.

The [accuracy and proof follow-up](refinement.md) covers 12,000 exact LP
checks, direct QP recovery and binary capacity proofs. The
[H100 replay](solver-review.md#nvidia-follow-up-on-december-15) measures CUDA cone projection.

The [solver review](solver-review.md) audits the 17 closed issues and
records follow-up runs on Netlib, MIPLIB, Maros, LIPMWALK and Metal.

## Progressive stress suite

Start with [the complete MIPLIB comparison](milp-9.md),
[airline crew scheduling](airline.md),
[six MIPLIB set partitioning models](partition.md),
[five MIPLIB nurse rosters](roster-proofs.md),
[time to a proved optimum](calendar-cover.md),
[calendar pricing](calendar-pricing.md), [roster exchanges](roster.md),
[time to a feasible integer point](incumbents.md),
[MILP child relaxations](reoptimization.md), [LP crossover](crossover.md),
[root LP experiments](root.md), [MILP comparison](milp.md) or the
[original stress sweep](stress.md). The [public LP and MILP
manifest](stress-sources.md) keeps integer reference objectives separate
from continuous relaxations. [Production planning](lots.md) supplies a
deterministic integer oracle. The [convex suite](convex.md) includes
matched cold and warm updates and a [browser replay](stress-browser.md).

## PyTorch layers

The [Python benchmark](torch_layers.py) times a full forward pass and the
vector-Jacobian product for costs and targets. It models training a network
behind a fixed equality projection. The shared diagonal Hessian and constraint
matrix stay constant. Costs, targets and upstream gradients change each step.
Groups have disjoint support. Coupled rows share variables with nearby rows.

Each entry is the median wall time in milliseconds across 21 passes after
three warm-ups. Input generation, setup, initial factorization and independent
validation are outside the timer. The order rotates each pass. CUDA timings
include synchronization before and after the measured work. All solvers use
float64. Every solution and both gradients are checked against an independent
full KKT solve on CPU. Any maximum absolute error above `1e-7` disqualifies
the timing. All methods passed, with worst error below `4.3e-11`.

**NVIDIA H100 80 GB**, PyTorch 2.9.1+cu128, CUDA 12.8.
[Raw times and source hashes](results/torch-h100.json)

| Case | Rows × columns | Batch | jkopt b61067e | jkopt 6920529 | qpth | Cached PyTorch |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Groups | 16 × 96 | 64 | 6.596 | 1.595 | 12.893 | 0.515 |
| Coupled | 32 × 96 | 64 | 16.388 | 1.648 | 12.972 | 0.556 |
| Coupled | 64 × 192 | 256 | 17.792 | 1.646 | 21.973 | 0.599 |

**Apple M1 Pro CPU**, PyTorch 2.15.0, one PyTorch thread.
[Raw times](results/torch-m1-pro.json)

| Case | Rows × columns | Batch | jkopt default Rust | jkopt Cholesky | qpth | Cached PyTorch |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Groups | 16 × 96 | 64 | 0.348 | 0.413 | 11.990 | 0.252 |
| Coupled | 32 × 96 | 64 | 1.977 | 0.415 | 14.551 | 0.243 |
| Coupled | 64 × 192 | 256 | 15.589 | 1.293 | 204.770 | 0.488 |

The CUDA default now reuses a checked Cholesky factor on these sizes.
The CPU default retains the Rust solver. Try `method="cholesky"` for repeated
coupled systems. The specialized PyTorch baseline was fastest throughout.
It precomputes the weighted matrix and factor, uses ordinary autograd and
omits runtime validation and residual checks. qpth 0.0.18 uses its batched
interior-point solver with the redundant inequality `0 x ≤ 1` because its
empty inequality path failed. Its extra positive-definiteness check is off.
These small synthetic workloads do not establish performance on general QPs,
larger sparse systems or workloads that update the matrix each step.

To reproduce in a separate Python 3.12 environment with PyTorch installed,
run the commands from the repository root with that environment active.
The comparison dependencies are optional. Use the CUDA command only on
an NVIDIA host. It loads the previous version from a local Git snapshot.

```sh
mise exec -- python -m pip install . 'qpth==0.0.18' 'cvxpy==1.7.5' 'numpy==1.26.4'
OPENBLAS_NUM_THREADS=1 python benchmarks/torch_layers.py --repeats 21

mkdir -p .cache/previous/jkopt_previous
for file in __init__ layer _device; do
  git show "b61067e:python/jkopt/$file.py" > ".cache/previous/jkopt_previous/$file.py"
done
PYTHONPATH=.cache/previous OPENBLAS_NUM_THREADS=1 python benchmarks/torch_layers.py --device cuda --previous --repeats 21
```

### Fixed projections

For frozen coefficients and changing costs and targets, `layer.fixed()`
precomputes a dense linear map. The following run at `12ce5ac` uses the
same workloads, validation, 21 measured passes and three warm-ups as
above. Both the linear map and cached PyTorch Cholesky factor are built
outside the timer. The benchmark includes packing the costs and targets,
one forward pass and gradients for both inputs. Neither fixed method
checks residuals in the timed region. The full jkopt layer does.

The GPU reported **NVIDIA H200** for this run. The H100 table above is
from an earlier run. Each speedup below uses the baseline on the same
device in the same run.

| Device | Case | Batch | Full jkopt (ms) | Cached PyTorch (ms) | jkopt fixed (ms) | Cached / fixed |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| M1 Pro | Groups | 64 | 0.298 | 0.206 | 0.061 | 3.37× |
| M1 Pro | Coupled | 64 | 1.971 | 0.218 | 0.083 | 2.63× |
| M1 Pro | Coupled | 256 | 14.728 | 0.465 | 0.253 | 1.84× |
| H200 | Groups | 64 | 1.726 | 0.551 | 0.287 | 1.92× |
| H200 | Coupled | 64 | 1.579 | 0.554 | 0.270 | 2.05× |
| H200 | Coupled | 256 | 1.639 | 0.596 | 0.262 | 2.27× |

Maximum absolute error for the fixed map and its two gradients was below
`6.3e-15` on these float64 batches. These are steady-state timings for
small equality projections. The map costs extra storage and setup, and
cannot represent changing coefficients or inequalities. To repeat the
current comparison, use the CPU command above or run
`python benchmarks/torch_layers.py --device cuda --repeats 21` on CUDA.
See the raw [M1 Pro](results/fixed-m1-pro.json) and
[H200](results/fixed-h200.json) samples.

### Inequality projections

The [mixed QP benchmark](torch_inequalities.py) measures one forward pass
and the gradients of a scalar loss with respect to costs and targets.
Every sample has 16 variables, one fixed-total equality and 32 bounds.
Allocation uses nonnegative variables and changing capacities. Coupled
bounds apply to linear combinations of neighboring variables. The interior
control leaves every inequality slack. Costs, targets and upstream gradients
change on each pass. The matrix and positive diagonal curvature stay fixed.

**Apple M1 Pro CPU**, PyTorch 2.15.0, one thread, nine measured passes.
[Raw timings and errors](results/inequalities-m1-pro.json)

| Case | Batch | jkopt 055cf43 (ms) | jkopt d3e4fbc (ms) | qpth (ms) | CVXPYLayers (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Allocation | 32 | 5.114 | 1.433 | 10.632 | 52.311 |
| Allocation | 1,024 | 101.232 | 7.210 | 193.690 | 1,275.004 |
| Coupled | 1,024 | 102.669 | 8.416 | 205.513 | 1,352.944 |
| Interior | 256 | 3.360 | 1.162 | 43.572 | 310.576 |

**NVIDIA H100 80 GB**, PyTorch 2.9.1+cu128, CUDA 12.8, eleven measured passes.
[Raw timings, errors and source hashes](results/inequalities-h100.json)

| Case | Batch | jkopt 055cf43 (ms) | jkopt d3e4fbc (ms) | qpth (ms) |
| --- | ---: | ---: | ---: | ---: |
| Allocation | 32 | 10.415 | 4.326 | 19.424 |
| Allocation | 1,024 | 20.844 | 7.200 | 35.219 |
| Coupled | 1,024 | 20.547 | 8.391 | 34.703 |
| Interior | 256 | 3.087 | 3.102 | 20.012 |

At batch 1,024 the [active-set changes](../docs/architecture.md#differentiable-inequalities)
cut median time by 12.2–14.0× on the Mac and 2.45–2.89× on the H100.
The H100 interior median increased by 0.5% with overlapping timing ranges.
These small synthetic problems have up to 14 strictly binding inequalities
per sample. Results may differ near switching boundaries, with larger
matrices, or when training through matrix coefficients.

Each entry is the median wall time after two warm-ups. Method order rotates
each step. Inputs are already on the target device. Setup, data generation
and reference checks are outside the timer. CUDA timings include a final
synchronization. All methods use float64. qpth 0.0.18 uses its batched
interior-point method with `eps=1e-10` and the extra curvature check off.
CVXPYLayers 0.1.9 uses SCS with `eps=1e-9` and dense diffcp derivatives,
one job in each direction. This backend runs on CPU, so the CUDA comparison
excludes it.

The generator plants the optimum and multipliers. An independent CPU solve
of the full saddle system on the known binding rows supplies both reference
gradients. A maximum absolute error above `1e-5` in any output on any pass
disqualifies that timing. All passed. Worst errors across the two runs
were below `7.8e-15` for both jkopt versions, `1.5e-7` for qpth and
`4.1e-8` for CVXPYLayers. The H100 also passed 48 randomized mixed-constraint
cases checking gradients for all five input families on a separate CUDA stream.

To reproduce, use a Python 3.12 environment with the corresponding PyTorch
build. Run the CUDA command on an NVIDIA host. The optional comparison
packages are separate from jkopt's runtime dependencies.

```sh
python -m pip install 'qpth==0.0.18' 'numpy==1.26.4' 'cvxpy==1.7.5'
# CPU comparison only
python -m pip install 'cvxpylayers==0.1.9' 'diffcp==1.1.4' 'scs==3.3.2'
mkdir -p .cache/inequality-base/jkopt_previous
for file in __init__ layer _device _inequality; do
  git show "055cf43:python/jkopt/$file.py" > ".cache/inequality-base/jkopt_previous/$file.py"
done
export PYTHONPATH=python:.cache/inequality-base
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python benchmarks/torch_inequalities.py --previous --repeats 9
python benchmarks/torch_inequalities.py --device cuda --previous --repeats 11
```

#### Fused inequality solves on H100

A second run compared `0d903c7` with the [fused pivot implementation](../docs/architecture.md#fused-cuda-pivots)
at `259f61b`. Both revisions and qpth 0.0.18 ran together on an **NVIDIA
H100 80 GB** with PyTorch 2.9.1+cu128, CUDA 12.8 and Triton 3.5.1.
The four cases, seed and checks match the inequality study above. The table
uses medians of 21 synchronized forward and backward passes after two warm-ups.
The first compilation falls outside these steady-state timings.

| Case | Batch | Previous (ms) | Fused (ms) | qpth (ms) | Previous / fused | qpth / fused |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Allocation | 32 | 5.139 | 3.037 | 23.793 | 1.69× | 7.83× |
| Allocation | 1,024 | 8.127 | 3.654 | 40.162 | 2.22× | 10.99× |
| Coupled | 1,024 | 9.308 | 3.477 | 39.844 | 2.68× | 11.46× |
| Interior | 256 | 3.778 | 3.036 | 24.603 | 1.24× | 8.10× |

Fused and previous timing ranges were disjoint in all four cases. The
maximum absolute error across solutions and both gradients was below
`1.1e-14` for fused jkopt and `8.8e-15` for the previous version. All
methods passed the shared `1e-5` gate. These results cover one GPU and
small synthetic QPs with 33 rows. They exclude one-time setup costs.

The [raw report](results/fused-h100.json) includes source hashes, individual
times, CUDA tests and dispatch counters. Counting warm-ups, all 184 forward
and adjoint calls used the kernel. Three of 107,456 individual sample solves
retried with packed Cholesky. Retry time is included. The CUDA suite checked
48 mixed problems on a separate stream, strided inputs, 33 and 64 rows, and
a singular adjoint that must request recovery.

To reproduce the timings, use the CUDA environment above with a C compiler
available for Triton. In the inequality reproduction commands, extract the
previous files from `0d903c7` and use `--repeats 21`. The standalone command
prints timings and errors. The recorded run also counted nonempty returns
from `_fused_duals` and calls and sample counts in `_torch_duals`.

## Higher derivatives and replay

On an NVIDIA H100 80 GB, [eight CUDA checks](results/torch-higher-h100.json)
passed with PyTorch 2.15.0+cu132. They included an eager Hessian product
on three distinct faces, a compiled forward and first derivative with
`aot_eager`, and five replays of a captured compact projection and its
cost and target gradients. The [training example](../examples/sensitivity.py)
checked a mixed derivative and reduced held-out mean squared error from
0.05305 to 0.00000831. The measurement is a correctness run. It does
not establish throughput or a speedup over a dense solve.

On the Mac, seeds 0 through 2047 also checked compact and full projections
and double-precision Hessian products against independent dense solves.
Run the installed package with

```sh
mise run check-python
PYTHONPATH=python/tests JKOPT_FUZZ_CASES=2048 .cache/pytorch/bin/python -m unittest test_higher test_fuzz
```

## Quadratic layer

The [layer benchmark](harnesses/layer.rs) times a complete forward pass
and a vector-Jacobian product. Each sample has 768 variables and 256
soft rows. The batch shares one sparse matrix and unit diagonals. The
harness chooses primal, dual and adjoint vectors first, then constructs
inputs that make them solutions. It checks all four vectors after each
timed pass, including the warm-up. This is a synthetic workload.

```sh
mise exec -- cargo bench --locked --bench layer
mise exec -- cargo bench --locked --bench layer --features wgpu -- wgpu
mise exec -- cargo bench --locked --bench layer --features cuda -- cuda
```

On an Apple M1 Pro, each run used one untimed warm-up and seven timed
passes. The table reports the median of three run medians. Setup and
shader compilation were outside the timer. Each pass cleared the warm
start and included input packing, transfers, iteration, verification and
gradient assembly. Both paths used tolerance `1e-8`, check interval 16
and a 128-iteration budget. The GPU used double-precision refinement on
the host. Across all runs the maximum absolute error against the planted
vectors was below `1.3e-9`.

| Batch | CPU, one thread, f64 | Mac GPU, f32 | GPU samples/s |
| ---: | ---: | ---: | ---: |
| 1 | 0.169 ms | 8.011 ms | 125 |
| 32 | 5.583 ms | 11.234 ms | 2,849 |
| 256 | 44.665 ms | 25.359 ms | 10,095 |

At batch 256 the GPU achieved 1.76× the throughput of one CPU thread.
The CPU was faster at both smaller batch sizes. The separate PyTorch CUDA
experiment above uses different inputs and a different implementation.

### H100 paired layer runs

On an NVIDIA H100 80 GB HBM3, jkopt CUDA improved both time and error
on four of five shapes against the same Rust layer on one CPU thread in
f64. The smallest problem was much slower on CUDA. Device choice remains
explicit. These are forward and backward passes on planted sparse QPs,
so the CPU comparison does not measure a general LP or SOCP solver.

| Rows | Batch | f32 time Δ | f32 error Δ | f64 time Δ | f64 error Δ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 1 | +1,213.23% | −50.40% | +1,213.93% | −50.43% |
| 256 | 33 | −28.08% | −68.75% | −28.23% | −68.84% |
| 256 | 256 | −60.04% | −69.78% | −54.98% | −69.94% |
| 65,536 | 1 | −64.96% | −90.42% | −60.17% | −90.41% |
| 131,072 | 1 | −65.27% | −92.82% | −61.52% | −92.84% |

Each delta is 100 × (CUDA median / CPU median − 1). The error for one
pass is the largest absolute difference from the planted primal, dual,
cost gradient or target gradient. Both devices used tolerance 1e-8 and
128 iterations at most. Each matrix has m rows, 3m columns and 9m nonzeros before
merging duplicates. The largest has 393,216 variables. The [120 raw passes](results/traces/families/layer-trials.tsv)
include round zero for each device and shape, which is excluded from
the [seven-round medians and ranges](results/traces/families/layer.tsv).
Only the first shape necessarily includes cold kernel compilation.
The harness rotates method order, changes the sine phase by 0.13 per
round and resets warm starts. The timer includes host transfers and gradient
assembly. Setup, generation and comparison to planted answers are excluded.
The experiment used solver revision `7827c0e` with the paired harness.
The H100 also passed the mixed-cone and quadratic CUDA smoke test.

```sh
mise exec -- cargo bench --locked --bench layer --features cuda -- cuda --paired > layer-trials.tsv
mise exec -- python3 scripts/report_layer.py < layer-trials.tsv > layer.tsv
```

## Netlib

[`netlib.tsv`](netlib.tsv) lists the 91 feasible Netlib linear programs with
their size, a tier, a reference objective from HiGHS, and the SHA-256 of the
compressed file. Tier 0 holds 10 tiny instances, tier 1 adds 32 small ones,
tier 2 adds the remaining 49.

```sh
python3 -I scripts/fetch_benchmarks.py --tier 2
mise exec -- cargo bench --bench netlib -- --tier 2 --precision f32 --tolerance 1e-8 --time-limit 10
```

The harness prints one TSV row per instance to standard output and a summary
to standard error. Options: `--method auto|pdhg|simplex`, `--suite`, `--tier`, `--device`, `--threads`, `--precision`,
`--tolerance`, `--time-limit`, `--check-every`, `--only <name>`. A device other
than one CPU thread needs its feature, for example
`cargo bench --bench netlib --features wgpu -- --device wgpu --precision f32`.

What the summary reports:

- **Solved.** The solver returned `Optimal`, which means the relative primal
  residual, dual residual and objective gap, measured in `f64` on the original
  problem, are all at or below the tolerance.
- **SGM10 time.** Shifted geometric mean of wall-clock seconds with a shift of
  10 s. An unsolved instance counts as the time limit.
- **SGM10 iterations.** The same mean over iteration counts.
- **Worst objective error.** The largest relative difference from the HiGHS
  objective among solved instances. It can exceed the tolerance, because the
  tolerance bounds residuals and not the distance to the optimum.

### Compare CPU solvers locally

Use [the comparison runner](../scripts/compare_netlib.py) with `uv` and
`mise`. The script pins the Python dependencies. It builds jkopt locally
with `direct` and uses the default PDHG method. Start with tier 0 before
running all 91 LPs. Results go to stdout as TSV and summaries to stderr.

```sh
mkdir -p .cache/runs
python3 -I scripts/fetch_benchmarks.py --tier 2
uv run scripts/compare_netlib.py --tier 0 > .cache/runs/smoke.tsv
uv run scripts/compare_netlib.py --tier 2 --rounds 5 --solvers jkopt highs highs-default > .cache/runs/paired.tsv
uv run scripts/compare_netlib.py --tier 2 --solvers pdlp > .cache/runs/pdlp.tsv
```

- All CPU solvers use one thread, fresh sessions and a 10 s budget per LP.
  `--tolerance` defaults to `1e-4`. `highs` sets primal, dual, optimality and
  IPM tolerances to that value. `highs-default` keeps HiGHS's internal defaults.
  `highs-ipm` and `highs-simplex` select the named algorithm with the same
  tightened settings as `highs`. Both retain HiGHS presolve and IPM keeps
  its default crossover setting. `auto` runs jkopt with `direct` enabled.
  PDLP uses the requested absolute and relative tolerances.
- Time covers solver setup and execution after reading or converting the model.
  For jkopt the timer starts before `Solver::new`. For the Python bindings it
  covers the native solve call. Parsing, exporting and scoring are outside the
  timer. A late result or a failed check costs the full budget in SGM10.
- HiGHS reads the original LP for scoring. The Rust harness exports named
  primal and dual values with `--points <existing-empty-directory>`. Python
  checks the ordering and recomputes Ax, Aᵀy, bound violations, reduced costs
  and the relative objective gap using NumPy. Every solver needs `Optimal`
  and all three residuals within the same tolerance. Relative error against
  the manifest objective is reported separately.
- Each round reverses the previous solver order. The summary compares paired
  SGM10 ratios and counts wins using each LP's median charged time. A second
  timing summary uses only LPs where all solvers pass every round, including
  the reference objective check. Its membership depends on the solver list. For
  accuracy it takes the largest of the three residuals in each round and
  uses the median of those maxima per LP. Pairwise comparisons include
  only LPs that both solvers verified in every round. At errors near
  `1e-15`, rounding alone can change which solver has the smaller value.
  Use `--tier 2 --only greenbea` to investigate a single case. For a local Metal
  comparison, `--device wgpu` runs jkopt in `f32` with host refinement while
  the other solvers stay on CPU.

Check the scorer on a small analytic LP, including invalid and late points.

```sh
uv run --no-project --with highspy==1.16.1 --with ortools==10.0.0rc1 python -B scripts/test_compare_netlib.py
```

### Seeded LPs with known optima

Use `--generated-seed` to generate temporary MPS files and a manifest
locally. Each tier adds six LPs. Sizes 32, 192 and 512 each include
sparse assignment, assignment with explicit flow balance variables, and
resource packing. Each LP is paired with a copy whose rows and right-hand
sides are multiplied by powers of two between `2^-8` and `2^8`.

[The generator](../scripts/generated_lps.py) plants a feasible nonnegative
point `x`, sets `b = Ax`, chooses nonpositive row prices `y`, and sets
`c = Aᵀy + r` with `r ≥ 0` and `xᵀr = 0`. Thus `cᵀx = bᵀy` certifies the
reference objective before either solver runs. The comparison uses the
same point export, unscaled checks and timing rules as Netlib. Record the
seed and Python version when comparing runs.

```sh
uv run scripts/compare_netlib.py --generated-seed 20261212 --tier 2 --rounds 5 --time-limit 15 --tolerance 5e-9 --solvers auto simplex highs-default highs highs-ipm highs-simplex > .cache/runs/generated.tsv
```

### Three-round IPM comparison

On the M1 Pro, `auto` passed 91/91 Netlib LPs in every round. HiGHS IPM
1.16.1 passed 88/91. `grow15`, `grow22` and `greenbea` exceeded the
independent primal tolerance. Among the 88 shared passes, jkopt won 74
per-instance median times with a median speedup of 2.32×. No shared
case reached 20× on the three-round medians. The shifted geometric mean
on the shared set favored HiGHS at 65.72 ms versus 94.09 ms for jkopt.
The worst of the three residuals was smaller for jkopt on 41, larger on
44 and tied on three. [Netlib results](results/netlib-ipm-m1-pro.tsv).

With [seed 771092](results/generated-771092-m1-pro.tsv), all 18
generated LPs passed for both solvers. The median speedup was 51.44×,
with all 18 exceeding 20×. These are three structured families, three
sizes and their scaled copies. They exercise specialized dispatch.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
uv run --python 3.15 scripts/compare_netlib.py --solvers auto highs-ipm --tier 2 --time-limit 15 --rounds 3 --tolerance 5e-9
uv run --python 3.15 scripts/compare_netlib.py --solvers auto highs-ipm --tier 2 --time-limit 15 --rounds 3 --tolerance 5e-9 --generated-seed 771092
```

In a separate [alternating comparison](results/schur-m1-pro.tsv) with
three solves per method, the reduced Newton system lowered median
solve time on `pilot87` from 1.748 to 1.465 s and on `pilot` from 0.754
to 0.593 s. Both problems kept their original iteration counts.

### Sparse factors on Apple Silicon

The `direct` feature now enables `faer/std` on macOS arm64. This lets
the dense matrix products inside sparse factorizations use the host
cache sizes and reuse packing storage on the calling thread. It adds
no solver threads. The default build still has no CPU dependencies.
We tested an experimental Apple matrix kernel separately and left it
out after the initial five-case screen against the standard-library build.

On macOS 27.2.1 with an M1 Pro, an instrumented build spent 3.11 of
3.76 s in the 33 numerical factorizations on `dfl001`. The table uses
[three paired trials](results/netlib-dense-kernels-m1-pro.tsv) of
uninstrumented release binaries with the same five LPs as the workspace
experiment. Times are medians, with the new build first in rounds one
and three. Both builds used `direct,wgpu`, `auto` on one CPU thread,
`f64`, a tolerance of `5e-9` and a 15 s solve limit.

| Model | Before (`1a5bf27`) | After (`75dbeae`) | Iterations for both |
|---|---:|---:|---:|
| dfl001 | 3.841 s | 2.654 s | 33 |
| pilot87 | 1.514 s | 1.049 s | 51 |
| pilot | 0.613 s | 0.435 s | 59 |
| maros-r7 | 0.592 s | 0.452 s | 18 |
| greenbeb | 0.813 s | 0.828 s | 7,925 |

All 30 runs met the solver residual and reference objective checks.
Maximum process RSS went from 67.00 to 66.03 MiB. The last LP uses
simplex and ran 1.8% slower. Small changes can reflect machine load.

A [separate full run](results/netlib-dense-kernels-full-m1-pro.tsv)
used the CPU-only benchmark and independently checked the exported
primal and dual points in the original units. Both jkopt versions passed all 91 LPs at `5e-9`,
including the objective comparison. The largest primal residual was
`4.998e-9` on `greenbea` in both versions. The shifted geometric mean
with a 10 s shift fell 18.7%, from 96.94 to 78.81 ms. The new build
ran faster on 61 LPs. The largest slowdown was 18 ms on `greenbeb`.
Each solver ran once, with the earlier revision labeled `auto-before`.

HiGHS IPM 1.16.1 passed 88 of 91, with primal residuals above tolerance
on `grow15`, `grow22` and `greenbea`. On those 88 common passes, the new
build won 73 times with a median speedup of 2.29× and no 20× wins.
HiGHS had the lower shifted geometric mean with a 10 s shift, 67.84 ms
versus 76.79 ms. The largest remaining time deficits were 1.26 s on
`dfl001` and 0.61 s on `greenbeb`. These LPs informed development.

To repeat, build each revision separately and alternate which
binary runs first in each round. For the full run use `auto` alone
on the earlier revision and both solvers on the new revision.

```sh
mise exec -- cargo build --release --locked --features direct,wgpu --bin jkopt
python3 scripts/run_stress.py netlib --names dfl001 greenbeb pilot87 pilot maros-r7 --method auto --tolerance 5e-9 --seconds 15 --binary target/release/jkopt
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
uv run scripts/compare_netlib.py --solvers auto highs-ipm --tier 2 --time-limit 15 --rounds 1 --tolerance 5e-9
```

### Sparse factorization workspace experiment

On the M1 Pro, [three alternating trials](results/netlib-workspace-m1-pro.tsv)
compared `a41c74d` with a local variant that shared a single aligned
buffer between numeric LDLᵀ factorization and triangular solves. The
variant used the larger of the two scratch requirements when analyzing
the pattern, then reused the buffer on every refactorization.

All 30 runs passed with identical per-model iteration counts, objectives
and printed residuals. Median solve times differed by less than 2% on
each input, including the simplex case `greenbeb`. Median peak RSS rose
on three inputs, including `pilot87` from 43.72 to 48.12 MiB. The solver
keeps separate workspaces. The timing differences are too small to
establish a performance benefit.

```sh
python3 scripts/run_stress.py netlib --names dfl001 greenbeb pilot87 pilot maros-r7 --method auto --tolerance 5e-9 --seconds 15 --binary target/release/jkopt
```

### Check infeasibility certificates

[`infeasible.tsv`](infeasible.tsv) lists all 29 LPs in the
[Netlib infeasible collection](https://netlib.org/lp/infeas/).
The fetcher checks the SHA-256 of Netlib's [expander](https://netlib.org/lp/data/emps.c)
before compiling it with `cc`. It also checks each compressed file and the
expanded MPS. The two suites keep separate copies of `greenbea` because
[the feasible version has a repair](https://netlib.org/lp/infeas/readme).

```sh
python3 -I scripts/fetch_benchmarks.py --suite infeasible
mise exec -- cargo bench --locked --bench netlib --features direct -- --suite infeasible --time-limit 10
mise exec -- cargo bench --locked --bench netlib --features direct -- --tier 2 --precision f64 --time-limit 10
```

Each row reports the solve time and whether the solver returned `Infeasible`
with a Farkas certificate that verifies against the original LP. The command
fails if any selected LP misses either check. Use `--only <name>` to run one
case. The feasible sweep also fails if the solver reports an infeasible or
unbounded LP.

### Automatic LP selection

#### Measuring the 20× target

The runner compares `auto` with the fastest qualifying HiGHS configuration
**per LP**. A configuration qualifies if every round has a positive time
within budget, passes the independent KKT checks and meets the reference
objective tolerance. Divide the smallest qualifying HiGHS median by the
auto median. Report missing comparisons separately. A solver failure
never counts as a 20× speedup.

These runs used solver revision `70f4ddd`, an Apple M1 Pro, one CPU thread,
`f64`, HiGHS 1.16.1, Python 3.15.1, a 15 s limit and tolerance `5e-9`.
The four HiGHS configurations were defaults, tightened, IPM and simplex.
All five methods passed every round on the [generated LPs](#seeded-lps-with-known-optima).

| Generated seed | Rounds | Auto faster | At least 20× | Median speedup |
| --- | ---: | ---: | ---: | ---: |
| 20261212 (development) | 5 | 18/18 | 15/18 | 42.60× |
| 82711 | 3 | 18/18 | 15/18 | 43.11× |
| 432515 | 3 | 18/18 | 12/18 | 29.69× |
| 962003 | 3 | 18/18 | 16/18 | 40.47× |

The last three seeds were first run after the solver changes. These 54
cases cover the same three generated families, including scaled copies.
They test changes in data within a family. They give limited evidence for
other LP structures.

**Netlib tells a different story.** Across three rounds, auto passed
91/91. The fastest qualifying HiGHS median was available for 88 LPs.
Auto was faster on 47/88, reached 20× on 0/88 and had a median speedup
of 1.10×. On the 86 LPs passed by all five configurations, the median
round SGM10 was 94.83 ms for auto, 110.11 ms for default HiGHS and
63.21 ms for HiGHS IPM. On `dfl001`, `pilot87` and `greenbeb`, auto
took 3.736, 1.721 and 0.775 s. IPM took 1.260, 0.973 and 0.180 s.

The table below gives median milliseconds for the development seed.
The first two columns of times use three rounds each at `b0d828f` and
`2b31a29`. The last two use the five-round comparison above.

| LP | Previous auto | Reduced Newton | Final auto | Fastest HiGHS |
| --- | ---: | ---: | ---: | ---: |
| `packing-192` | 7.893 | 5.937 | 0.242 | 7.348 |
| `packing-192-scaled` | 7.664 | 5.270 | 0.226 | 7.706 |
| `packing-512` | 55.456 | 17.547 | 0.637 | 33.546 |
| `packing-512-scaled` | 57.236 | 16.387 | 0.643 | 32.306 |

The fixed-point method depends on finding a feasible split among tied
activities. On seed 432515 the two 512-row packing variants took 18.34
and 17.62 ms. The scaled case had relative objective error `3.06e-11`.
On the development seed both 512-row variants had zero measured objective
error. The separate suites verified 29/29 infeasibility certificates
and solved 600/600 control LPs.

```sh
mkdir -p .cache/runs
for seed in 20261212 82711 432515 962003; do
  rounds=3
  if [ "$seed" = 20261212 ]; then rounds=5; fi
  uv run scripts/compare_netlib.py --tier 2 --generated-seed "$seed" --rounds "$rounds" --time-limit 15 --tolerance 5e-9 --solvers auto highs-default highs highs-ipm highs-simplex > ".cache/runs/auto-$seed.tsv"
done
uv run scripts/compare_netlib.py --tier 2 --rounds 3 --time-limit 15 --tolerance 5e-9 --solvers auto highs-default highs highs-ipm highs-simplex > .cache/runs/auto-netlib.tsv
```

#### Earlier assignment and disjoint sum results

Two LPs that previously ran faster in HiGHS guided these changes. The
table gives median milliseconds over ten rounds per LP on an Apple M1 Pro,
one CPU thread, double precision, a 15 s limit and tolerance `5e-9`.
The previous auto measurements used `62435bf`. The remaining columns
come from alternating solver order at `ddc68f4` with HiGHS 1.16.1.

| LP | Previous auto | Auto | HiGHS defaults | HiGHS tightened | HiGHS IPM | HiGHS simplex |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `assignment-512` | 49.923 | 0.680 | 25.769 | 25.388 | 22.128 | 25.345 |
| `czprob` | 34.089 | 11.114 | 18.483 | 17.990 | 30.251 | 18.062 |

For each LP and round, auto was faster than each HiGHS configuration
and had no larger primal residual, dual residual, relative gap or
reference objective error. All 80 comparisons passed these componentwise
checks on the original LPs. On `assignment-512`, a separate check with
exact rational arithmetic on the exported values found feasible primal
and dual points with equal objectives of −8,847 for all five methods.
On `czprob`, eliminating disjoint sums reduced the model from 929 rows
and 3,523 variables to 486 rows and 2,186 variables. Auto's reconstructed
point had a relative primal residual of `1.04e-16`. The other three
errors rounded to zero.

Across all 18 generated LPs (seed `20261212`, Python 3.15.1), all five
methods passed every check in five rounds. Median SGM10 was 7.73 ms
for auto, 35.63 ms for default HiGHS and 13.62 ms for HiGHS IPM.
Auto was faster on 18/18 against defaults and 15/18 against IPM.
Full Pareto dominance still fails. For example, on `packing-512`,
IPM took 35.15 ms and auto took 57.22 ms. In a separate single round
auto passed all 91 Netlib LPs and all 18 generated LPs for each of
seeds `45`, `451` and `907`.

```sh
uv run scripts/compare_netlib.py --tier 2 --generated-seed 20261212 --only assignment-512 --rounds 10 --time-limit 15 --tolerance 5e-9 --solvers auto highs-default highs highs-ipm highs-simplex > .cache/runs/assignment-512.tsv
uv run scripts/compare_netlib.py --tier 2 --only czprob --rounds 10 --time-limit 15 --tolerance 5e-9 --solvers auto highs-default highs highs-ipm highs-simplex > .cache/runs/czprob.tsv
uv run scripts/compare_netlib.py --tier 2 --generated-seed 20261212 --rounds 5 --time-limit 15 --tolerance 5e-9 --solvers auto highs-default highs highs-ipm highs-simplex > .cache/runs/auto-generated.tsv
```

#### Before matching and disjoint sum reduction

Five rounds on an Apple M1 Pro used one CPU thread, double precision,
a 15 s limit per LP and the independent `5e-9` checks. Solver order
reversed each round. All verified solutions also passed the objective
check. The common column uses a fixed set of 86 LPs. The final column
charges 15 s for any failure. Both report the median round SGM10.

| Method | Passed every round | Common 86 | All 91 with penalties |
| --- | ---: | ---: | ---: |
| jkopt auto | 91/91 | 95.32 ms | 102.52 ms |
| HiGHS defaults | 86/91 | 109.77 ms | 625.41 ms |
| HiGHS tightened | 87/91 | 109.42 ms | 527.30 ms |
| HiGHS simplex | 87/91 | 111.39 ms | 529.44 ms |
| HiGHS IPM | 88/91 | 64.15 ms | 374.06 ms |

The earlier [simplex run](#simplex) measured 220.74 ms on the same
86 LPs in a separate single round. Netlib informed the selection rules.
On these 86 LPs, jkopt beat default HiGHS on 47 individual median times.
Its worst residual was lower on 34, higher on 49 and tied on 3. The
median SGM10 met the 100 ms target on this set. Individual rounds
ranged from 93.8 to 100.03 ms.

HiGHS 1.16.1 IPM had the lowest aggregate time on that set. Its returned
points exceeded the primal tolerance on `grow15`, `grow22` and `greenbea`. The largest
jkopt primal residual was `4.998e-9` on `greenbea`, close to the cutoff.
The largest relative reference objective error was `2.88e-10` on `dfl001`.

On the 88 cases shared by jkopt and HiGHS IPM, jkopt had the lower
median time on 72. A few expensive cases account for much of
the remaining gap. The table gives median seconds for three of them.

| LP | jkopt auto | HiGHS defaults | HiGHS IPM |
| --- | ---: | ---: | ---: |
| `dfl001` | 3.750 | 4.522 | 1.268 |
| `pilot87` | 1.693 | 2.509 | 0.986 |
| `greenbeb` | 0.772 | 0.366 | 0.180 |

The separate infeasibility suite verified 29/29 certificates. The control
benchmark solved all 600 LPs across cold, warm and shifted starts. At
horizon 20 the median warm solve took 0.226 ms and the cold solve took
1.807 ms. Both horizons used the simplex path.

```sh
uv run scripts/compare_netlib.py --tier 2 --time-limit 15 --rounds 5 --tolerance 5e-9 --solvers auto highs-default highs highs-ipm highs-simplex > .cache/runs/auto-netlib.tsv
mise exec -- cargo bench --locked --bench netlib --features direct -- --suite infeasible --method auto --time-limit 2 --tolerance 5e-9
mise exec -- cargo bench --locked --bench mpc --features direct -- --method auto --horizons 10,20 --steps 100 --tolerance 5e-9
```

On the [seeded LPs](#seeded-lps-with-known-optima) generated after
method selection was fixed, all six configurations passed 18/18 in each
of five rounds. With seed `20261212` and Python 3.15.1 the median SGM10
was 23.07 ms for jkopt auto, 25.79 ms for jkopt simplex, 35.18 ms for
default HiGHS, 35.13 ms for tightened HiGHS, 35.25 ms for HiGHS simplex
and 13.30 ms for HiGHS IPM. The 512-worker assignment took 52 ms in
auto and 25 ms in default HiGHS. Packing at size 512 took 56 ms in auto
and 181 ms in default HiGHS. These synthetic families provide a check
on generalization beyond Netlib. Broader production workloads remain
untested.

### Simplex

Use `simplex` in the comparison runner to test the dependency-free CPU
solver. The `jkopt` entry continues to run PDHG with `direct`. For these
measurements the machine was an M1 Pro and every solver ran on one CPU
thread in `f64`. The Netlib cases were used during development.

```sh
uv run scripts/compare_netlib.py --tier 1 --time-limit 2 --rounds 5 --tolerance 1e-8 --solvers simplex jkopt highs highs-default > .cache/runs/simplex-netlib.tsv
uv run scripts/compare_netlib.py --tier 2 --time-limit 15 --rounds 1 --tolerance 1e-8 --solvers simplex highs-default highs > .cache/runs/simplex-all.tsv
mise exec -- cargo bench --locked --bench netlib -- --method simplex --suite infeasible --time-limit 2 --tolerance 1e-8
mise exec -- cargo bench --locked --bench mpc -- --method simplex --horizons 10,20 --steps 100 --tolerance 1e-8
```

**Small LPs.** Each of five rounds checked the original LP at `1e-8`. Both
jkopt methods passed all 42 LPs, including the objective check. Both
HiGHS configurations reported 42 optimal solutions. The independently
measured primal residuals for `grow15` and `grow22` were about `1.23e-8`
and `1.22e-8`. To separate speed from the two time penalties, the timing
column uses only the 40 LPs that passed every check in every round for
all four configurations.

| Method | Verified | Median SGM10 on common 40 |
| --- | --- | --- |
| jkopt revised simplex | 42/42 | 3.13 ms |
| jkopt PDHG with `direct` | 42/42 | 13.76 ms |
| HiGHS 1.16.1 defaults | 40/42 | 4.23 ms |
| HiGHS 1.16.1 at `1e-8` | 40/42 | 4.27 ms |

On the common 40, revised simplex won 29 individual median times against
default HiGHS. Across all 42 LPs the median SGM10 was 4.68 ms, down from
8.89 ms for the previous revised simplex implementation and 19.96 ms for
the dense simplex baseline in separate five-round runs.

**Full Netlib suite.** One round used a 15 s limit per LP and the same
independent `1e-8` check. Every verified solution also passed the reference
objective check. Both HiGHS configurations exceeded the primal tolerance
on `grow15`, `grow22` and `greenbea`. The largest jkopt primal residual
was `9.9983e-9` on `greenbea`, just inside the limit.

| Method | Verified | SGM10 on common 88 | SGM10 with 15 s per failure |
| --- | --- | --- | --- |
| jkopt revised simplex | 91/91 | 225.46 ms | 222.51 ms |
| HiGHS 1.16.1 defaults | 88/91 | 114.29 ms | 420.58 ms |
| HiGHS 1.16.1 at `1e-8` | 88/91 | 112.76 ms | 419.05 ms |

HiGHS was faster overall on the 88 shared passes. jkopt won 41 of those
against default HiGHS. The difference on `dfl001` alone accounted for
6.72 s of the 13.46 s total time gap. The penalty for failed checks
explains why jkopt ranked first across all 91.

The previous revised simplex implementation (`429aa18`) verified 90/91
under the same settings in a separate run. On those 90 LPs, SGM10 fell
from 257.68 ms to 139.93 ms. The old solver also timed out on `dfl001`
in a separate 120 s run.

| LP | Previous simplex | Current simplex | Default HiGHS |
| --- | --- | --- | --- |
| `dfl001` | >15 s | 11.21 s | 4.50 s |
| `pilot87` | 7.38 s | 4.45 s | 2.45 s |
| `pilot` | 2.82 s | 1.25 s | 0.75 s |
| `d2q06c` | 2.97 s | 1.11 s | 0.60 s |
| `fit2d` | 1.11 s | 0.056 s | 0.093 s |

**Tighter accuracy.** On the same machine, a separate round at `5e-9`
with the strict check for open bounds verified 91/91 LPs and their
reference objectives. Each failed check costs 15 s in the last column.

| Method | Verified | SGM10 on common 86 | SGM10 on all 91 |
| --- | ---: | ---: | ---: |
| jkopt revised simplex | 91/91 | 220.74 ms | 227.23 ms |
| HiGHS 1.16.1 defaults | 86/91 | 110.90 ms | 626.53 ms |
| HiGHS 1.16.1 at `5e-9` | 87/91 | 107.92 ms | 525.78 ms |

Momentum in the final projection loop recovered `greenbea` with a primal
residual of `4.998e-9`. Starting pricing at `1e-8` recovered `dfl001` in
11.44 s after a timeout with strict pricing from the start. The independent
checker still applied `5e-9` throughout. Reproduce with

```sh
uv run scripts/compare_netlib.py --tier 2 --time-limit 15 --rounds 1 --tolerance 5e-9 --solvers simplex highs-default highs > .cache/runs/simplex-tight.tsv
```

**Pricing and rebuild experiments.** The following trials used the same
settings with `--solvers simplex`. Each row is a single run. All variants verified
91/91 LPs and passed the objective check. The control and trials predate
the strict check for improving directions at infinite bounds.

| Variant | SGM10 | `dfl001` | `pilot87` | `maros-r7` |
| --- | ---: | ---: | ---: | ---: |
| Control (`4494d7b`) | 221.38 ms | 11.15 s | 4.50 s | 1.40 s |
| Alternate dual edge (`7f9a3a9`) | 230.89 ms | 10.30 s | 4.22 s | 2.67 s |
| Sampled inverse defect (`3518d37`) | 235.52 ms | 11.51 s | 4.15 s | 2.69 s |
| Pivot discrepancy alone | 221.45 ms | 11.51 s | 4.20 s | 1.27 s |

The alternate edge trial priced the runner-up after three consecutive
zero-price pivots. It took the alternative only if its final breakpoint
was positive after accounting for bound flips. This saved time on
`dfl001` and `d2q06c` but cost more overall.

The inverse defect trial measured the effect of an update on `I − BH`,
where `H` is the stored approximate inverse. For a column `a` replacing
column `p` and stored update `d`, the increment has spectral norm
`‖a − Bd‖₂ ‖e_pᵀH‖₂ / |d_p|` in exact arithmetic. The second factor
divided by the pivot magnitude is already available from the edge weight.
The trial summed these estimates every 16 updates and whenever the
two pivot estimates differed by more than `1e-10` relative to the
forward pivot. It rebuilt above `1e-5`. Sampling can miss errors between
checks. A separate control rebuilt on a relative pivot discrepancy above
`1e-8` alone. None showed a suite-wide speed advantage.

**Infeasible LPs.** Revised simplex returned verified certificates on
all 29 cases within two seconds each. The old dense tableau limit had
excluded six of these cases.

**Reusing a basis.** The closed-loop control benchmark changes the initial
state bounds after every step. All 100 solves passed in each mode at
each horizon. Times exclude setup. Warm and shifted statistics exclude
the first solve. Each mode runs its own trajectory from the same initial
state and noise seed.

| Variables | Mode | Median iterations | Median solve | p95 solve |
| --- | --- | --- | --- | --- |
| 186 | Cold | 175 | 0.661 ms | 0.776 ms |
| 186 | Warm | 9 | 0.063 ms | 0.292 ms |
| 186 | Shifted | 11 | 0.090 ms | 0.295 ms |
| 366 | Cold | 279 | 1.716 ms | 2.469 ms |
| 366 | Warm | 19 | 0.226 ms | 0.476 ms |
| 366 | Shifted | 22 | 0.256 ms | 0.744 ms |

### Local comparison results

All three configurations used one Apple M1 Pro CPU thread, `f64`, 10 s per LP
and an independent `1e-4` check. Five rounds alternated solver order
on a working tree based on `04de410`. The objective column counts
verified solutions within `1e-4` of the HiGHS reference under the relative
error measure above. The residual column gives the median across LPs of
each LP's largest residual, summarized across rounds as described above.
We used these same problems to tune refinement. The results describe this
machine and this set of problems.

| Solver | Verified | Objective | Median residual | Median SGM10 | SGM10 range |
| --- | --- | --- | --- | --- | --- |
| jkopt PDHG with `direct` | 91/91 | 91/91 | 9.04e-16 | 0.1042 s | 0.1039–0.1067 s |
| HiGHS 1.16.1 defaults | 91/91 | 91/91 | 1.03e-15 | 0.1116 s | 0.1111–0.1130 s |
| HiGHS 1.16.1 at `1e-4` | 91/91 | 89/91 | 1.46e-15 | 0.1234 s | 0.1224–0.1255 s |

**Time.** jkopt had the lowest SGM10 in every round. Its median paired
time ratio was 0.935 against default HiGHS and 0.847 against HiGHS at
`1e-4`. On individual problems jkopt was faster on 11/91 and 10/91,
respectively. The largest savings against default HiGHS came from
`dfl001` (1.59 s vs 4.38 s) and `pilot87` (1.36 s vs 2.46 s).

**Accuracy.** jkopt had smaller residuals on 56/91 LPs against default
HiGHS and 67/91 at matched tolerances. If residuals below `1e-12` count
as equal, the comparison with default HiGHS becomes 11 wins, 8 losses
and 72 ties. Both passed `1e-8` on 88/91 LPs. The largest residual was
1.05e-5 for jkopt on `dfl001` and 1.47e-8 for default HiGHS on `greenbea`.
The largest relative objective errors were 8.41e-5 and 8.20e-14,
respectively, against the HiGHS-derived references.

A separate single run of OR-Tools PDLP 10.0.0rc1 verified 84/91, with
54/91 also within the objective tolerance and SGM10 of 1.226 s. Five LPs
timed out. PDLP reported `Optimal` for `boeing2` and `sierra`, but the
independent gap check exceeded `1e-4` on both.

### Before active set refinement of the interior point

In an earlier five-round run, jkopt solved all 91 LPs at the same tolerance
with a median SGM10 of 0.108 s. Default HiGHS took 0.122 s and HiGHS at
`1e-4` took 0.133 s. The largest jkopt residual was higher than default
HiGHS on all 91 LPs. Two jkopt objective errors exceeded `1e-4`, with
1.28e-3 on `greenbea` and 1.07e-4 on `dfl001`.

### Before early interior point refinement

Before the refinement changes, PDHG with `direct` passed 89/91 at `1e-4`
in `f64` with 10 s per LP. One local run with setup included measured
0.714 s SGM10. Earlier solve-only measurements improved from 87/91 to
89/91. The two additional solves were `fit2d` and `pilot`. The feasible
versions of `greenbea` and `greenbeb` timed out. There were no false positives,
and all 29 infeasible LPs had verified certificates. The earlier solve-only
run took 0.684 s SGM10 with a maximum relative objective error of 2.04e-3.

### Earlier results without refinement

Apple M1 Pro, one thread, 10 s limit per instance, one run each, commit
`353a1d7`. Solved counts and iteration counts are deterministic. Times were
taken on a machine with other load and are indicative only.

| Tolerance | Precision | Solved | SGM10 time | SGM10 iterations | Worst objective error |
| --- | --- | --- | --- | --- | --- |
| `1e-4` | `f64` | 87 / 91 | 0.86 s | 9467 | 2.0e-3 |
| `1e-4` | `f32` | 86 / 91 | 0.88 s | 9533 | 2.0e-3 |
| `1e-8` | `f64` | 82 / 91 | 1.50 s | 21030 | 1.1e-7 |
| `1e-8` | `f32` | 82 / 91 | 1.50 s | 20986 | 8.5e-8 |

Unsolved at `1e-4` in `f64`: `fit2d`, `pilot`, `greenbea`, `greenbeb`. The
`f32` run also misses `tuff`. With a 60 s limit `fit2d` and `pilot` solve, in
11 s and 28 s, and the two `greenbe` instances do not: 89 of 91.

Of the 86 instances that both precisions solve at `1e-4`, 83 take iteration
counts within 10 percent of each other.

Geometric-mean scaling, added in `353a1d7`, moved single instances a long way
in both directions. `perold` went from unsolved to 45 thousand iterations.
`ganges` went from 1.3 thousand to 63 thousand, and `tuff` from 130 thousand
to 1.03 million. Before it the counts were 85 and 85 at `1e-4` and 79 and 80
at `1e-8`.

For orientation, OR-Tools PDLP on the same files solved 87 at `1e-4` and 80 at
`1e-8`, with one thread and a 30 s limit. The limits differ, so the counts are
not a like-for-like comparison.

### Recorded results on a GPU

Same machine, wgpu on Metal, `f32`, one run each, commit `57c6c75`. The limit
is longer than on the CPU because these problems are small for a GPU: a step
costs about 45 microseconds on the smallest instances, against half a
microsecond on one CPU thread.

| Tolerance | Instances | Limit | Solved | SGM10 time | SGM10 iterations | Worst objective error |
| --- | --- | --- | --- | --- | --- | --- |
| `1e-4` | all 91 | 60 s | 89 / 91 | 2.31 s | 10260 | 2.0e-3 |
| `1e-8` | tiers 0 and 1, 42 | 120 s | 41 / 42 | 2.05 s | 10360 | 2.1e-8 |

- **Same limit on the CPU.** One CPU thread in `f32` with the same 60 s limit
  also solves 89 of 91, with an SGM10 time of 1.84 s (one run, commit
  `bf8e273`). The solved sets differ by one instance each way: the CPU solves
  `tuff` in 50 s and the GPU does not, and the GPU solves `greenbeb` in 52 s
  and the CPU does not. Both miss `greenbea`. Over the whole set one CPU
  thread is still the faster device.
- **The arithmetic agrees.** Of the 88 instances that both solve, 71 take
  exactly the same number of iterations and 83 are within 10 percent.
- **Unsolved at `1e-8`**: `tuff`, which the CPU also misses. This run is the
  check that the device's arithmetic does not break the correction scheme.
- **Where the GPU already wins.** `dfl001` (36 thousand nonzeros) is 2.1 times
  faster than one CPU thread, `maros-r7` (145 thousand) 1.5 times, `pilot87`
  1.2 times. Everything smaller is slower.
- **Long rows.** Before rows were split (commit `968de0a`) the same run solved
  86 with an SGM10 time of 3.29 s. Splitting made `d6cube` 12 times faster and
  `fit2p` 8 times. A threshold of 48 nonzeros instead of 128 was 6 percent
  slower over the set.

**Check cadence on the GPU**, measured at commit `968de0a`, one run each. A
check costs one synchronization, so fewer checks pay more than on the CPU.

| `--check-every` | Tiers 0 and 1, SGM10 time | Assignment of 708, solve time |
| --- | --- | --- |
| 32 | 1.84 s | |
| 64 | 1.65 s | 4.97 s |
| 128 | 1.29 s | 4.56 s |
| 256 | 1.29 s | 4.71 s |
| 512 | | 5.52 s |

The default stays at 64, which is the best value on the CPU. Pass
`--check-every 128` on a GPU.

## Independent infeasibility checks

```sh
rays=$(mktemp -d)
mise exec -- cargo bench --locked --features direct --bench netlib -- --method auto --suite infeasible --time-limit 10 --rays "$rays"
uv run --python 3.15 scripts/verify_rays.py "$rays"
```

[All 29 rays](results/netlib-rays-m1-pro.tsv) gave strict separation.
The checker hashes the input, uses HiGHS to parse it and computes
`min yᵀb − max (Aᵀy)ᵀx` as a rational number on the parsed binary
floating-point inputs. A positive margin proves separation. Six rays
needed one to three passes of independent, outward-rounded bound
propagation to obtain finite endpoints. Only display rounds the margin.

## Single-device CUDA quadratics and cones

```sh
mise exec -- cargo test --release --locked --features cuda --test conic -- --ignored --exact cuda_quadratics_and_mixed_cone_batches
```

[The release test](results/conic-h200.json) ran on one NVIDIA H200 with
`f32` and `f64` iterations. It checked a coupled quadratic of both objective
senses and 137 affine cones interleaved with scalar bounds, with and without
quadratic curvature. The session changes costs four times. At the tight
tolerance, `f32` cone solves may finish on the CPU in `f64`. This is a
correctness check. It gives no kernel speedup estimate. A debug build
on H100 aborted in `buildid` 1.1.0 while CubeCL initialized the device
on Linux. The release test used the same sources.

## One versus two CUDA devices

The [Mittelmann LP collection](https://plato.asu.edu/ftp/lpfeas.html) includes
`a2864`, with 22,117 rows, 200,787 columns and 20,078,717 nonzeros. Download
the compressed file and verify it before expanding it.

```sh
mkdir -p .cache/benchmarks
curl -fsSL https://plato.asu.edu/ftp/lptestset/a2864.mps.bz2 -o .cache/benchmarks/a2864.mps.bz2
echo 'f97c2bbf584347f14a4ac6986c88475ea664fbd077aee99a5be9c35f21fad41a  .cache/benchmarks/a2864.mps.bz2' | shasum -a 256 -c - && bzcat .cache/benchmarks/a2864.mps.bz2 > .cache/benchmarks/a2864.mps
mise exec -- cargo test --locked --release --features cuda --test partition -- --include-ignored
mise exec -- cargo bench --locked --features cuda --bench cuda_grid -- .cache/benchmarks/a2864.mps
```

On one host with two NVIDIA H100 80 GB GPUs and NCCL, the harness compared
one GPU with a 1×2 column partition. It used `f64`, tolerance `1e-4` and
`check_every = 512`. Each trial built a fresh session. After a warmup pair,
five pairs alternated run order. All solves reached `Optimal` after 8,117
iterations with objective −282.96047792.

| GPUs | Median setup | Median solve | Solve range | Median setup + solve |
| --- | --- | --- | --- | --- |
| 1 | 5.731 s | 11.379 s | 11.367–11.418 s | 17.128 s |
| 2 | 5.869 s | 6.567 s | 6.534–6.642 s | 12.436 s |

The median solve speedup was 1.73×. Including session setup gave 1.38×.
Both measurements exclude file parsing. The last column takes the median
of each trial's total time.

## Assignment

[`harnesses/assignment.rs`](harnesses/assignment.rs) builds a dense assignment
problem of `n` workers and jobs with seeded costs: `n²` variables, `2n` rows
and `2n²` nonzeros. It is the benchmark that is large enough to compare
devices. They take turns on the same problem, so drift in machine load hits
them alike.

```sh
mise exec -- cargo bench --bench assignment --features wgpu,threads -- --size 708 --pairs 3 --devices cpu,cpu:8,wgpu
```

### Recorded results

Same machine, `n = 708` (501 thousand variables, 1.0 million nonzeros), `f32`,
tolerance `1e-4`, three rounds, commit `57c6c75`. Every run took 4734
iterations and reached the same objective.

| Device | Median solve time | Per iteration | Against one thread |
| --- | --- | --- | --- |
| CPU, one thread | 13.69 s | 2.89 ms | 1.0 |
| CPU, eight threads | 3.76 s | 0.79 ms | 3.6 times faster |
| GPU, wgpu on Metal | 3.54 s | 0.75 ms | 3.9 times faster |

The GPU beats one thread clearly and eight threads barely. On this machine the
GPU and the CPU share one memory system, and the dual pass, a million gathers
from a 2 MB vector, takes most of the GPU step.

## Browser

[`examples/web.rs`](../examples/web.rs) exports `solve` and a persistent
`prepare` session for MPS or QPS files. The default model is a two-variable
allocation problem.

```sh
scripts/build_web.sh
cp .cache/benchmarks/netlib/afiro.mps examples/web/
python3 -m http.server --directory examples/web
```

Then open `http://localhost:8000/?model=afiro.mps&device=wgpu` or select `device=cpu`.

Recorded in headless Chrome 158 on the same machine, commit `57c6c75`:
`afiro` solves on WebGPU in 175 iterations, the same count as natively, with
the same objective. The first solve takes 2.4 to 3.5 s, mostly shader
compilation. Repeated solves take 1.0 s, about 50 ms per readback. The same
page solves it on the CPU in under a millisecond.

## Repeated solves

Run the native example on the same input as [the browser
page](../examples/web/bench.html). Each session solves once, then updates
linear costs six times with `c[j] * (1 + 0.01 sin(i (j+1)))` for `i = 1…6`.
The examples use `f32` at tolerance `1e-4`. Timers include setting costs and
returning results. Preparation includes parsing. Browser initialization
measures WASM loading and instantiation after the input download. The first
solve includes any deferred kernel compilation. Timings do not isolate
the cost of shader compilation.

```sh
mise exec -- cargo run --locked --release --features wgpu --example updates -- cpu .cache/benchmarks/maros/aug2d.qps
/usr/bin/time -l target/release/examples/updates wgpu .cache/benchmarks/maros/aug2d.qps
scripts/build_web.sh
# Alternative WASM build with SIMD
CARGO_TARGET_WASM32_UNKNOWN_UNKNOWN_RUSTFLAGS='-C target-feature=+simd128' scripts/build_web.sh
```

Serve the model next to `bench.html` and open
`/bench.html?model=aug2d.qps&device=cpu&device=wgpu`. Run each build
before replacing the generated package. For the measurements below each
device had its own page. Each native process handled one model and device.

Apple M1 Pro, headless Chromium 159. The entries are milliseconds for
the first solve and the median of the next six. The WebGPU adapter
reported vendor `google`. Treat that column as a browser compatibility
measurement. Native wgpu used Metal. [All 105 results](results/updates-m1-pro.tsv)
passed the residual threshold and matched iteration counts across devices
for each update. The objectives matched within `1e-6` relative to the
native CPU value.

| Model | Variables | Native CPU | Metal | WASM | WASM SIMD | WebGPU |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| afiro | 32 | 0.13 / 0.04 | 196 / 7.94 | 5.6 / 2.60 | 5.5 / 2.50 | 3340 / 402 |
| aug3d | 3,873 | 14.7 / 3.50 | 200 / 14.0 | 24.5 / 7.15 | 24.0 / 6.70 | 2886 / 631 |
| aug2d | 20,200 | 1210 / 18.8 | 659 / 16.6 | 1531 / 25.3 | 1464 / 25.2 | 32129 / 652 |

For `aug2d`, native peak RSS was 23.5 MiB on CPU and 56.2 MiB on Metal.
The final WASM linear memory sizes were 15.25 MiB on CPU and 16.13 MiB
with WebGPU. Browser and driver allocations are outside this measurement.
The native executable was 45,055,792 bytes. The WASM files were 29,809,762
bytes and 29,446,543 bytes with SIMD. Browser initialization took 35–58 ms
in this sequence and may reflect caching. The small SIMD deltas do not
establish a general speedup.

## When the GPU wins

Taken from the results above, all on one M1 Pro in `f32` at `1e-4`:

- **Under about 30 thousand nonzeros** one CPU thread wins every Netlib
  instance. A GPU step has a floor of about 45 µs; one thread needs about 3 ns
  per nonzero, so the step costs meet near 15 thousand nonzeros, and the
  1.5 ms readback per check pushes the crossover higher.
- **From about 30 thousand nonzeros** the GPU beats one thread: `dfl001`
  (36 thousand) 2.1 times, `pilot87` (73 thousand) 1.2 times, `maros-r7`
  (145 thousand) 1.5 times.
- **At 1 million nonzeros** the GPU is 3.9 times faster than one thread and
  6 percent faster than eight threads. Below that, eight threads match or
  beat it.

Larger problems and discrete GPUs were not measured.

## Receding-horizon control

[`harnesses/mpc.rs`](harnesses/mpc.rs) controls a 3D double integrator with an
ℓ1 tracking objective. Each closed-loop step solves a linear program over a
horizon of `N` stages, applies the first input with a small seeded
disturbance, and moves on. Only the initial-state bounds change between steps.

```sh
mise exec -- cargo bench --bench mpc -- --horizons 10,20,50 --steps 40
```

Three modes are compared:

- `cold` builds a new solver at every step.
- `warm` keeps one session and continues from the previous solution.
- `shifted` also advances the previous solution by one stage first.

### Recorded results

Same machine, `f64`, tolerance `1e-4`, 40 steps, one run, commit `353a1d7`.

| Horizon | Variables | Mode | Iterations p50 | Solve p50 | Solve p95 |
| --- | --- | --- | --- | --- | --- |
| 10 | 186 | cold | 2334 | 4.2 ms | 7.7 ms |
| 10 | 186 | warm | 2060 | 3.7 ms | 7.8 ms |
| 10 | 186 | shifted | 1747 | 3.1 ms | 6.5 ms |
| 20 | 366 | cold | 1733 | 6.2 ms | 18.6 ms |
| 20 | 366 | warm | 1392 | 5.1 ms | 14.2 ms |
| 20 | 366 | shifted | 1043 | 3.8 ms | 10.0 ms |
| 50 | 906 | cold | 1694 | 15.3 ms | 40.4 ms |
| 50 | 906 | warm | 1363 | 12.4 ms | 32.4 ms |
| 50 | 906 | shifted | 1057 | 9.6 ms | 17.4 ms |

In `f32` the median iteration counts are within 15 percent of these.

Two things to read from this table. A shifted warm start cuts the median
iteration count by 25 to 40 percent, and a plain warm start by 12 to 20
percent. And each solve still takes one to two thousand iterations. On this
machine the median stays under 10 ms at all three horizons, but the 95th
percentile does not beyond the shortest one, and a small ARM core is several
times slower. A direct method remains the likely engine for this tier.

## Maros–Mészáros quadratic programs

The [manifest](maros.tsv) pins the 138 QPS files from the
[original distribution](https://www.doc.ic.ac.uk/~im/#DATA) and records the
reference objectives. The default solve sweep uses the 116 problems with
fewer than 50,000 nonzeros in the constraint matrix and full Hessian combined.
It allows 10 seconds per solve at `1e-4` and reports setup time, solve time,
original-unit residuals, and relative objective error separately.

```sh
python3 -I scripts/fetch_benchmarks.py --suite maros
mise exec -- cargo bench --locked --bench maros -- --parse-only
mise exec -- cargo bench --locked --bench maros --features direct -- --method direct
mise exec -- cargo bench --locked --bench maros --features direct -- --method hybrid
```

The hybrid run gives direct ADMM one tenth of the solve budget and starts
PDHG on any miss with the remaining budget. Both attempts count toward the
reported time. Both use the same `f64` optimality checks, with the quadratic
dual residual normalized by the largest stationarity term. Objective errors
use the original published BPMPD values. [High-precision follow-up work](https://arxiv.org/html/1803.07178)
documents discrepancies in some of those reference objectives.

On the M1 Pro, the earlier `f64` hybrid sweep solved **96 of 116 (82.8%)** to `1e-4`.
The direct attempt solved 75 and the PDHG fallback solved 21. Twenty reached
the 10 s limit. The shifted geometric mean solve time was 1.78 s. Of the
96 residual passes, 91 were within 1% of the published objective. The other
five were `liswet7`, `liswet8`, `liswet10`, `liswet11`, and `primalc5`.
The parse-only sweep verified the dimensions and nonzero counts of all 138
instances.

### Full automatic QP sweep

On the M1 Pro, `--method auto` solved **138/138** in one single-threaded
`f64` sweep with the same `1e-4` residual tolerance and 10 s per solve.
[Solver results](results/maros-auto-m1-pro.tsv) include separate setup
times. The shifted geometric mean solve time was 0.207 s overall and
0.0415 s for the original 116 cases. The slowest case, `cont-300`,
took 7.02 s after 0.55 s of setup. This extends the earlier sweep to
the whole archive. The two runs used different methods.

The [independent verifier](../scripts/verify_maros.py) hashes each QPS
file, reads it with HiGHS, aligns rows and columns by name and reconstructs
the symmetric Hessian product. It renames numeric RHS vector names to avoid
a parser ambiguity. [All 138 exported points](results/maros-kkt-m1-pro.tsv)
passed. The maxima of the normalized primal residual, dual residual and
relative gap were `9.14e-5`, `6.48e-5` and `6.60e-5`, respectively, rounded
up. These are tolerance checks on numerical solutions.

Of the 138 objectives, 137 were within 1% of the archived value. The
exception, `liswet8`, has published objective `7144.7006`. The [rational
checker](../scripts/bound_liswet.py) validates the identity Hessian and
second differences, constructs a feasible convex sequence and evaluates a
dual lower bound. It gives **714.470059 ≤ optimum ≤ 714.470060** for the
pinned file. The manifest preserves the original published value.

```sh
points=$(mktemp -d)
mise exec -- cargo bench --locked --bench maros --features direct -- --method auto --max-nnz 2300000 --time-limit 10 --points "$points"
uv run --python 3.15 scripts/verify_maros.py "$points" --max-nnz 2300000
python3 scripts/bound_liswet.py .cache/benchmarks/maros/liswet8.qps "$points/liswet8.tsv"
```

The [earlier ten-second comparisons](maros-comparison.md) at `1e-6`
and `1e-8` used a signed gap. The [solver review](solver-review.md)
explains the subsequent change to absolute price terms.
The [half-second comparison](pareto.md#sparse-constraint-setup-and-centering)
covers 138 models at `1e-6`, including independent checks, heap traces
and separate retests after changes to the Newton solver.

## Control QP and clearance SOCP

The [conic harness](harnesses/conic.rs) replays a fixed 200-variable hover
tracking QP across 1,000 state updates. It times the bounds update and solve
together, excluding initial setup. The clearance SOCP checks the solver's
residuals and the objective against an analytic optimum with 5,000 variables.

```sh
mise exec -- cargo bench --locked --bench conic --features direct -- mpc --gate-ms 2
mise exec -- cargo bench --locked --bench conic -- keep-out
```

Recorded on the M1 Pro with `f64` and a `1e-4` tolerance. The ARM64 container
ran natively on the same host with two CPUs and 2 GiB of memory.

| Workload | Samples | Result |
| --- | --- | --- |
| Hover QP, macOS | 5 rounds of 200 warm solves | 1,000 / 1,000 optimal, 0.45 ms p99 |
| Hover QP, Linux ARM64 | 5 rounds of 200 warm solves | 1,000 / 1,000 optimal, 0.51 ms p99 |
| Clearance SOCP, macOS | 1 solve | Optimal in 68 steps, `6.74e-5` relative objective error, zero measured clearance violation |

[CBLIB second-order cone programs](conic.md) compares jkopt with Clarabel, SCS and
ECOS on 41 public instances under one independent check.

The direct engine uses cached sparse LDLᵀ with ADMM. On the same exported
control trace, tuned OSQP and Clarabel's interior-point method both solved
all 800 holdout updates. Their median per-round p99 times were 0.91 ms and
1.95 ms, respectively. The comparison alternates the solvers within each
round and verifies all returned solutions at a shared tolerance. Host load
varied and the per-round ranges overlapped.

```sh
mise exec -- cargo bench --locked --bench conic -- export-mpc > .cache/mpc.tsv
OPENBLAS_NUM_THREADS=1 uv run --python 3.12 --script scripts/compare_mpc.py .cache/mpc.tsv --skip 40
```

To repeat the Linux run from macOS, build the `conic` benchmark with
`--no-run --target aarch64-unknown-linux-musl --message-format=json`. Select
the executable from the `conic` compiler artifact. On macOS set
`CARGO_TARGET_AARCH64_UNKNOWN_LINUX_MUSL_RUSTFLAGS` to
`-C linker=rust-lld -C linker-flavor=ld.lld`. Mount the resulting binary in
a Linux ARM64 container with `--cpus=2 --memory=2g --memory-swap=2g` and run
`conic mpc --gate-ms 10`.

## Conventions

- Compare solved counts and iteration counts before timing anything. They do
  not depend on machine load.
- Record the commit, the machine, the limit, and the number of runs next to
  every number.
- Work in `.cache/runs/`, then commit every raw output a recorded number
  cites under `benchmarks/results/`.
