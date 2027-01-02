# jkopt

[![CI](https://github.com/jkomyno/jkopt/actions/workflows/ci.yml/badge.svg?branch=main)](https://github.com/jkomyno/jkopt/actions/workflows/ci.yml)
[![crates.io](https://img.shields.io/crates/v/jkopt.svg)](https://crates.io/crates/jkopt)
[![docs.rs](https://docs.rs/jkopt/badge.svg)](https://docs.rs/jkopt)
[![PyPI](https://img.shields.io/pypi/v/jkopt.svg)](https://pypi.org/project/jkopt/)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue.svg)](LICENSE)

Solve linear, mixed-integer linear, convex quadratic, and second-order cone
programs in Python, Rust, C, or a browser. Safe Rust core, MIT license, no
license server.

[Python API](docs/python.md) · [Teaching & Notebooks](docs/teaching.md) · [PyTorch Layers](docs/research.md) · [C/C++](capi/README.md) · [Benchmarks](#solver-benchmarks) · [Embedded MPC](embedded/README.md) · [Lean Proofs](verification/README.md) · [Architecture](docs/architecture.md)

## Why jkopt?

- **Bounded-form models.** Solve LPs, MILPs with indicators, convex QPs and SOCPs. The Rust API also supports [mixed-integer SOCPs](benchmarks/misocp.md).
- **Runs where you work.** Default Python wheels ship with sparse direct factorization (`direct`) and GPU support for Apple Silicon (Metal), Vulkan, and DirectX 12 (`wgpu`). Install `jkopt-cuda` for NVIDIA GPUs, or compile to WebGPU (`wasm32`) for the browser.
- **Differentiable out of the box.** Compute exact LP and QP implicit derivatives (`solve_and_derivative` JVP/VJP), embed arbitrary sparse LP/QP layers (`QpLayer`), or run batched GPU quadratic projections (`QuadraticLayer`) in PyTorch.
- **Independently verifiable.** Every reported residual is measured in `f64` on the original problem. Rust checks LP certificates and [SOCP objective bounds and infeasibility rays](benchmarks/socp-certificates.md). [`verification/`](verification/README.md) replays LP, QP, SOCP, and MILP proofs in Lean 4.
- **Safe Rust core, zero-copy Python outputs.** The solver crate sets `#![forbid(unsafe_code)]` (`capi/` isolates C FFI). Python solution arrays are read-only NumPy views over the Rust allocation.

## Problem formulation

jkopt uses the bounded form below. With a linear objective, Rust callers can specify integer columns for MILPs and MISOCPs. Indicator rows are available for MILPs.

$$
\begin{aligned}
\text{minimize} \quad & \tfrac{1}{2} x^\top Q x + c^\top x + c_0 \\
\text{subject to} \quad & l_r \le A x \le u_r, \quad l_x \le x \le u_x \\
& A_k x + d_k \in \mathcal{Q}_{m_k} \quad \forall k
\end{aligned}
$$

## Install and quick start

### Python

Core `jkopt` depends only on NumPy.

```sh
pip install jkopt              # CPU + direct + Metal/Vulkan/DX12 (wgpu)
pip install "jkopt[cvxpy]"     # CVXPY conic/QP solver backend (JKOPT)
pip install "jkopt[torch]"     # PyTorch QuadraticLayer and QpLayer
pip install jkopt-cuda         # NVIDIA CUDA wheel (replaces jkopt)
```

```python
import jkopt

m = jkopt.Model("small_lp")
x = m.add_var(lb=0.0, ub=4.0, name="x")
y = m.add_var(lb=1.0, ub=7.0, name="y")
m.add_range(5.0, x + 2 * y, 15.0)
m.add_constr(3 * x + 2 * y >= 6.0)

sol = m.minimize(x + y, method="simplex")
print(sol.status, sol.objective, m.vals([x, y]))
```

Or use `jkopt` inside CVXPY (`prob.solve(solver=JKOPT())`), through the matrix session API (`jkopt.Problem` + `jkopt.Solver`), or with implicit derivatives (`jkopt.solve_and_derivative`). See [docs/python.md](docs/python.md).

### Rust

```sh
cargo add jkopt
```

```rust
use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status};

// minimize -x - 2y  subject to  x + y <= 4,  x + 3y <= 6,  x, y >= 0
let a = Csr::from_triplets(2, 2, [(0, 0, 1.0), (0, 1, 1.0), (1, 0, 1.0), (1, 1, 3.0)])?;
let problem = Problem::minimize(
    vec![-1.0, -2.0],
    a,
    Bounds::new(vec![f64::NEG_INFINITY; 2], vec![4.0, 6.0])?,
    Bounds::new(vec![0.0; 2], vec![f64::INFINITY; 2])?,
)?;

let mut solver = Solver::new_auto(&problem, Settings::default())?;
let solution = solver.solve();
assert_eq!(solution.status, Status::Optimal);
assert!((solution.objective + 5.0).abs() < 1e-3);
```

### CLI

Install the binary with `mise use -g github:jkomyno/jkopt@latest`, or run from source:

```sh
jkopt solve examples/demo.mps --relax --method simplex
jkopt solve examples/demo.mps --method milp
jkopt solve model.qps --method direct
```

![CLI demo: inspecting examples/demo.mps, solving its LP relaxation with simplex (-14.8), and solving the MILP (-14.0)](docs/media/cli-demo.svg)

Exit status is `0` for optimal, `1` for any other stop reason, and `2` for invalid input. Regenerate the SVG with `vhs docs/media/cli-demo.tape`.

## Choose your interface

| Goal | Start with | Guide |
| --- | --- | --- |
| Solve an MISOCP in Rust | `solve_misocp` and `MisocpMethod::Auto` | [Example and limits](benchmarks/misocp.md#rust-solver) |
| Solve LP, MILP, QP, or SOCP in Python | `jkopt.Model` or `jkopt.Problem` + `jkopt.Solver` | [docs/python.md](docs/python.md) |
| Optimize joint trajectories with SQP or sequential convex programming | `trajectory::Model` or [`jkopt.trajectory.Model`](docs/python.md#define-a-trajectory-model) | [Shooting methods and double integrators](docs/trajectory.md) |
| Solve one-vs-many and team escape games | `game::Game`, `jkopt.game.Game` or [C](capi/README.md#team-games) | [Mixed strategies and safe areas](docs/games.md) |
| Plan coordinated planar flight under uncertain motion | `flight::Controller::step` or [`jkopt.flight.Controller`](docs/python.md#plan-coordinated-flight) | [Simulation and Lean proofs](docs/flight.md) |
| Minimize a smooth nonlinear function in Rust | Implement `Nlp` and call `solve_nlp` | [Nonlinear examples and limits](benchmarks/nlp.md) |
| Plug into existing CVXPY models | `prob.solve(solver=JKOPT())` | [docs/python.md](docs/python.md) |
| Differentiate LP/QP solutions (JVP/VJP) | `jkopt.solve_and_derivative` / `QpLayer` | [docs/python.md](docs/python.md) |
| Batched GPU quadratic projections in PyTorch | `jkopt.QuadraticLayer` | [docs/research.md](docs/research.md) |
| Course assignments and runnable notebooks | [Five interactive notebooks](#interactive-notebooks) | [Teaching guide](docs/teaching.md) |
| Embed from C or C++ | `jkopt.h` (`libjkopt_c`) | [capi/README.md](capi/README.md) |
| Replay proofs independently in Lean 4 | `mise run check-lean` | [verification/README.md](verification/README.md) |

### Interactive notebooks

Run the cells, then press **Play** or drag the slider to inspect a particular solution.

| Notebook | Explore | Google Colab |
| --- | --- | --- |
| [LP and certificates](examples/notebooks/01_lp_certificates.ipynb) | Move a capacity limit and follow the optimum. | [![Open LP in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/01_lp_certificates.ipynb) |
| [CVXPY and sensitivity](examples/notebooks/02_cvxpy_and_sensitivity.ipynb) | Compare a derivative with repeated QP solves. | [![Open sensitivity in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/02_cvxpy_and_sensitivity.ipynb) |
| [MILP production planning](examples/notebooks/03_milp_scheduling.ipynb) | Find the fee where expansion stops paying off. | [![Open MILP in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/03_milp_scheduling.ipynb) |
| [Multi-agent flight](examples/notebooks/04_multi_agent_flight.ipynb) | Solve a minimax game and animate five feedback updates. | [![Open flight in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/04_multi_agent_flight.ipynb) |
| [Team escape games](examples/notebooks/05_escape_games.ipynb) | Compare joint strategies for one-vs-many and team tag games. Animate a run to safety. | [![Open escape games in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/05_escape_games.ipynb) |

## Devices and precision

| Device | Cargo feature | Notes |
| --- | --- | --- |
| `cpu` | none (default) | Single-threaded `f64` or `f32`; simplex, `direct`, MILP, and PDHG. |
| `cpu` with `threads > 1` | `threads` | Thread-pool PDHG and parallel MILP strong-branching probes. |
| `wgpu` | `wgpu` | Apple Silicon (Metal), Vulkan, DirectX 12, and browser WebGPU (`f32`). |
| `cuda` / `cuda:RxC` | `cuda` | Single or multi-GPU NVIDIA CUDA (`f32` and `f64`). |

Iterative solves run in `f32` or `f64`, keep the iterate in `f64`, and always check residuals in `f64` on the original problem. Asking for an unavailable device returns an error instead of falling back silently. See [docs/architecture.md](docs/architecture.md) for device crossover guidance and browser WebGPU builds.

The two Swift files run standalone Metal benchmarks for
[assignment auctions](benchmarks/speed.md#gpu-assignment) and
[sparse feasibility checks](benchmarks/repair-locality.md#metal-screening-experiment).
You can build and run jkopt, including its `wgpu` backend, without Swift.

## Solver benchmarks

On December 30, jkopt passed **103 of 108** models in the
[one-thread sample](benchmarks/sampling.md#december-30-sample), up from 90.

Across [471 trials per model](benchmarks/milp-origins.md#results-on-public-models),
the 24 sample MILPs finished within one second each on a single
CPU thread. Every run passed **24/24 audited checks** and
**23/24 supplied checks**. An
[independent integer proof](benchmarks/milp-sample.md#why-the-scores-differ)
puts the optimum of `ic97_potential` at 3,942. The supplied reference
differs by more than the scoring tolerance.

With 466 distinct combinations of formulation and order, audited
passes rose from 10,236 to 11,304. LP solves fell 76.77%, pivots
fell 55.13% and total solve time fell 64.19%. In 6,032 pairs
the new solve took longer. On 1,671 separate [allocation checks](benchmarks/milp-origins.md#allocation-counts)
the solver requested 71.05% fewer bytes. Its maximum peak stayed
at 18,014,136 bytes.

| MILP panel | Supplied checks | Audited checks |
| --- | ---: | ---: |
| 24 models, [471 trials each](benchmarks/milp-origins.md#results-on-public-models) | 10,833/11,304 | 11,304/11,304 |
| 24 models, [90 more passes](benchmarks/milp-production.md#grouping-sparse-prices) | 2,070/2,160 | 2,160/2,160 |
| 24 models, [113 passes across 106 layouts](benchmarks/milp-price-shifts.md#sample) | 2,599/2,712 | 2,712/2,712 |
| 24 models, [140 passes across 133 layouts](benchmarks/milp-decimal-balances.md#sample) | 3,220/3,360 | 3,360/3,360 |
| 72 models, [three original rounds](benchmarks/milp-price-shifts.md#compact-panel) | 61/72 | 65/72 |
| 72 with [three combined rewrites](benchmarks/milp-price-shifts.md#compact-panel) | 181/216 | 193/216 |
| 72 models, [six earlier rounds](benchmarks/milp-conversions.md#paired-checks-on-the-full-panels) | 61/72 | 65/72 |
| 72 with [different units](benchmarks/milp-conversions.md#paired-checks-on-the-full-panels) | 61/72 | 65/72 |
| 72 with different units and other changes | 61/72 | 65/72 |
| 72 models, [nine earlier rounds](benchmarks/milp-production.md#public-models) | 61/72 | 65/72 |
| 72 models, [11 earlier rounds](benchmarks/milp-penalties.md#public-controls) | 59/72 | 63/72 |
| 72 with shifts and other changes | 58/72 | 62/72 |
| 72 with signed copies and other changes | 57/72 | 61/72 |
| 72 with [transferred costs](benchmarks/milp-shipments.md#wider-controls) | 53/72 | 56/72 |
| 72 with transfers and other changes | 50/72 | 53/72 |

On [1,603 trials with separate inventories](benchmarks/milp-fleet-pools.md),
jkopt proved every optimum before the first LP, up from 331.
CPU instructions fell 59.01% and the solver requested 92.60% fewer
bytes. All [1,854 earlier delivery trials](benchmarks/milp-fleet-inventory.md)
also passed. On 19 layouts of a public case, keeping the winning
loads cut the proof from 43 LPs to 41 and from 9,036 iterations to
9,000. The 24-model sample held 24/24 audited and 23/24 supplied
across 90 passes, with identical LP and iteration counts.

Tightening integer bounds before the first LP raised accepted results
from 12 to 700 on [700 production trials](benchmarks/milp-lot-network.md)
at a one-LP limit. It removed all 16,486 pivots on 63 rewrites of
`dell`. None of the 1,607 paired probes used more heap memory.
On 62 sample passes that change held 1,487/1,488 audited. Both builds
timed out on one new layout of `neos-3627168-kasai`. A follow-up
[change to balance scaling](benchmarks/milp-decimal-balances.md)
solved it in 4.57 ms before the first LP. The other 3,359 sample
pairs matched on status, value, bound, residual and iterations.

On [63 combined rewrites](benchmarks/milp-price-shifts.md) of the sample,
recovering exact prices closed the remaining timeout. CPU instructions
fell 4.03% and pivots 1.70%. One run used 13 extra pivots. In 528 probes
at 128 LPs, allocation requests fell 32.38% and bytes requested fell
20.02%. The maximum peak stayed at 18,285,912 bytes. On 12 rewrites
of the wider panel at 64 LPs, audited results rose from 617 to 702 of
864. The [earlier comparison](benchmarks/milp-combined.md) describes
how the runner changes costs, units and variable origins together.

Splitting a variable between [different units](benchmarks/milp-conversions.md)
can hide a balance or a price. Recovering exact ratios raised audited
passes from 58 to 480 in 480 trials on the sample. CPU instructions
fell 95.1%. Across 144 fixed-budget allocation trials on the same
two layouts, requested bytes fell 98.65%. The earlier 720 sample
trials kept the same answers, residuals, LPs and pivots. A follow-up
matched [1,568 independent purchase optima](benchmarks/milp-conversions.md#independent-models)
without solving an LP.

On the wider panel, combining unit changes with other rewrites
first cost two audited results. [Keeping independent limits and
recovering private slacks](benchmarks/milp-conversions.md#two-budgets-and-large-private-slacks)
recovered both. Across 256 rewrites of one budget model, LPs fell
from 28 to zero. A second model passed 510 of 512 conversions, up
from 67, at a cost of 6.97% more CPU instructions. Two numerical
errors remain.

On the [compact panel](benchmarks/milp-production.md#public-models),
two production models that had timed out now finish in one LP.
In three paired rounds total solve time fell 16.84% and instructions
fell 19.19%. Seven models still timed out each round. After a
[pivot repair](benchmarks/milp-production.md#a-rejected-pivot),
both production models also finished in one LP on all 520 trials
with changes to formulation or order. The solver matched independent
optima in [1,344 generated trials](benchmarks/milp-production.md#independent-production-problems)
without an LP. One earlier [penalty study](benchmarks/milp-penalties.md#public-controls)
closed `neos17` on all 84 rewrites.

On [3,000 new penalty models](benchmarks/milp-penalties.md#new-random-models)
in three orders, both builds matched HiGHS in all 9,000 trials.
The new solver finished 8,985 without an LP. Pivots fell from
369,699 to 1,803, instructions fell 14.98% and requested heap
bytes fell from 1.19 GB to 7.95 MB. The final public sample
comparison had unchanged pivot counts and 0.11% more instructions.

A [follow-up memory study](benchmarks/milp-buffers.md#allocation-measurements)
repeated 373 public solves at fixed LP limits. Allocation requests
fell 35.67% and requested bytes fell 16.60%. Both builds used 3,069,805
pivots and returned the same answers. At one second per solve, the
sample passed 1,440/1,440 audited and 1,380/1,440 supplied checks.
On 2,000 new penalty models in three orders, both builds matched all
6,000 HiGHS results. The new build used a single allocation in
5,991 trials.

Across [60 more sample passes](benchmarks/milp-cutoffs.md#public-milps),
the solver kept 24/24 audited and 23/24 supplied. In the last 720 pairs,
it saved 104,419 pivots and 3.44% of total solve time. Across
[1,656 schedules](benchmarks/milp-cutoffs.md#long-jobs-and-large-loads),
a wider range for exact substitution fixed one numerical failure and
eliminated all 57,943 pivots. At 64 LPs, allocation requests fell 47.50%.

On [2,064 shipment networks](benchmarks/milp-shipments.md#split-loads)
in four forms, 1,050 passes rose to 8,256 with a limit of 128 LPs
per solve. The new build used 910 LPs in total, down from 975,519.

On [5,120 networks with shared charges](benchmarks/milp-recourse.md#paired-results),
passes rose from 17,886 to 17,920 across multiple layouts. LP solves
fell from 80,414 to 4,526. The largest gains came on 800 fresh
inputs in two forms, where solve time fell from 26.84 to 1.03 seconds.
At one LP, 48 of 10,303 allocation trials still stopped early.

In a separate [timetable comparison](benchmarks/milp-dual-checks.md),
`timtab1` used 10.05% fewer LPs and 9.53% less solve time over
225 trials. All objectives, bounds and residuals matched.
A [follow-up on the same model](benchmarks/milp-durations.md)
cut CPU instructions by 1.93% across 246 trials with unchanged LP
and pivot counts. Peak live memory on the original input fell from
3.79 to 3.54 MB.
A [second row price](benchmarks/milp-durations.md#stronger-bounds-before-a-pivot)
tightened 251 of 252 unfinished bounds at fixed LP or pivot limits.
Both builds passed 860 of 1,140 generated trials. Aggregate solve
time rose 0.32% on those trials.

The generated trials below allow one LP per solve. Each study
compares its own pair of builds and repeats related models
under changes of formulation or order.

| Generated trials | Passes before → after | LPs after |
| --- | ---: | ---: |
| [Step and linear penalties](benchmarks/milp-penalties.md#one-lp-per-solve) | 342 → 12,480 | 0 |
| [Overlapping switch requirements](benchmarks/milp-memberships.md#paired-results) | 16,207 → 16,427 | 0 |
| [Rectangles with common cells](benchmarks/milp-schedules.md#paired-results) | 150 → 4,368 | 0 |
| [Split shipments](benchmarks/milp-shipments.md#one-lp-per-trial) | 0 → 2,352 | 0 |
| [Overlapping binary costs](benchmarks/milp-origins.md#eliminating-a-binary-choice) | 671 → 2,016 | 0 |
| [Optional reservations and inventory](benchmarks/milp-optional-paths.md) | 3,804 → 21,700 | 0 |
| [Shared switches](benchmarks/milp-branches.md) | 8,030 → 15,888 | 0 |
| [Large private slacks](benchmarks/milp-slacks.md) | 314 → 10,152 | 0 |
| [Shared production](benchmarks/milp-horizons.md#one-lp-per-solve) | 6,807 → 10,702 | 0 |
| [Purchased capacity](benchmarks/milp-purchases.md#generated-orders) | 4,177 → 19,344 | 0 |
| [Scheduling](benchmarks/milp-loads.md) | 2,448 → 3,808 | 1 |

On [256 fresh rectangle schedules](benchmarks/milp-schedules.md#reversing-individual-coordinates)
in four forms, the solver also passed all 1,024 checks at zero LPs
after a fix for reversed coordinates. Across 63 layouts of
`neos-4338804-snowy`, instructions fell 76.58% and solve time
fell from 11.97 to 3.66 seconds.

The optional reservation and inventory trials cover 1,568 models,
including 306 generated after the solver was frozen. Solve time
fell from 20.18 to 5.30 seconds. On 4,704 matched generated pairs,
[allocation requests](benchmarks/milp-optional-paths.md#allocation-counts)
fell 85.74% and requested bytes fell 86.65%. A separate study of
[`glass4` rewrites](benchmarks/milp-placements.md#rewriting-glass4)
still has 136 numerical failures in 645 trials.

Across [four rounds of 91 Netlib LPs](benchmarks/milp-throughput.md#continuous-results),
explicit simplex used 13.68% fewer instructions and 9.68% less total
time. All eight models above 100 ms improved. Median time rose
on 53 smaller cases. All 91 used fewer allocations and a lower peak of live allocations.

The [MILP studies](benchmarks/README.md#run-a-benchmark) cover price
changes, shifts in integer domains, scheduling, transport and
independent checks on generated models. On [42 new networks and
fare variations](benchmarks/milp-dual-checks.md#fresh-networks-and-fares),
one-second completions rose from 114 to 120 in 126 trials.

### December 28 regression comparison

In [five paired rounds on 160 models](benchmarks/regressions.md#results-after-the-repairs),
jkopt passed **465 of 800 trials**, up from 410. Every previous pass held.
The builds alternated on one Apple M5 Pro CPU thread. The counts
below held in each of the five rounds. They include timeouts and
rejected answers in the denominator.

| Family | Time limit | `1c9a633` | `4dc4c76` |
| --- | ---: | ---: | ---: |
| [Mixed integer](benchmarks/results/repair/mip-cumulative.tsv) | 1 s | 26/72 | 33/72 |
| [Continuous cones](benchmarks/results/repair/cone-final.tsv) | 0.5 s | 30/41 | 31/41 |
| [Mixed-integer cones](benchmarks/results/repair/misocp-final.tsv) | 1 s | 26/47 | 29/47 |

At [fixed node limits](benchmarks/results/repair/mip-nodes.tsv), 60
of 180 pairs improved the objective and 80 improved the bound and gap.
All other values tied. Median paired time fell 11.16% across all
36 models and 1.50% on the 33 with equal node counts.
At one second, [all 17 previously weaker medians improved](benchmarks/regressions.md#integer-costs-and-bounds-at-one-second).
The compact panel includes development cases. Individual timings
vary. At 950 nodes, `csched010` took 49% longer and improved its
cost from 491 to 436.

Of 45 mixed-integer cone gaps closed numerically per round, 16 costs
missed the published tolerance. Two power schedules reached the node limit.

In [separate LP and QP checks](benchmarks/regressions.md#linear-and-quadratic-controls),
both builds passed all 91 LPs and 138 QPs at 1e-8 in every round.
The QP check measures optimality residuals. Against the archived costs,
46 QPs differed by more than the reference tolerance on both builds.
Median paired times fell 5.58% for LPs and 3.79% for QPs.

In a [follow-up comparison](benchmarks/quadratic-setup.md#reusing-pdhg-buffers),
`4dc4c76` and `c52d0b3` matched on all 1,671,971 exported LP and QP
coordinates in automatic mode. With [explicit split PDHG](benchmarks/quadratic-setup.md#prices-at-a-limit),
checking earlier prices reduced the maximum residual at 24 of 192
matched iteration limits. The other 168 tied. Both builds passed the
same 340 of 415 timed trials.

### Earlier comparison with other solvers

The plots below show the [original 354-model study](benchmarks/sampling.md).
Each solver ran once per model on one M5 Pro CPU thread in binary64.
In that study, jkopt passed all 91 LPs, 138 convex QPs and 12 small
smooth NLPs, plus 30 of 41 SOCPs and 26 of 72 MILPs.

![Verified solve counts for jkopt and each competitor, with timing wins on shared successes and sampling error](benchmarks/results/sampling/results.png)

The separate Mittelmann benchmarks cover [large SOCPs](benchmarks/large-socp.md),
[47 mixed-integer cone models](benchmarks/misocp.md) and
[LP, MILP, QP and NLP selections](benchmarks/mittelmann.md).
The one-second runs use local hardware and stopping criteria.

### How many models passed by each deadline?

The curves keep timeouts and rejected answers in the denominator. Each
curve ends at the solver's time limit. The separate NLP checks used 2 s.

![Share of models passing within each time budget for jkopt and family-specific competitors](benchmarks/results/sampling/deadlines.png)

### Where was jkopt faster?

Each dot represents a model both solvers passed. Ratios above 1× favor
jkopt. The comparison with PIQP spans 121 QPs, while the MILP comparison
with HiGHS rests on just 13 shared successes.

![Per-model competitor time divided by jkopt time, with median ratios and shared pair counts](benchmarks/results/sampling/paired.png)

<details>
<summary>How sample size affects the estimated pass-rate difference</summary>

Across 5,000 simulated draws per size, we measured the larger error against
the two peers in each family. The dashed line marks the five-percentage-point
target used to choose the calibrated sample sizes for this panel.

![95th-percentile error in the estimated pass-rate difference as sample size increases for LP, QP, SOCP and MILP](benchmarks/results/sampling/sampling.png)

</details>

### Run benchmarks locally

After `mise trust` in a fresh clone, choose a profile.

```sh
mise run bench -- --quick --cpu           # Nine-model setup check
mise run bench -- --profile sample       # 108 models, all five families
mise run bench -- --profile calibrated   # 240 models, tighter pass-rate estimates
mise run bench -- --profile panel        # All 354 models and a fresh sampling check
mise run bench                           # Full native grid, several GB and hours to days
```

[Sample results and figures](benchmarks/report/README.md) · [Sampling error](benchmarks/sampling.md#what-the-sample-tells-us) · [Runner options](bench/README.md) · [All benchmark suites](benchmarks/README.md)

Repeat the same command to resume. Each run writes tables and measurements to
`benchmarks/runs/<run>/`. The three panel profiles run locally on CPU. The full
grid probes local GPUs. Paid remote runs require an explicit `--modal`.

## Citing

See [CITATION.cff](CITATION.cff) or use:

```bibtex
@software{jkopt,
  author  = {jkomyno},
  title   = {jkopt: Multi-backend linear, quadratic, conic, MILP, and differentiable optimization},
  url     = {https://github.com/jkomyno/jkopt},
  license = {MIT}
}
```

## Contributing and license

See [CONTRIBUTING.md](CONTRIBUTING.md) for prerequisites, `mise` tasks, fuzzing, release workflows, and coding agent setup.

Licensed under [MIT](LICENSE). Vendored skills retain their upstream license notices in [THIRD-PARTY-NOTICES.md](THIRD-PARTY-NOTICES.md).
