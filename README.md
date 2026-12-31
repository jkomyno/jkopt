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
All 24 MILPs finished within one second each. The supplied references
accepted **23/24**. An [independent integer proof](benchmarks/milp-sample.md#why-the-scores-differ)
confirms the disputed objective, giving **24/24** with audited references.

When the benchmark [split variables across columns](benchmarks/milp-copies.md),
jkopt recovered all 144 audited passes, up from 19. The supplied
references accepted 138. Across the 144 solves, time fell from 127.24
to 9.47 seconds. On [two wider routing problems](benchmarks/milp-routes.md),
passes rose from 110 to 196 of 196. All 196 finished before the first LP.

The [latest sample comparison](benchmarks/milp-orders.md#sample-and-wider-controls)
kept 1,176/1,176 audited and 1,127/1,176 supplied passes over 49 trials
per model. Every solve finished in under 490 ms.
On [seven wider models](benchmarks/milp-groups.md#public-models)
all 329 trials finished before the first LP. On [33 layouts of `aligninq`](benchmarks/milp-choices.md#public-models)
the solver closed every gap in under 601 ms. All 33 had previously
timed out.

On the wider panel, supplied passes rose from [33 to 51](benchmarks/milp-sample.md),
then [52](benchmarks/milp-fleet.md#public-controls),
[53](benchmarks/milp-transport.md) and [54 of 72](benchmarks/milp-choices.md#sample-and-wider-controls).
The [latest three rounds](benchmarks/milp-orders.md#sample-and-wider-controls)
each reached 55 supplied and 59 audited passes with 13 timeouts.
Combined rewrites reached 59 audited passes without copies and 58 with
copies.
At a 64-LP cap, [requested memory](benchmarks/milp-lines.md#allocation-counts)
fell from 519 to 480 MB and allocations from 499,541 to 420,985.
On six [equal-work controls](benchmarks/milp-coordinates.md#allocation-counts)
with identical pivot counts, Rust allocation requests fell 81.3%
and requested bytes fell 55.3%.

At the one-LP cap jkopt matched every independent reference in
[1,200 small delivery trials](benchmarks/milp-delivery.md),
[1,800 shared-vehicle trials](benchmarks/milp-fleet.md),
[784 longer or rescaled schedules](benchmarks/milp-calendars.md),
[1,504 trials including shifted integer domains](benchmarks/milp-coordinates.md),
[2,816 transport trials](benchmarks/milp-transport.md#generated-models),
[1,536 inventory trials](benchmarks/milp-inventory.md#generated-models),
[3,868 route and control trials](benchmarks/milp-routes.md#generated-models),
[2,808 scheduling trials](benchmarks/milp-shifts.md#generated-models),
[2,812 grouping, scheduling and binary choice trials](benchmarks/milp-groups.md#generated-models)
and [1,748 selection and production trials](benchmarks/milp-choices.md#generated-models).
Across [2,736 cover and tree trials](benchmarks/milp-frontiers.md#generated-models)
at caps of one or 64 LPs, passes rose from 2,069 to 2,736. The solver
skipped all 11,362 LPs and 470,772 pivots in the earlier run.
On [six public models](benchmarks/milp-restored.md#public-models), passes
rose from 96 to 396 of 396 at a one-LP cap. On [351 independently
checked inputs](benchmarks/milp-restored.md#generated-models) passes
rose from 1,063 to 3,678 of 3,678. All finished before the first LP.
On [shared production lines](benchmarks/milp-lines.md), `tr12-30`
reached 130,596 in 116/116 trials without an LP. At a limit of one LP,
passes on 5,772 generated inputs rose from 4,778 to 7,905 of 7,906.
The [next comparison](benchmarks/milp-orders.md#generated-models) closed
that gap and matched all 10,912 references on 8,246 inputs. Pivots
fell from 27,494 to 13,745. On the [generated allocation probes](benchmarks/milp-orders.md#allocation-counts)
requested bytes fell from 462.05 to 419.41 MB.
On a 300-period schedule in 13 formulations and three orders each,
passes rose from 12/39 to 39/39. [Peak live memory](benchmarks/milp-inventory.md#allocation-counts)
on the combined rewrite fell from 83.64 to 2.66 MB.
On `neos-4954672-berkel` it closed a 20.60% gap at 2,612,710.
Reusing resource prices then cut the median from 38.54 to 9.85 ms
and the relaxation count from 2,909 to 206.

On [60 periodic timetable trials](benchmarks/milp-windings.md),
CPU instructions fell from 581.31 to 563.88 billion at the same pivot count.
On `timtab1` the solver requested 8.12 MB in 117 allocations, down
from 11.47 MB in 266. At matched limits every unfinished schedule
in a separate 77-pair comparison gained a tighter lower bound.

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
