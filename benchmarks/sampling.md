# Sampling solver benchmarks

Use `sample` for a quick comparison after a change. Use `calibrated` to estimate
how often each solver passes on a fixed set of models. Use `panel` to measure
the entire set and check both sample sizes again. The [full grid](../bench/README.md#categories)
adds other suites, budgets, tolerances and repeated trials.

| CPU profile | LP | Convex QP | SOCP | MILP | Small NLP | Total models |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| `sample` | 24 | 24 | 24 | 24 | 12 | 108 |
| `calibrated` | 32 | 104 | 36 | 56 | 12 | 240 |
| `panel` | 91 | 138 | 41 | 72 | 12 | 354 |

Run these from the repository root with mise. The first run may fetch data
and build the solver. Use the same seed when comparing two revisions.

```sh
mise run bench -- --profile sample --dry-run
mise run bench -- --profile sample --expand   # Also run calibrated if a comparison is close
mise run bench -- --profile calibrated
mise run bench -- --profile panel
```

[Latest sample report](report/README.md) · [Runner and resume options](../bench/README.md) · [Panel members](panel.tsv)

## December 30 sample

On one Apple M5 Pro CPU thread, `a75faf14` passed **103 of 108**
models under the original checks, up from 90. The [December 30
run](results/sampling/run/) kept every earlier pass. The two runs
used the same inputs, solver order, budgets and competitor versions.
The working tree also had edits to `PROBLEMS.md` and `uv.lock`.
The benchmark adapter used its pinned dependencies.

| Family | [December 28](results/sampling/2026-12-28/) | [December 30](results/sampling/run/) | Limit per model |
| --- | ---: | ---: | ---: |
| LP | 24/24 | 24/24 | 3 s |
| QP | 24/24 | 24/24 | 1.8 s |
| SOCP | 20/24 | 20/24 | 1 s |
| MILP | 10/24 | 23/24 | 1 s |
| Small NLP | 12/12 | 12/12 | 2 s |

These are unweighted counts from one trial per solver and model.
The [weighted report](report/README.md) estimates panel coverage.
The same four SOCPs timed out. Total MILP solve time fell from
14.04 to 1.51 seconds, with no remaining MILP timeouts. The sole
rejection was `ic97_potential`. The point passed, but its bound of
3,942 excludes the supplied reference at `1e-8`. A separate
[integer proof](results/milp/periods/proof.tsv) confirms 3,942.
The sample runner retains the supplied value.

## December 28 sample

The [December 28 run](results/sampling/2026-12-28/) used the same 108 inputs,
solver order, deadlines and competitor versions as the
[December 25 run](results/sampling/2026-12-25/). On one M5 Pro
CPU thread, `a03515f` passed 90 of 108 cases, up from 88. Every
earlier pass held. The only local edits at measurement time were
in `PROBLEMS.md` and `uv.lock`. The adapter used its pinned dependencies.

| Family | Previous passes | New passes | Limit per model |
| --- | ---: | ---: | ---: |
| LP | 24/24 | 24/24 | 3 s |
| QP | 24/24 | 24/24 | 1.8 s |
| SOCP | 19/24 | 20/24 | 1 s |
| MILP | 9/24 | 10/24 | 1 s |
| Small NLP | 12/12 | 12/12 | 2 s |

These are unweighted counts from one trial per solver and input.
The new passes were `db-shear-wall` and `neos-3627168-kasai`.
All 18 misses were timeouts. The following full-panel results and
sampling calibration still describe the earlier build.

## Results across the panel

On 25 December 2026, we measured one trial per eligible solver on an Apple
M5 Pro with one CPU thread and binary64. The release build used `direct` at
`ece0fa2` plus local PDHG and MILP changes. The [binary fingerprints](results/sampling/binaries.sha256)
identify the original executables. These figures describe that run. The
native runner uses its own trace adapter, so its timings can differ.

![Counts of accepted answers and paired speed wins by family](results/sampling/results.png)

| Models and raw measurements | Competitors | Limit | Acceptance |
| --- | --- | ---: | --- |
| [Feasible Netlib LP](results/sampling/all-LP.tsv) | HiGHS 1.16.1 in IPM and simplex modes | 3 s | 1e-8 |
| [Maros–Mészáros QP](results/sampling/all-QP.tsv) | PIQP 0.8.2, OSQP 1.1.3 | 1.8 s | 1e-6 |
| [CBLIB SOCP](results/sampling/all-SOCP.tsv) | Clarabel 0.11.1, SCS 3.3.2 | 1 s | 1e-6 |
| [Compact MILP](results/sampling/all-MILP.tsv) | HiGHS 1.16.1, SCIP 10 via PySCIPOpt 6.3 | 1 s | 1e-8 |
| [Small smooth NLP](results/sampling/nlp.tsv) | SciPy 1.18.1 L-BFGS-B on free or box models, SLSQP on constrained models | 2 s | Known solution checks below |

Continuous results require solver success and independently checked primal,
dual and gap residuals in original units. The cone checker also tests cone
feasibility and objective bounds where available. MILP checks points,
reported bounds, gap closure and agreement with the reference, including
known infeasibility. No general branch-and-bound proof replay is implied.

The [NLP comparison](../bench/nonlinear.py) uses the [Rust harness](harnesses/nlp.rs)
and matching analytical gradients, starts and bounds. Require native success
within 100 iterations and two seconds, violation at most 1e-8, maximum
coordinate error at most 1e-5 and absolute objective error at most 1e-6.
SciPy time is checked upon return. L-BFGS-B met the numerical checks on
`varied-16` but reached its iteration limit. SLSQP missed the checks on
`curved-2`. Python callbacks make a timing comparison on these small
problems unreliable.

## What the sample tells us

![Error in the difference between jkopt and each peer as sample size increases](results/sampling/sampling.png)

In the [original measurements](results/sampling/elapsed.tsv), collecting 24
models per native family took 154 seconds. Measuring all 342 took 460
seconds including that first draw. Both figures exclude build time and NLP.
The pilot preserved the direction of all eight comparisons but understated
the lead over HiGHS on MILP by 10.4 percentage points. The longer native
grid uses different inputs and time limits. It needs separate calibration.

The [pinned population](panel.tsv) groups LP and QP into six equal-count
bins by nonzeros, combining A and Q for QP. SOCP uses seven model prefixes
and a remainder group. The [72 MILPs](compact.md) use source manifest and
known reference status. This small development set cannot represent all
MIPLIB. Some models guided solver development.

The published order within each group sorts by SHA-256 of
`jkopt-20261225-A/<suite>/<instance>` before solving. For a fresh draw, add
`--seed 42` to both sample commands. The [sampler](../bench/src/sampling.ts)
uses Knotkit's SplitMix32 and Fisher–Yates shuffle without replacement.
It takes two models per group where possible and assigns remaining slots
to the largest population divided by the next seat number. Each selected
model represents its group's population divided by the number drawn.
Larger samples include every model in the smaller draw with the same seed.

For each of 5,000 simulated draws we estimated jkopt's pass rate minus each
peer's rate, then took the larger absolute error against the complete panel.
The calibrated sizes target a 95th percentile of at most five percentage
points per family. The [original simulation](results/sampling/calibration.tsv)
used NumPy and seed 20261225. The runner repeats the check with Knotkit on
each complete panel. Sampling variability, new builds and machine load can
change the result. This is a retrospective check on these models.

[Paired counts and weighted estimates](results/sampling/summary.tsv) include
a separate cost ratio using a 10 **second** shift and charging misses the
whole budget. Its sampling error can be much larger than pass-rate error.
The [native suite reports](../bench/README.md) shift continuous times by 10 ms and MILP by 1 s.
Use repeated measurements and a complete affected panel for close speed
comparisons. Keep rare failures, certificates, indicators, reordered models
and application-specific tests in the wider regression suite.

## Time and solution quality

![Cumulative accepted answers by elapsed time for each family](results/sampling/deadlines.png)

A timeout or rejected answer stays in the denominator. The curves use
elapsed times recorded at the stated limit. A solver may behave differently
when started with a shorter deadline.

![Per-model time ratios on shared successful solves](results/sampling/paired.png)

Only pairs passing both checks contribute to a timing ratio. For example,
PIQP was faster on 45 of 121 shared QPs. Only 13 MILPs passed for both
jkopt and HiGHS, so their median ratio has limited scope.

On the 64 MILPs with known optima, the [incumbent audit](results/sampling/incumbents.tsv)
found 61 valid jkopt points at return, 56 for HiGHS and 54 for SCIP. Those
counts include late returns. The strict comparison counts only on-time
accepted completions and includes eight known infeasible models.
