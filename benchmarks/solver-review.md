# Solver review, December 15

The handoff is preserved at `b8a9279`. The first comparison uses
`64a2e3d`. The final simplex and MILP checks use `f68047e`.
This review initially kept 14 of 17 items closed. The
[follow-up](refinement.md) closes the two QP issues and updates the
[tracker](../PROBLEMS.md). A KKT tolerance alone cannot certify objective accuracy on
ill-conditioned LPs or QPs, and adapting the direct penalty still costs
iterations on some models.

## Review of the 17 closures

| Area | Evidence and decision |
| --- | --- |
| LP objective accuracy | Reopened. The two outstanding historical reports lack replay inputs. The new 6,000-case experiment below found one remaining objective miss. |
| LP row scaling | Fixed a fresh counterexample in [the solver tests](../tests/solver.rs). The new test exercises final acceptance and convergence. |
| Held-out sample, longer deadlines, second MILP baseline | Kept all three. The 60 held-out names and SHA-256 hashes are disjoint from all 240 MIPLIB benchmark files. Recounting [10 s and 60 s logs](holdout.md) gives 7 and 10 accepted jkopt proofs, 10 and 23 for HiGHS, 11 and 16 for SCIP. These are historical runs. |
| QP baselines, tight tolerances | Kept both. [Maros](maros-comparison.md) covers four competing solvers. The new scores below use a stricter common gap rule. |
| Node selection, basis retention, mixed improvement | Kept all three implementations. [Parked nodes](../src/pdlp/milp/nodes.rs) retain parent bases within a memory budget. [RINS](../src/pdlp/milp/rins.rs) checks candidates on the parent problem. Historical long-run improvements remain workload dependent. |
| Indicators, free integers, glass4 | Kept all three after fixing indicator rounding. [Enumeration and indicator tests](../tests/milp.rs) pass. The [replay](results/review-miplib-replay.tsv) reaches the time limit on glass4 in all three rounds. |
| Warm updates | Confirmed on the seven-file LIPMWALK sequence with measured times below. |
| Adaptive penalty regressions | Reopened. Direct `primalc2` takes 17,216 iterations at `1e-4`, above the reported fixed-penalty 6,912. |
| QP objective accuracy | Reopened. Direct `qforplan` now returns 7.45663246e9 at `1e-4`, within 1.3e-7 relative to the published value. The six reported direct objective discrepancies still need case-by-case review. |
| Public SOCP coverage | Kept. The [41-case comparison](conic.md) is historical. Five cases were rerun here on CPU and Metal. |

## Correctness and proof quality

Two small examples reported `Optimal` with zero objective and zero gap in
the handoff. Maximizing `x` in `[0, 1e16]` with a fixed active switch
imposing `x ≤ 1` now returns 1 with bound 1. Minimizing nonnegative `x`
with `x ≥ 1` and an unrelated `0 ≤ y ≤ 1e12` now returns 0.99999999856
in 45 PDHG iterations at `1e-8`. Previously it accepted the origin at
iteration zero. The independent [Netlib scorer](../scripts/compare_netlib.py)
checks each LP row, clamps variables for a second feasibility check and
sums absolute price terms for quadratic objectives.

The [paired MILP run](results/review-miplib.tsv) used a 250 ms solve
budget, eight-second process limit, one CPU thread and the M20 cohort.
Both builds proved the same 20 of 178, hit the time limit on 158 and
had zero failed checks. The one-second shifted mean was 221.88 ms before
and 221.72 ms after. Concurrent local checks make differences this small
inconclusive. The revised build found 88 checked points versus 89.
Among 88 common points, five improved, 76 tied and seven worsened.
On `tr12-30`, the missing case, three additional trials produced a point
twice before and once after. Across five powers of two and 100 seeds,
all 500 small binary MILPs matched exhaustive enumeration.

A stricter intermediate build stopped at node 78 on `neos-3754480-nidda`.
A finite variable box had amplified a tiny price error. The search now
tries rational multipliers and carries unresolved bounds in the global gap
while visiting siblings. In [two-second replays](results/review-nidda-2s.tsv)
the revised build explored over 5,000 nodes both times but returned a
slightly worse cost, 13,377.33 versus 13,373.55. Neither proved optimality.

## Simplex refinement and final replays

[The new oracle](../scripts/check_small_lp.py) enumerates the vertices of
bounded two-variable LPs using exact rational arithmetic. Coefficients vary
by powers of two. The error target is `|reported − exact| / max(1, |exact|) ≤ 1e-8`.
A miss means the solver claimed an optimum outside that target. An
unresolved case here returned `NumericalError`. The [exception log](results/review-oracle.tsv)
includes every seed where either build missed or stopped.

| Seeds | Handoff misses | Revised misses | Handoff unresolved | Revised unresolved |
| --- | ---: | ---: | ---: | ---: |
| 0–2999, used in development | 85 | 1 | 1 | 1 |
| 3000–5999, run after the change | 63 | 0 | 3 | 2 |

A small basic violation can change a row substantially after unscaling
or clamping. Simplex now prices again below the scaled violation while
sharing the solve budgets. The [two reduced examples](../tests/simplex.rs)
also check warm solves. At seed 2860, the exact optimum is zero and
simplex returns −1.11759e−8 with primal residual 3.73e−9. Seeds 1896,
5315 and 5684 remain unresolved. This corpus measures a specific family
of scaled polygons. It cannot reproduce the missing historical inputs.

To repeat the check, save the executable at each revision and use the
current oracle on each. A nonzero exit code flags a wrong answer.

```sh
mise exec -- cargo build --release --locked --features direct,threads,wgpu --bin jkopt
python3 scripts/check_small_lp.py target/release/jkopt --seeds 6000
```

The [final Netlib run](results/review-netlib-final.tsv) verified all
91 LPs at `1e-8`, with a shifted mean of 72.07 ms. The [final MIPLIB
comparison](results/review-miplib-final.tsv) again verified the same 20
proofs per build with 158 timeouts and no failed checks. The revised build
found 89 feasible points versus 88, adding `timtab1`. Six shared costs
improved, five worsened and 77 tied. Both shifted means round to 221.8 ms.
These short runs show no meaningful overall speed or coverage change.

## Continuous workloads before simplex refinement

- [Netlib](results/review-netlib.tsv) verified 91/91 at `1e-8`, all within
  objective tolerance. The ten-second shifted mean was 71.18 ms versus
  71.48 ms in the earlier run with the old scorer.
- [LIPMWALK](results/review-lipmwalk.tsv) took 0.470 ms warm versus
  1.528 ms cold for six updates, a 3.25× ratio of median totals across
  six alternating trials. All 72 solves reached `Optimal`. Warm updates
  used 512 iterations per sequence and cold solves used 1,344. Timers
  include updates or reconstruction and exclude the seed solve.
- [Maros at 1e-6](results/review-maros-1e-6.tsv) verified 136/138 under
  a ten-second limit. `qpilotno` and `qscfxm3` timed out.
- [Maros at 1e-8](results/review-maros-1e-8.tsv) verified 135/138.
  The same two cases plus `cvxqp3_l` hit the limit.

## Long cones on Metal

The GPU now uses a workgroup of 128 lanes for each cone with at least
1,024 tail entries. Smaller cones keep the old projection. The comparison
used WGPU on an Apple M1 Pro, single precision, tolerance `1e-4`, a three-second
solve budget and alternating order in fresh processes. The baseline used
the serial projection at `d083f8a`. The parallel build used `64a2e3d`.
There was no CPU double-precision correction at this tolerance.

| Case | Metric | Serial median | Parallel median | Ratio |
| --- | --- | ---: | ---: | ---: |
| [CBLIB chainsing-1000-3](results/review-chains.tsv) | setup and solve | 2,665 ms | 263 ms | 10.12× |
| [100,000 tail entries](results/review-long.tsv) | setup and solve | 2,643 ms | 133 ms | 19.83× |
| Same cone | solve | 2,613 ms | 103 ms | 25.33× |
| 1,000 tail entries | solve | 46.52 ms | 46.81 ms | 0.99× |

All three runs of each build on the public model passed the independent
CBF check. A [second three-round run](results/review-chains-repeat.tsv)
with the paired harness verified all six again, with a median of 2,659 ms
versus 276 ms (9.63×). The synthetic problem minimizes the leading coordinate over
a Lorentz cone with a tail of ones. Its optimum is the square root of
the tail length. All five runs per build and size took 45 iterations and
met the objective and residual targets.

In a separate [five-model sample](results/review-cones.tsv) the CPU
verified four and WGPU verified three. The CPU was faster on all three
common successes. Both missed `sched_50_50_orig` and WGPU also missed
`sched_50_50_scaled`. These local timings varied with concurrent work.
The CUDA feature compiled. The NVIDIA follow-up below adds a hardware run.

To repeat the synthetic comparison, build the harness at each revision
and save the two executable paths from Cargo's output. For the public
sample, run the last command again with `--device cpu`.

```sh
mise exec -- cargo bench --locked --bench cblib --features direct,threads,wgpu --no-run --message-format=json
python3 scripts/compare_cone_projection.py "$serial" "$parallel"
set -- sambal chainsing-1000-3 nql30 sched_50_50_orig sched_50_50_scaled
uv run scripts/fetch_cblib.py --only "$@"
uv run scripts/compare_cblib.py --jkopt-pair "$serial" "$parallel" --only chainsing-1000-3 --rounds 3 --device wgpu --precision f32 --tolerance 1e-4 --time-limit 3
uv run scripts/compare_cblib.py --only "$@" --solvers jkopt --device wgpu --precision f32 --tolerance 1e-4 --time-limit 3
```

## NVIDIA follow-up on December 15

One NVIDIA H100 80GB HBM3 ran the [CUDA conic test](../tests/conic.rs)
on revision `d7fe823` in release mode. Both precisions passed, including
short and long cones together, partial groups, a zero tail and changed
objectives. The [execution record](results/cones-h100.json) includes
executable hashes. CPU compilation was separate.

The [same analytic comparison](results/cones-h100.tsv) used five
alternating rounds in new processes, `f32`, tolerance `1e-4`, and five
seconds per solve. All 20 solves passed in 45 iterations each. Both
executables used the same revision. The serial control changed only
`LONG_TAIL` in [cones.rs](../src/pdlp/gpu/cones.rs) to `usize::MAX`.

| Tail | Timed work | Serial median | Parallel median | Ratio |
| ---: | --- | ---: | ---: | ---: |
| 100,000 | solve | 1,063.3 ms | 204.6 ms | 5.20× |
| 100,000 | setup and solve | 1,354.4 ms | 439.6 ms | 3.08× |
| 1,000 | solve | 128.58 ms | 128.63 ms | 1.00× |

The measured scope is a single long cone on a fresh CUDA solver. Neither
steady-state throughput nor a GPU advantage over the CPU follows from
this test. The GPU job used synthetic inputs only.

```sh
mise exec -- cargo test --locked --release --features cuda --test conic -- --ignored --exact cuda_quadratics_and_mixed_cone_batches
mise exec -- cargo build --locked --release --features cuda --bench cblib --message-format=json
python3 scripts/compare_cone_projection.py "$serial" "$parallel" --device cuda --seconds 5
```
