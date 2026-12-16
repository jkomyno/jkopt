# Known problems

Weaknesses found in a review on 2026-12-14. Each entry cites the report
that shows it. Check an entry off only when a measurement or a test shows
it is fixed, and link that evidence.

The [December 15 review](benchmarks/solver-review.md) revisits the 17
items previously marked complete. The [follow-up](benchmarks/refinement.md) closes the two QP
regressions. Historical measurements below describe the builds that produced them.

## MILP scorecard

[Repair through continuous equalities](benchmarks/choices.md) raised
coverage from 27 to **30 of 88** difficult inputs. All three gains
came from one scheduling family. Both builds proved two results.

[One second on 72 compact models](benchmarks/choices.md#four-solvers-on-72-compact-models) gave jkopt
16 accepted proofs, Gurobi 21, SCIP 13 and HiGHS 12. jkopt found 60
unflagged points and Gurobi 57. **Objective quality and bounds remain
weak.** On shared results Gurobi won 31 objectives to six and 35
bounds to 11. HiGHS and SCIP also won more bound comparisons than
jkopt. The sample fits a size-limited license and includes development
inputs. The published `supportcase26` discrepancy remains flagged.

[Generic repair and propagation](benchmarks/feasibility.md) raised
one-second coverage from **10 to 27 of 88** on difficult development
models. Two-second coverage rose from 18 to 19 on 24 transfer models
and from 7 to 9 on 20 models outside the MIPLIB easy list. Proof
counts stayed flat. On the 88, two shared costs and seven bounds worsened.
[Limiting stalled dives](benchmarks/feasibility.md#limiting-unsuccessful-dives)
cut aggregate early solve time by 18% while retaining all 19 early points.

On [20 models outside the easy list](benchmarks/difficult.md#five-seconds-with-scip)
at five seconds, jkopt initially found 9 feasible points, HiGHS 10 and
SCIP 11. The [jkopt replay](benchmarks/difficult.md#replay-after-continuous-endpoint-repair)
reached 10. On the 18 inputs all three read, coverage remained 8, 10
and 10 respectively. None proved a result.

**General search still trails HiGHS and SCIP.** In the [fresh 20-model
evaluation](benchmarks/unseen.md), jkopt proved 2 results and found
11 feasible points. HiGHS achieved 6 and 14, SCIP 7 and 15. Median
peak memory was 14 MiB for jkopt, 115 for HiGHS and 134 for SCIP.
After diagnosing the sole numerical stop, a [full replay](benchmarks/unseen.md#replay-after-diagnosing-the-numerical-stop)
reached three proofs and kept all 11 feasible points.
The [general search replay](benchmarks/unseen.md#general-search-replay)
then reached **four proofs and 12 checked points**. It proved
`10teams` at 924 and found the first point on `b2c1s1`. Median peak
memory rose to 19 MiB. Six bounds improved and three weakened.

The following 60 models guided development. Both evaluations used
a ten-second limit per model.
A proof means an optimal or infeasible result accepted by the benchmark
audit. Feasible points include incumbents from unfinished searches.

| jkopt build | Proofs | Checked feasible points | Numerical stops | Unsupported inputs |
| --- | ---: | ---: | ---: | ---: |
| [Initial run](benchmarks/holdout.md#results-at-10-seconds) | 7 | 28 | 7 | 7 |
| [Quota pricing](benchmarks/holdout.md#quota-replay) | 18 | 37 | 0 | 0 |
| [Job shop](benchmarks/holdout.md#job-shop-replay) | 22 | 41 | 0 | 0 |
| [Project scheduling](benchmarks/holdout.md#project-replay) | 24 | 41 | 0 | 0 |

On the 52 mutually readable, unflagged inputs in the project replay,
jkopt proved 18 results to HiGHS's 10. HiGHS returned 36 feasible
objectives to jkopt's 33 and won 19 bound comparisons to nine.
The [six indicator cases](benchmarks/results/project-pricing-indicators.tsv)
now all finish within one second.

Since that replay, [flow reconstruction](benchmarks/results/dispatch-10s.tsv)
proved two more cases at the root. The table counts only full runs.

The main priorities are finding feasible points on mixed models,
improving bounds early in search, and resolving the `supportcase26`
reference discrepancy. See sections 2 and 3 for the evidence.

## 0. Correctness

- [ ] **An LP can be accepted as optimal with a wrong objective.** On a
  random LP, simplex reports Optimal at 2.0 where HiGHS reports 42. The
  relative acceptance test does not bound the objective error. 16 of
  3,000 random LPs disagree with HiGHS. Cause: a bound violation of 1e-9
  times a coefficient of 7e9 satisfied a row that misses by 8 at the
  bound. The shared KKT measure now also checks rows at
  the point clamped to its bounds. Against an exact rational oracle,
  wrong optimal answers fell from 17 to 4 and later to 2. The original
  random corpus and oracle were absent from the handoff. We have
  regression tests for the known mechanisms. The two remaining reports
  still need independently replayable inputs. A [new exact check](scripts/check_small_lp.py)
  found 148 objective misses on 6,000 scaled polygons at the handoff.
  Repricing amplified violations leaves one miss (seed 2860) and three
  numerical stops ([exceptions](benchmarks/results/review-oracle.tsv)).
  The [follow-up](benchmarks/refinement.md) verified seeds 0–11,999
  after correcting zero-bound steps, tiny pivots and cancellation in
  active rows.
  The [extended oracle](benchmarks/conflict-cuts.md#open-lp-accuracy-failures)
  exposed false optima on 16037, 20985 and 21254 and a numerical stop
  on 26752. All four now have exact [Lean proofs](verification/README.md).
  The [first million cases](benchmarks/lean-certificates.md) found and
  resolved 18 further objective misses and 19 numerical stops. All
  1,000,000 simplex objectives passed at `1e-8`. A [second million](benchmarks/lean-certificates.md#checking-the-exported-point)
  exposed two more misses and six stops in the earlier build. All two
  million now pass scaled row and cost tests at `1e-8`. This item stays open
  for the two original reports without replayable inputs.
- [x] **Row residuals share one norm.** An LP with `x ≥ 1` and
  `y ≤ 1e12` accepted the origin with zero gap. LP acceptance now includes
  individual row and variable violations on their own scales, before
  and after clamping. The [public regression](tests/solver.rs) recovers
  the optimum and [all 91 Netlib LPs](benchmarks/solver-review.md)
  still verify at `1e-8`.

## 1. Evaluation

- [x] **No held-out MILP set.** Fixed by [60 held-out models](benchmarks/holdout.md). Milestones 12 to 20 were developed on the
  same 178 MIPLIB models they report ([milp-9](benchmarks/milp-9.md)).
  A gain from a new detector cannot be told apart from overfitting.
  On the new set at 10 s, jkopt proves 7, HiGHS 10 and SCIP 11.
- [x] **Only 250 ms MILP budgets.** Fixed: the held-out set runs at 10 s
  and 60 s. At 60 s jkopt proves 10, HiGHS 23 and SCIP 16. Every MIPLIB sweep stops at 250 ms,
  which rewards proofs before the first LP. At 5 s on ten sampled models
  HiGHS found five feasible points and jkopt two, with lower costs on
  both shared cases ([milp-9](benchmarks/milp-9.md)).
- [x] **HiGHS is the only MILP baseline.** SCIP, the reference open-source
  MILP solver, is never measured. Fixed: `compare_miplib.py --solvers highs scip`.
- [x] **No QP baselines on a standard set.** Maros is never compared
  with Clarabel, PIQP, ProxQP or OSQP. Fixed by
  [`compare_maros.py`](scripts/compare_maros.py). At `1e-8`, jkopt verifies
  135, Clarabel 117, PIQP 116, ProxQP 84 and OSQP 46.
- [ ] **No GPU LP baseline.** The GPU path is never compared with
  cuPDLPx, which implements the same method. Out of scope for local work:
  it needs an NVIDIA host and runs only when the maintainer chooses.

## 2. General branch and bound

- [x] **Search does not improve with time.** On `pg` and `pg5_34` the
  incumbents and bounds at 5 s matched those at 250 ms
  ([milp-19](benchmarks/milp-19.md)). 158 of 178 models stay unproven,
  with a median gap of 32.72% ([milp-20](benchmarks/milp-20.md)).
  Cause: depth-first node selection. The root's second child stayed open,
  so the global bound at 60 s equaled the bound at 1 s on 11 of 12
  development models. Fixed: the search plunges while the deepest sibling
  is within a quarter of the gap, then resumes at the weakest parked node.
  The bound now improves at 10 s on 9 of 12 models.
- [x] **Resumed nodes start from the last basis, not their parent's.**
  `mas76` needs 15.2 simplex iterations per node instead of 9.7, and its
  proof takes 47.5 s instead of 27.8 s. Storing every parent basis raised
  RSS to 791 MiB, so this needs a memory budget. Fixed: parked nodes keep
  a 2-bit parent basis under a 64 MiB budget. `mas76` drops to 7.78
  iterations per node and proves in about 36 s, with RSS at 64 MiB. The
  178-model regression at 10 s kept 21 proofs with 0 check failures.
  A [follow-up](benchmarks/solver-review.md) keeps unresolved leaves
  in the global gap so `neos-3754480-nidda` can keep searching.
  `neos-5107597-kakapo` keeps its bound at 0, where it reached 81 before.
- [ ] **Weak root bound.** The original MIR pass ran only on rows with
  small integer coefficients, at most 8 cuts and 2 rounds, and only at
  the root. It lacked cover and implied bound cuts. HiGHS's root cuts close
  over half of jkopt's remaining gap on 5 of 12 development models.
  Partly fixed. Complemented MIR now aggregates rows with continuous
  columns, fractional coefficients and variable bounds, and runs rounds
  until the bound stalls. The root bound rose on 5 of 12 development
  models and passed HiGHS's on `binkar10_1`. The 178-model regression at
  2 s kept 20 proofs with 0 check failures. [Lifted binary covers](benchmarks/refinement.md)
  now run when other separators stall. [Flow covers and implied bounds](benchmarks/conflict-cuts.md)
  are implemented. At 256 nodes four bounds improved and one worsened
  across 48 matched pairs. [Odd-cycle cuts](benchmarks/milp-21.md)
  closed four generated models at the root. The MIPLIB follow-up found
  no repeatable improvement. [Discount pricing](benchmarks/results/discount-1s.tsv)
  improved the bound on `neos-933966` from 265 to 316 against a reference
  of 318. [Linked discounts](benchmarks/results/linked-discount-1s.tsv)
  reached the reference bound of 3,010 on `neos-935769`. Both guided
  development. [Multicover pricing](benchmarks/results/multicover-1s.tsv)
  reached the reference bound of 12 on `30_70_45_095_98`.
  [Unit demand pricing](benchmarks/results/cover-prices-10s.tsv) matched
  HiGHS on `core2536-691` and `rail507` at ten seconds. The overall
  gap to HiGHS remains open.
- [x] **No improvement heuristics on mixed models.** HiGHS's sub-MIP
  heuristics found 62 of its 95 improving incumbents on the development
  models. jkopt's run only on pure binary models. Fixed: RINS runs as a
  sub-MIP on every model with an incumbent. On the 178-model regression
  at 10 s, incumbents improved on 21 models and worsened on 7, and
  `decomp2` gained a proof. `mas76` no longer proves within 60 s.
- [x] **Reliability branching stops after 24 probes** for the whole search.
  After 24 probes, the solver allows two more for every 32 eligible
  decisions with an incumbent. [Matched tests](benchmarks/milp-presolve.md)
  show both improvements and regressions at 256 nodes.
- [x] **Presolve only propagates bounds.** The general CPU search can
  now remove fixed columns and box-redundant rows and tighten oversized
  coefficients. [Restricted capacity proofs](benchmarks/milp-presolve.md)
  fell from 570 to 33 ms in total. The 178-model proof count stayed at 20.

## 3. MILP coverage and robustness

- [x] **Numerical stop on an infeasible model.** In the [fresh evaluation](benchmarks/unseen.md),
  `neos-3135526-osun` stopped after 61 LP solves in 1.22 s. Both
  comparison solvers proved infeasibility. [Switch enumeration](benchmarks/results/switch-conflict.tsv)
  now proves infeasibility in presolve in all three runs. An
  [independent exact check](scripts/check_switch_conflict.py) verifies
  the contradiction. The underlying numerical failure remains undiagnosed.

- [x] **Frequent numerical stops.** 7 of 60 held-out models end in
  `NumericalError` at 10 s. HiGHS and SCIP have none
  ([holdout](benchmarks/holdout.md)). Partly fixed. Simplex now tightens
  its stopping test when a large row scale hides a big-M violation,
  which stopped `umts`. Node bounds over free columns, unbounded rays
  and presolve proofs now use exact rational multipliers. On 2,000
  random MILPs checked against enumeration, numerical stops fell from
  42 to 0 with no wrong answers. Propagation no longer turns exact zero
  bounds into subnormal numbers, which 28 of 240 MIPLIB models produced.
  Simplex now judges a blocked row without a certificate in original
  units, and retries the ratio test with an absolute pivot tolerance when
  a large tableau entry hides the repairing column. Stops on the 240
  MIPLIB models at 10 s fell from 7 to 4. `supportcase40` (roundoff
  reduced costs on unbounded columns), `traininstance2`, `leo1` and
  `leo2` remained in that sweep. Both builds reached 10 s on those four
  in a [later replay](benchmarks/conflict-cuts.md#recovering-a-failed-child-relaxation).
  On `traininstance6`, retrying with implied bounds recovered a checked
  point in four of four trials. Its gap remained 100%.
  The [new held-out sweep](benchmarks/holdout.md#december-15-follow-up)
  recorded one numerical stop at 10 s and two at 60 s before that retry
  change. A [targeted replay](benchmarks/holdout.md#failed-root-replay)
  now gets past the root on `neos-5075914-elvire`. Neither that model
  nor `neos-3699377-maori` returned an incumbent. The [full replay](benchmarks/holdout.md#root-retry-on-all-60-models)
  had no numerical stops at 10 s. The [60 s replay](benchmarks/holdout.md#root-recovery-at-60-seconds)
  also had none, with all 60 audits passing.
- [x] **Lost infeasibility proof on `neos-2626858-aoos`.** The
  [60 s replay](benchmarks/holdout.md#root-recovery-at-60-seconds)
  timed out after 193,641 nodes. The earlier proof took 79,143 nodes.
  [Tighter integer row bounds](benchmarks/holdout.md#bounded-remainders)
  restored the proof in 36,721 nodes at 10.17 s.
- [x] **Indicator constraints are not read.** 6 of 60 held-out models
  use MPS `INDICATORS` sections. SCIP solves them. Fixed: the parser
  reads them. Fixed switches now bypass big-M. Variable switches use
  [outward rounding](src/pdlp/milp/indicator.rs). `check_milp.py`
  checks active indicator rows. Evidence on 14 non-held-out indicator
  models: no bound above a reference, and MIPLIB's reference points pass
  the checker. That run proved one optimum in 10 s. The separate
  [six-model replay](benchmarks/results/project-pricing-indicators.tsv)
  now proves all six in under one second each. They guided development.
  Search quality on the other 14 needs a fresh measurement.
- [ ] **Worse incumbents.** In the [December 15 held-out sweep](benchmarks/holdout.md#december-15-follow-up),
  HiGHS had the better objective 15 times and jkopt once among 26
  shared points at 10 s. At 60 s HiGHS won 19 and the other 10 tied.
  [Disjoint set pricing and exchanges](benchmarks/results/disjoint-sets.tsv)
  now reach the reference on `neos-1445743` in three 250 ms runs.
  In the [bundle cover replay](benchmarks/holdout.md#bundle-cover-replay)
  HiGHS won 14 of 29 shared points, jkopt won four and 11 tied.
  [Counting attainable rewards](benchmarks/results/threshold-rewards.tsv)
  then closed the gap on `prod1`. These cases guided development.
  In the [balanced league replay](benchmarks/holdout.md#balanced-league-replay)
  jkopt won seven of 29 paired objectives, HiGHS won nine and 13 tied.
  The [quota replay](benchmarks/holdout.md#quota-replay) recorded eight
  wins each and 13 ties. HiGHS still won 20 bound comparisons to nine.
  In the [job shop replay](benchmarks/holdout.md#job-shop-replay)
  jkopt won nine of 29 paired objectives, HiGHS won seven and 13 tied.
  HiGHS still had the stronger bound on 19 of 47 pairs to nine for jkopt.
  These models guided development. The broader incumbent gap remains open.

- [x] **Unbounded or free integer domains are rejected.** Nine MIPLIB
  models fail before solving ([milp-9](benchmarks/milp-9.md),
  [activation](benchmarks/activation.md)). Fixed: only finite bounds
  beyond ±2⁵³ are rejected. `supportcase42` now returns a checked point
  of cost 40, and `buildingenergy` searches. On 400 random models with
  free integers, rejections fell from 40 to 0, with no wrong answers
  against enumeration.
- [x] **Numerical stop on `glass4`** ([milp-12](benchmarks/milp-12.md)).
  Already fixed in [milestone 15](benchmarks/milp-15.md#recovery-on-glass4).
  It has reached the time limit in every sweep since then.
- [x] **Time-budget regressions** on `binkar10_1` and
  `supportcase26` ([milp-11](benchmarks/milp-11.md)). In [five replays](benchmarks/milp-23.md)
  at 250 ms both beat their pre-regression costs every time.
- [ ] **MIPLIB audit discrepancy on `supportcase26`.** The published cost
  1745.123813 is below the independent [exact optimum](scripts/check_chain_schedule.py)
  of about 1745.124182346033. The [official audit](benchmarks/results/chain-replay.tsv)
  still fails. The source of the discrepancy remains unknown.

## 4. Linear programs

- [ ] **Slower than HiGHS IPM on Netlib overall.** Shifted geometric mean
  76.79 ms against 67.84 ms. The largest deficits are `dfl001` (1.26 s)
  and `greenbeb` (0.61 s, simplex path)
  ([benchmarks](benchmarks/README.md#sparse-factors-on-apple-silicon)).
  Partly fixed. Interior trials now stop at their first acceptable point,
  which lowered the 91-model SGM10 from about 78.6 to 74.9 ms over two
  alternating runs each. Ordering is not the cause on `dfl001`: COLAMD
  saves only 5% of fill. `greenbeb` routes to simplex because 92% of its
  rows are equalities. Forcing the interior method stalls at a dual
  residual near 1e-9. `pilot87` shows the same stall. Smaller
  regularization fixes it but breaks `dfl001`.
- [ ] **GPU PDHG untested at scale.** No large LP set (Mittelmann LP,
  MIPLIB relaxations) has been run on CUDA. Needs an NVIDIA host, like
  the GPU baseline.

## 5. QP, SOCP and warm starts

- [x] **Warm starts are slower than cold solves** on LIPMWALK, 45.30 ms
  against 37.65 ms for six updates ([convex](benchmarks/convex.md)).
  The direct ADMM session retains the adapted penalty. Across six
  alternating trials the six updates took a median 0.470 ms warm and
  1.528 ms cold, with 512 and 1,344 iterations respectively
  ([trial log](benchmarks/results/review-lipmwalk.tsv)).
- [x] **Adaptive penalty slows seven Maros models on the direct method.**
  A bounded Newton trial after prolonged ADMM iteration reduces
  `primalc2` from 17,216 iterations to 1,046, below the fixed control's
  6,912. All seven took fewer iterations than the fixed control.
  [Details and solve times](benchmarks/refinement.md) separate the
  Newton fallback from the unchanged adaptive penalty update.
- [x] **QP acceptance let objective errors through.** Summing absolute
  price terms fixed cancellation but left six large errors on convex
  regression. The direct solver now checks the whole curve and the dual
  objective. All 116 small direct cases passed independent KKT checks.
  [Rational bounds](benchmarks/results/refine-liswet.tsv) confirm the
  six recovered objectives and the tenfold error in the `liswet8` reference.
- [x] **Maros solved only at `1e-4`.** No run at `1e-6` or `1e-8`
  ([benchmarks](benchmarks/README.md#full-automatic-qp-sweep)). Fixed:
  the [earlier comparison](benchmarks/maros-comparison.md) used a
  signed gap. The [review](benchmarks/solver-review.md) repeats both
  tolerances with the updated checker.
- [ ] **Slower than PIQP on QPs both solve.** On models both verify at
  `1e-6`, PIQP's SGM10 is 0.087 s against jkopt's 0.128 s. jkopt leads
  only on solve count. `qpilotno` stalls at `1e-6`, and `qscfxm3` and
  `cvxqp3_l` fail at `1e-8`.
- [x] **One synthetic SOCP.** No public conic set such as CBLIB is tested
  ([benchmarks](benchmarks/README.md#control-qp-and-clearance-socp)).
  Fixed: [41 CBLIB SOCPs](benchmarks/conic.md) against Clarabel, SCS
  and ECOS under one independent check.
- [ ] **Weak on public SOCPs.** At `1e-6` jkopt verifies 9 of 41 CBLIB
  instances, against 18 for Clarabel and ECOS and 11 for SCS. Every
  failure is a time-out, never a wrong claim. Large cones (10,000 to
  99,998 coordinates) stall, and `sched_*_orig` stops with residuals
  above 1e2, which suggests poor scaling. Only PDHG accepts cones, so
  an interior-point cone method is missing. Partly fixed. The cause was
  cones whose optimum sits far from the cone axis (rapidity 3 to 5),
  which no diagonal preconditioner resolves. PDHG now applies a per-cone
  Lorentz boost in variable space where that is exact. Verified instances
  rose from 9 to 13 at `1e-6` and from 14 to 18 at `1e-4`, with none
  lost. `nb`, `nql60`, `nql90` and `qssp30` still stall near the
  tolerance as the primal weight collapses, and `chainsing-50000` times out.
