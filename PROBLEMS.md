# Known problems

Weaknesses found in a review on 2026-12-14. Each entry cites the report
that shows it. Check an entry off only when a measurement or a test shows
it is fixed, and link that evidence.

## 0. Correctness

- [x] **An LP can be accepted as optimal with a wrong objective.** On a
  random LP, simplex reports Optimal at 2.0 where HiGHS reports 42. The
  relative acceptance test does not bound the objective error. 16 of
  3,000 random LPs disagree with HiGHS. Cause: a bound violation of 1e-9
  times a coefficient of 7e9 satisfied a row that misses by 8 at the
  bound. Fixed in the shared KKT measure, which now also checks rows at
  the point clamped to its bounds. Against an exact rational oracle,
  wrong optimal answers fell from 17 to 4. Netlib (91 of 91) and Maros
  (138 of 138) are unchanged.
- [x] **Row residuals share one norm.** The primal residual divides by
  the norm of all row bounds, so a row with right-hand side 0 inherits
  tolerance from rows near 1e4 or 1e6. Two random LPs are still accepted
  with wrong objectives this way. The MILP incumbent check has the
  same bound-violation pattern in separate code. Fixed: simplex keeps
  repricing while any row misses on its own scale. The global measure
  still decides acceptance, so PDHG tolerances keep their meaning. Both
  LPs now solve correctly. Netlib and Maros status and iteration counts
  are identical. The MILP check now tests rows at the clamped point too.
  Two random LPs remain wrong. One misses a row by 3.3e-15, below any
  tolerance. The other needs a hard per-row test, which would cost four
  correct answers.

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
  `neos-3754480-nidda` now reaches an existing numerical stop sooner.
  `neos-5107597-kakapo` keeps its bound at 0, where it reached 81 before.
- [ ] **Weak root bound.** MIR runs only on rows with small integer
  coefficients, at most 8 cuts and 2 rounds, and only at the root. No
  cover, flow cover or implied bound cuts exist. HiGHS's root cuts close
  over half of jkopt's remaining gap on 5 of 12 development models.
  Partly fixed. Complemented MIR now aggregates rows with continuous
  columns, fractional coefficients and variable bounds, and runs rounds
  until the bound stalls. The root bound rose on 5 of 12 development
  models and passed HiGHS's on `binkar10_1`. The 178-model regression at
  2 s kept 20 proofs with 0 check failures. Cover, flow cover and
  implied bound cuts are still missing.
- [x] **No improvement heuristics on mixed models.** HiGHS's sub-MIP
  heuristics found 62 of its 95 improving incumbents on the development
  models. jkopt's run only on pure binary models. Fixed: RINS runs as a
  sub-MIP on every model with an incumbent. On the 178-model regression
  at 10 s, incumbents improved on 21 models and worsened on 7, and
  `decomp2` gained a proof. `mas76` no longer proves within 60 s.
- [ ] **Reliability branching stops after 24 probes** for the whole search.
- [ ] **Presolve only propagates bounds.** It removes no rows or columns.

## 3. MILP coverage and robustness

- [ ] **Frequent numerical stops.** 7 of 60 held-out models end in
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
  `leo2` remain.
- [x] **Indicator constraints are not read.** 6 of 60 held-out models
  use MPS `INDICATORS` sections. SCIP solves them. Fixed: the parser
  reads them and the search uses exact big-M rows. `check_milp.py`
  checks active indicator rows. Evidence on 14 non-held-out indicator
  models: no bound above a reference, and MIPLIB's reference points pass
  the checker. Search quality on them stays weak (one optimum in 10 s).
- [ ] **Worse incumbents.** Where both returned a point on the held-out
  set, HiGHS had the better objective 17 times and jkopt never.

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
- [ ] **Open time-budget regressions** on `binkar10_1` and
  `supportcase26` ([milp-11](benchmarks/milp-11.md)).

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
  Fixed: the direct ADMM penalty now adapts as in OSQP and the session
  keeps it. Six warm updates take 448 iterations against 1,216 cold,
  down from 51,648 and 42,880. Timings will be re-recorded on an idle
  machine.
- [x] **Adaptive penalty slows seven Maros models on the direct method.**
  `primalc2` needs 89,408 iterations, up from 6,912, because only its
  gap stays open. `gouldqp2`, `primalc1`, `primalc5`, `qbrandy`,
  `qscsd8` and `qsctap1` need over 1.5 times as many. The default
  automatic route is unaffected and still solves 138 of 138. Fixed: the
  penalty balance uses the stopping test's divisors and each side's share
  of the gap. The direct method solves 108 of 116 at 10 s, up from 103,
  with 3.9 times fewer iterations on common models. `primalc2` takes
  17,216 iterations, still above the fixed-penalty 6,912.
- [x] **QP acceptance let objective errors through.** With the penalty fix,
  `qforplan` passed at `1e-4` with an 11% objective error. Price terms
  of opposite sign cancelled in the signed gap. QPs now measure the gap
  as the sum of term magnitudes, which can only reject. On the auto
  route at `1e-4`, errors above 1e-3 fell to one (`liswet8`, a wrong
  reference). On the direct route they fell from 13 to 6. LPs are
  unchanged. `scripts/verify_maros.py` still uses the signed gap.
- [x] **Maros solved only at `1e-4`.** No run at `1e-6` or `1e-8`
  ([benchmarks](benchmarks/README.md#full-automatic-qp-sweep)). Fixed:
  jkopt verifies 137 of 138 at `1e-6` and 135 at `1e-8`
  ([comparison](benchmarks/maros-comparison.md)).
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
