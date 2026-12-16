# Held-out MIPLIB evaluation

The initial evaluation used 60 previously unseen models. Several
subsequently guided development, so later replays measure regressions.
See the [MILP scorecard](../PROBLEMS.md#milp-scorecard) for progress.
The selection and rules below describe the original experiment.

## Selection

[`select_holdout.py`](../scripts/select_holdout.py) starts from the
756 models of the pinned MIPLIB 2017 [easy list](https://miplib.zib.de/downloads/easy-v20.test).
"Easy" means a solver in MIPLIB's study proved optimality within an hour.
It drops every model named in any tracked file of this repository,
which covers the benchmark manifest, the stress manifest and every
report. 489 models remain with a reference in the
[version 38 solu file](https://miplib.zib.de/downloads/miplib2017-v38.solu).
They are ordered by a salted SHA-256 of their names and taken in that
order while the compressed file is at most 1 MiB. The first 60 form
[`holdout.tsv`](holdout.tsv): 56 with known optima and 4 infeasible.
No solver result influenced the choice.

## Rules

- Do not tune on these models. Report sweeps, never per-model fixes.
  Diagnosing a crash or a wrong answer is fine. The fix must be general
  and its evidence must come from other models.
- Every sweep runs jkopt, HiGHS and SCIP in rotating order, one thread
  each, with the same tolerance of 1e-8.
- Report all solvers, all models and both 10 s and 60 s budgets.

## Reproduction

```sh
SSL_CERT_FILE=/opt/homebrew/etc/openssl@3/cert.pem uv run scripts/select_holdout.py --restore benchmarks/holdout.tsv
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/compare_miplib.py target/release/jkopt --manifest benchmarks/holdout.tsv \
  --solvers highs scip --seconds 10 --wall 40 > .cache/runs/holdout-10s.tsv
python3 scripts/report_miplib.py .cache/runs/holdout-10s.tsv --manifest benchmarks/holdout.tsv
```

## Results at 10 seconds

The [baseline sweep](results/holdout-10s-m1-pro.tsv) ran jkopt at
`d5e849b` (`threads,direct,wgpu`), HiGHS 1.16.1 and SCIP 10.0
(PySCIPOpt 6.3.0) once per model on an M1 Pro. Background builds
limited to two jobs ran during part of the sweep.

| Metric | jkopt | HiGHS | SCIP |
| --- | ---: | ---: | ---: |
| Accepted proofs | 7 | 10 | 11 |
| Checked feasible points | 28 | 36 | 33 |
| Shifted time (1 s shift) | 7.73 s | 6.89 s | 6.86 s |
| Median peak RSS | 22.5 MiB | 153.3 MiB | 179.7 MiB |
| Numerical stops | 7 | 0 | 0 |
| Inputs it could not run | 7 | 7 | 0 |

Where both returned a checked point, HiGHS had the better objective
on 17 models and tied on 8. jkopt won none. Against SCIP, jkopt won
7, SCIP won 11 and 7 tied. Six of jkopt's unrunnable inputs use MPS
`INDICATORS` sections, which HiGHS cannot read either. The seventh,
`ta1-UUM`, has a free integer column.

## Results at 60 seconds

The [baseline sweep](results/holdout-60s-m1-pro.tsv) used the same
builds once per model. Agent builds and tests shared the machine for the
whole run, so the times carry that load.

| Metric | jkopt | HiGHS | SCIP |
| --- | ---: | ---: | ---: |
| Accepted proofs | 10 | 23 | 16 |
| Checked feasible points | 29 | 41 | 41 |
| Shifted time (1 s shift) | 37.0 s | 25.2 s | 28.2 s |
| Median peak RSS | 22.2 MiB | 200.2 MiB | 233.6 MiB |

From 10 to 60 seconds HiGHS gained 13 proofs, SCIP 5 and jkopt 3.
Where both returned a point, HiGHS had the better objective 19 times
and jkopt never. SCIP won 17 and jkopt 2. At 60 s SCIP's bound on
`neos-3083784-nive` also excluded the reference, and HiGHS's proof on
`noswot` hit the same reference rounding as SCIP's.

## Audit flags

Three audit flags at 10 s concern the references or the checker:

- SCIP proved −41 on `noswot`. The published optimum is −41.00000885,
  which comes from a point with a small violation. The strict audit
  rejects the proof.
- On `australia-abs-cta`, HiGHS and SCIP independently report a
  bound of 106.9047, above the published 106.0589. The reference is
  probably wrong for this file.
- The point checker reads models through HiGHS. It cannot read
  `neos-3734794-moppy`, so the jkopt point there is unchecked. That
  run ended in a numerical stop and was not accepted anyway.

## December 15 follow-up

We froze jkopt at `03f96a3` for the [10 s](results/branch-holdout-10s.tsv)
and [60 s](results/branch-holdout-60s.tsv) comparisons. Both runs used
the `direct` release build on the M1 Pro, HiGHS 1.16.1 and SCIP 10.0
via PySCIPOpt 6.3.0. The solve limits exclude reading the input. The
process limits were 40 s and 90 s. Other local builds, tests and
single-threaded comparisons shared the machine. These measurements
predate the [child retry](conflict-cuts.md#recovering-a-failed-child-relaxation)
and subsequent changes to numerical checks.

| Budget | Solver | Accepted proofs | Points passing audit | Finite bounds passing audit | Shifted time | Median peak RSS |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| 10 s | jkopt | 8 | 31 | 56 | 7.38 s | 26.5 MiB |
| 10 s | HiGHS | 10 | 36 | 47 | 6.88 s | 135.9 MiB |
| 10 s | SCIP | 12 | 34 | 46 | 6.84 s | 179.4 MiB |
| 60 s | jkopt | 11 | 33 | 55 | 33.94 s | 32.7 MiB |
| 60 s | HiGHS | 23 | 41 | 48 | 25.00 s | 176.5 MiB |
| 60 s | SCIP | 17 | 41 | 51 | 27.94 s | 229.9 MiB |

Unaccepted proofs pay the full budget with a one-second shift. The
harness checks all reported objectives and bounds against the references.
It independently reads and checks jkopt's exported points. HiGHS and
SCIP provide reported primal costs. SCIP hit the outer 90 s limit once,
so its 60 s memory median covers 59 processes.

At 60 s, HiGHS returned a better objective on 19 of 29 shared points
and tied on 10. It had a stronger bound on 29 of 47 shared bounds.
jkopt had one stronger bound and 17 ties. On 29 shared points with
SCIP, jkopt won twice, SCIP won 17 times and 10 tied. The two
numerical stops for jkopt were `neos-3699377-maori` and
`neos-5075914-elvire`. The broad benchmark still favors the other
solvers on proof count and feasible point coverage.

Among the much smaller sets where both solvers proved the answer,
the median of reference solve time divided by jkopt solve time
favored jkopt. At 10 s it was 6.44× against HiGHS (7 pairs) and
5.88× against SCIP (7 pairs). At 60 s it was 1.51× against HiGHS
(11 pairs) and 3.85× against SCIP (9 pairs). None of the shared
proofs reached 100× against HiGHS at either budget. These ratios
exclude every case where only one solver finished.

At 10 s, jkopt had the better objective on 1 of 26 shared points
against HiGHS and 7 of 26 against SCIP. HiGHS won 15 and SCIP 11.
The only jkopt numerical stop was `neos-5075914-elvire`.

### Audit details

Both sweeps excluded results on `australia-abs-cta` for HiGHS and
SCIP and on `noswot` for SCIP. At 60 s the audit also excluded
HiGHS on `noswot` and SCIP on `neos-3083784-nive`. In each case the
reported bound excluded the published reference.

Two jkopt points were excluded at both budgets. For diagnosis we
reran the frozen executable for 60 s, saving its exports. Each replay
matched the reported objective and reproduced the original failure.
The [revised checker](../scripts/check_milp.py) at `d3219c7` independently
verified the replayed points using rational products and sums of the
parsed binary64 values. These rechecks leave the scores above unchanged.

- On `neos-3734794-moppy` the reader rejected 352 coefficients of
  magnitude `1e18`. Allowing large finite entries in the checker yielded
  objective 9,278,197,000 and zero violation.
- On `neos-3703351-marne` the old checker rounded individual products
  before summing. It reported a violation of `1.269e-8` at objective
  672,648.7598425129. The rational maximum was
  `19206115 / 2251799813685248 ≈ 8.529e-9` on row `R2018`, within
  the original tolerance.

For a saved export, the following command checks feasibility, integrality
and the expected objective. Omit `--objective` to compute the cost alone
alongside feasibility and integrality. The optional check concerns the
point. A time-limited point still needs a separate bound to prove optimality.

```sh
uv run scripts/check_milp.py --point model.mps solution.tsv --objective=123.5
```

To reproduce the frozen run, use the solver and comparison scripts at
`03f96a3` with the earlier manifest and the current reporting script. Set `after` to
the frozen executable.
The report exits nonzero when it lists flagged results. Only temporary
directory prefixes in checker messages were removed from the tables.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for s in 10 60; do
    uv run scripts/compare_miplib.py "$after" --manifest benchmarks/holdout.tsv \
      --solvers highs scip --seconds "$s" --wall "$((s+30))" > ".cache/held-$s.tsv"
done
```

## Failed root replay

The [targeted replay](results/failed-root.tsv) compares the release CLI
at `5d252d1` and `ced27f0`, both built with `direct`. The two cases
came from the numerical stops above. They now serve as regressions.
Each build ran once with one solver thread at tolerance `1e-8`.
Other builds ran on the machine during the comparison, so node counts
at the deadline do not measure a speedup.

On `neos-5075914-elvire` the baseline stopped with a numerical error
after two nodes at bound zero. Retrying without simplex scaling reached
the 10-second limit with a lower bound of 277.406 after 250 nodes.
The reference optimum is 323.839. On `neos-3699377-maori` both builds
reached the 60-second limit with a lower bound of 135,877.224265.
Neither model yielded a feasible integer point in these runs.

The [four-variable regression](../tests/milp.rs) has a unique feasible
point. The retry proves its objective of one and respects both the node
and iteration limits. The [scale sweep](../scripts/milp_stability.py)
checked 400 binary models at five scales against enumeration. All 2,000
objectives and returned points passed.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 10 --names neos-5075914-elvire
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 60 --names neos-3699377-maori
python3 scripts/milp_stability.py "$after" --seeds 400
```

## Root retry on all 60 models

The [10-second replay](results/root-retry-holdout-10s.tsv) of the CPU
release build with `direct` at `ced27f0` had no numerical stops and no
audit failures. It proved six optima and two infeasibilities. The
remaining 52 models reached the time limit. Across all 60 models, 33
had checked feasible points and 58 had finite bounds. The earlier
December 15 run had eight proofs, 31 points and 56 finite bounds.
Several changes separate those builds, including the child retry.
The runs do not isolate the effect of the root retry.

Each solver used one thread and a 40-second process limit. Two models
ran concurrently while Rust and Lean checks shared the host. The
replay called `compare` with an empty reference solver list. The
following command repeats the checks sequentially.

```sh
uv run scripts/compare_miplib.py "$after" --jkopt-only \
  --manifest benchmarks/holdout.tsv --seconds 10
```

## Root recovery at 60 seconds

The [60-second replay](results/root-retry-holdout-60s.tsv) used
`ea0fa1a`, before milestones 23–29. All 60 models passed the audit.
There were no numerical stops. Eight optima and two infeasibilities
closed, and 50 solves reached the deadline. The search returned 37
checked points and 58 finite bounds. The earlier [December 15 comparison](results/branch-holdout-60s.tsv)
had two numerical stops, 11 accepted proofs, 35 points and 57 bounds.

The two new points were on `neos-585192` and `neos-3699377-maori`.
On the latter the first point arrived at 59.45 s, with 42.2% remaining
gap. On `neos-5075914-elvire` the bound reached 281.617 without a
point. The earlier proof on `neos-2626858-aoos` took 79,143 nodes.
Here it was still searching after 193,641 nodes.

Two processes split the manifest at row 30. Each used one thread,
a 90 s process limit and a release CPU build with `direct`. Other
tests and builds shared the host. The evidence concerns solver
statuses and exported results under these limits. The runs cannot
isolate the impact of any single change on speed.

```sh
uv run scripts/compare_miplib.py "$after" --jkopt-only \
  --manifest benchmarks/holdout.tsv --seconds 60
```

## Bounded remainders

On [neos-2626858-aoos](results/aoos-remainder.tsv), `57a07d7`
timed out after 292,533 nodes in 60 s. With tighter integer rows,
`4b47895` proved infeasibility after 36,721 nodes in 10.17 s.
This model motivated the change, so the replay measures a regression
fix. It gives no independent estimate of generalization.

The [10 s sweep](results/remainder-holdout-10s.tsv) stopped at 36,519
nodes on that model. Across all 60 instances the same eight proofs,
33 points and 58 finite bounds as in the [earlier sweep](results/root-retry-holdout-10s.tsv)
were present, with no numerical stops or failed audits. Two single-thread
processes split the manifest at row 30, sharing the host with builds
and tests. Both release builds used `direct`.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 60 --names neos-2626858-aoos
uv run scripts/compare_miplib.py "$after" --jkopt-only \
  --manifest benchmarks/holdout.tsv --seconds 10
```

## Disjoint packing proof

At `8e3b089`, the [10 s replay](results/disjoint-holdout-10s.tsv)
returned seven optima, two infeasibility proofs and 51 time limits.
All 60 audits passed. The [preceding run](results/remainder-holdout-10s.tsv)
had the same 33 models with points and 58 with finite bounds.
Only `neos-1445743` changed status, reaching Optimal in 5.91 s.
It was already a development case at this point.

Of the 33 shared incumbents, two improved, two worsened and 29 tied.
Of the 58 shared bounds, four improved, four worsened and 50 tied.
The comparison treats differences below one part per million of
the larger absolute value or one, whichever is greater, as ties.
The two processes again split the manifest at row 30 on a shared host.

## Bundle cover replay

At `bce5994`, the [10 s comparison](results/bundle-holdout-10s.tsv)
gave jkopt 12 accepted proofs, 36 checked points and 58 finite bounds.
All 60 jkopt audits passed. Compared with the [disjoint packing
run](results/disjoint-holdout-10s.tsv), the three additional points
were all optimal. The models were `acc-tight2`, `neos-5125849-lopori`
and `neos-555424`. All three guided development. The manifest retains
the original development flags for reproducibility. This set now
measures regressions.

HiGHS 1.16.1 produced 10 accepted proofs, 36 usable points and 47
usable bounds. It could not read seven inputs and again returned a
bound excluding the reference on `australia-abs-cta`. The report
excludes that result. Of 29 comparable objectives HiGHS won 14,
jkopt won four and 11 tied. Of 47 comparable bounds HiGHS won 23,
jkopt won eight and 16 tied. The checker independently verifies
exported jkopt points. For HiGHS it checks the reported cost and
bound against the reference.

Two single-threaded processes split the manifest at row 30 while
builds and tests ran on the same host. Each process alternated solver
order. The report exits nonzero for the flagged HiGHS result.

```sh
uv run scripts/compare_miplib.py "$after" --manifest benchmarks/holdout.tsv \
  --seconds 10 > sweep.tsv
python3 scripts/report_miplib.py sweep.tsv --manifest benchmarks/holdout.tsv
```

## Periodic search replay

At `ecf803d` the [10 s replay](results/periodic-holdout-10s.tsv)
produced 11 optima, three infeasibility proofs and 46 time limits.
All 60 audits passed. Against the [bundle cover replay](results/bundle-holdout-10s.tsv),
the two additional proofs were `prod1` in 23 ms and
`neos-2626858-aoos` in 6.82 s. Both guided development. The latter
proof replaced a finite bound at timeout, accounting for the change
from 58 to 57 finite bounds.

Both builds found points on the same 36 models. Five objectives
improved, 30 tied and one worsened (`australia-abs-cta`).
On the 57 shared bounds five improved, 48 tied and four worsened.
The comparison uses the same one-part-per-million tolerance as the
disjoint packing replay. Two single-threaded processes split the
manifest at row 30, sharing the machine with builds and tests.

## Balanced league replay

The [10 s replay](results/balanced-holdout-10s.tsv) at `15acd76`
returned 13 optima, two infeasibility proofs and 45 time limits.
All 60 jkopt audits passed. Several models have guided solver changes
since the initial holdout. These results track progress on the same
models. Two single-threaded processes split the manifest at row 30,
sharing the host with builds and tests.

| Result | jkopt | HiGHS 1.16.1 |
| --- | ---: | ---: |
| Accepted proofs | 15 | 10 |
| Checked points | 36 | 35 |
| Finite bounds on audited results | 58 | 47 |
| Better objective among 29 pairs | 7 | 9 |
| Stronger bound among 47 pairs | 9 | 20 |
| Smaller gap among 29 pairs | 12 | 8 |

HiGHS had seven input errors. Its bound on `australia-abs-cta`
excluded the reference. The report flags that result and excludes
it from paired comparisons.

Against the [periodic search replay](results/periodic-holdout-10s.tsv),
`pw-myciel4` and `neos-503737` gained optimality proofs and better
incumbents. On `neos-2626858-aoos` the time limit interrupted the
proof at 20,403 nodes. Both builds found points on the same 36
models. One objective worsened on `neos-480878` and the other 33
tied. Six of 57 shared bounds improved, six worsened and 45 tied.

A [longer run](results/balanced-aoos.tsv) of `neos-2626858-aoos`
completed the proof in 23,157 nodes and 13.96 s. A
[9,000-node comparison](results/balanced-matched.tsv) of `neos-480878`
reversed the objective result, from 493.201 to 492.795, with a
slightly weaker bound (481.441 to 481.439). Matching the node limit
still leaves different wall times for the root heuristics.

```sh
uv run scripts/compare_miplib_root.py "$before" "$after" \
  --manifest benchmarks/holdout.tsv --seconds 35 --nodes 9000 \
  --iterations 10000000 --names neos-480878
```

## Quota replay

The [ten-second replay](results/quota-design-holdout-10s.tsv) ran
one comparison at a time on a shared host. These 60 models now
measure regressions because several guided development. This run
compares two solvers at one budget. All jkopt audits passed, with
15 optima, three infeasibility proofs and 42 time limits. HiGHS had
seven input errors and a bound that excluded the reference on
`australia-abs-cta`. The report excludes that result from comparisons.

| Measure | jkopt | HiGHS 1.16.1 |
| --- | ---: | ---: |
| Accepted proofs | 18 | 10 |
| Checked points | 37 | 36 |
| Finite bounds on audited results | 57 | 47 |
| Better objective among 29 pairs | 8 | 8 |
| Stronger bound among 47 pairs | 9 | 20 |
| Smaller gap among 29 pairs | 13 | 8 |

Compared with the balanced league replay, jkopt gained optimality
proofs on `pigeon-08` and `neos-738098`. It also finished the
infeasibility proof on `neos-2626858-aoos` in 23,157 nodes (6.58 s),
which replaced a finite bound at timeout. Three of 36 shared
objectives improved, 31 tied and two worsened (`ab69-40-100` and
`neos-480878`). Nine of 57 shared bounds improved, 47 tied and one
worsened (`umts`). Time limits allow different amounts of search.

```sh
uv run scripts/compare_miplib.py "$after" --manifest benchmarks/holdout.tsv \
  --seconds 10 > replay.tsv
python3 scripts/report_miplib.py replay.tsv --manifest benchmarks/holdout.tsv
```

## Job shop replay

The [ten-second replay](results/job-shop-holdout-10s.tsv) used the
release build with `direct` at `7fbac2e`. It predates the last two
project scheduling changes. Comparisons ran sequentially on a shared
host while builds and tests ran. The models now measure regressions
because several guided development.

| Measure | jkopt | HiGHS 1.16.1 |
| --- | ---: | ---: |
| Accepted proofs | 22 | 10 |
| Checked points | 41 | 36 |
| Finite bounds on audited results | 57 | 47 |
| Better objective among 29 pairs | 9 | 7 |
| Stronger bound among 47 pairs | 9 | 19 |
| Smaller gap among 29 pairs | 14 | 7 |

All jkopt audits passed. The solver proved 19 optima and three
infeasibilities and reached the time limit on 38 models. HiGHS could
not read seven inputs. The report excluded its result on
`australia-abs-cta` because its bound excluded the reference.

Against the quota replay, jkopt gained four indicator proofs and
four additional checked points. On 37 shared objectives, three
improved and 34 tied. Of 57 shared bounds, seven improved, 48 tied
and two worsened (`mspsphard03i` and `nu120-pr12`). The subsequent
[completion search](results/project-events-1s.tsv) closed the gap
on `mspsphard03i`. Timing and search depth can vary across runs.

## Project replay

The [ten-second replay](results/project-holdout-10s.tsv) used the
`direct` release build at `d56b4c9`. Other builds and tests shared
the host. All 60 jkopt results passed the audit. The solver proved
21 optima and three infeasibilities. The other 36 hit the time limit.
The two additional proofs since the job shop replay were on
`mspsphard03i` and `mrcpspj30-53-3i`. Both previously had feasible
points. The set of models with a feasible point stayed the same.

| Measure | jkopt | HiGHS 1.16.1 |
| --- | ---: | ---: |
| Accepted proofs on all 60 | 24 | 10 |
| Feasible objectives passing audit | 41 | 36 |
| Finite bounds passing audit | 57 | 47 |
| Proofs on 52 shared inputs | 18 | 10 |
| Feasible objectives on 52 shared inputs | 33 | 36 |
| Better objective among 29 pairs | 9 | 7 |
| Stronger bound among 47 pairs | 9 | 19 |
| Smaller gap among 29 pairs | 14 | 7 |
| Median peak RSS across 60 inputs | 24.5 MiB | 137.2 MiB |

The shared subset excludes seven inputs HiGHS could not read and
`australia-abs-cta`, where its bound excluded the reference. The harness
independently checked jkopt's exported points. It audited reported
HiGHS objectives against the references. These comparisons predate
the dispatch heuristic. Models in the replay guided development.
