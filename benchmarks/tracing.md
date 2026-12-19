# Where the CPU solvers spend time

Start with the [individual models](results/traces/screen/cases.tsv),
[family profiles](results/traces/screen/families.tsv) or
[solver records](results/traces/screen/trials.tsv).
The [structured controls, warm updates and HiGHS IPM](results/traces/other/cases.tsv)
use the same screening budget. The [first retest](results/traces/focus/cases.tsv)
and the [expanded retest](results/traces/quiet/cases.tsv) each use five
rounds at one second per solve. [Long LP runs](results/traces/long/cases.tsv)
give the methods time to reach later iterations.

## What to optimize first

The [expanded retest](results/traces/quiet/trials.tsv) alternates solver
order over five rounds. The following differences persisted with
nonoverlapping time ranges. Times are median milliseconds. Each paired
objective passed the same checks in every round.

| Model | jkopt | Peer | Where to investigate |
| --- | ---: | ---: | --- |
| LP `greenbeb` | 533.18 | 353.79 | Dual pivot selection took 17.6% and basis solves 15.3%. HiGHS spent 15.2% pricing by column. |
| LP `woodw` | 75.23 | 41.67 | Dual pivots took 32.7% and pricing 15.8%. Inspect repeated row scans and basis updates. |
| LP `stocfor2` | 18.84 | 17.00 | Packed basis updates took 12.9% in the forward solve alone. HiGHS also had smaller residuals or ties on every axis. |
| QP `dual3` | 3.55 | 2.78 | Numerical refactorization took 40.9% and direct setup 15.3%. HiGHS also won on the joint accuracy measure. |
| QP `qbeaconf` | 3.10 | 2.55 | Sparse interior point factorization took 33.8%. The residuals favor different solvers. |
| MILP `assignment-1` through `-3` | 21.58–22.85 | 5.11–5.41 | All have zero cost. jkopt charged 12 or 13 nodes. HiGHS found feasibility at one node. |
| SOCP `chainsing-1000-1` | 66.77 | 53.45 | The conic step took 61.5%. Clarabel finished in 8 iterations and jkopt in 305. |

**LP selection and factorization.** The [five-second trials](results/traces/long/trials.tsv)
change the interpretation of the early samples. On `dfl001` the screen
caught sparse ordering in 52.5% of jkopt samples. Over a full solve,
a NEON matrix multiply kernel led at 36.7%. jkopt took 1.916 s versus
4.219 s for default HiGHS and 1.217 s for HiGHS IPM. The latter also
reduced all three residuals. On `greenbeb` explicit IPM took 176 ms.
Test LP method selection against both peers before optimizing individual
[pivots](../src/pdlp/simplex.rs). Keep `sc105` and `stair` as controls.
Both early losses reversed in both retests.

**QP accuracy.** Measure the number and cost of [refactorizations](../src/pdlp/direct.rs)
on `dual3` separately from [sparse interior point work](../src/pdlp/direct/interior/sparse.rs)
on `qbeaconf`. Preserve the warm MPC path. On LIPMWALK steps 1 and 6
jkopt took 14 and 13 µs against 322 and 383 µs, with no larger residuals.
The timing ranges on `dual1` and `cvxqp3_s` overlap.

**Integer feasibility.** On `neos-3048764-nadi` the lower bound already
agrees with HiGHS's optimum to within 0.000001. In the expanded retest
jkopt still had a feasible incumbent about 3,301 objective units above
that bound after one second. HiGHS proved optimality in 38 ms.
jkopt spent 28.8% of its samples selecting the next simplex step.
Test earlier [incumbent repair](../src/pdlp/milp/jump.rs) against that
same bound and budget. Keep `assignment-0` as a counterexample to
optimizing by sample share alone. Repair took 78.1% of its samples,
but solved the problem before branching in 4.16 ms, faster than HiGHS.

## Coverage on the M1 Pro

The screen covers 958 suite entries with native jkopt profiles after
retrying 11 large models. This counts the HiGHS IPM comparison separately,
as well as repeated models across collections. The two cryptanalysis
entries in MIPLIB are excluded. Of 917 entries in HiGHS-supported
classes, 906 have paired native profiles including retries.
Ten inputs failed the HiGHS reader.
HiGHS initially hit the external wall guard on `stadat3`, `a2864`, `square47`
and `neos-3402454-bohle`. The remaining 41 are SOCPs.
The [30-second process retry](results/traces/retry/trials.tsv) retains
the same 50 ms solve limit. It recovered both missing MILP profiles.
On `square47`, HiGHS spent 26.3% of its samples setting up substitution
opportunities in presolve. The [60-second process retry](results/traces/a2864/cases.tsv)
recovered the `a2864` profile. Matrix transposition led at 37.4% for
jkopt, while unlinking entries in presolve led at 74.6% for HiGHS.
Both missed the solver budget.
A separate live macOS `sample` capture
on `stadat3` found all 814 main-thread observations in HiGHS
`CholeskyFactor::recompute` over one second. This partial capture
cannot establish the time to a solution.

| Screen | Entries | jkopt checked in budget | Peer checked in budget | Faster jkopt / peer on matched answers |
| --- | ---: | ---: | ---: | ---: |
| LP including infeasible probes | 178 | 128 | 120 | 115 / 3 |
| Convex QP | 160 | 133 | 65 | 61 / 4 |
| MILP | 446 | 102 | 47 | 46 / 0 |
| SOCP with Clarabel | 41 | 1 | 1 | 0 / 0 |
| Netlib with HiGHS IPM | 91 | 74 | 68 | 68 / 0 |
| Structured LP and MILP controls | 36 | 35 | 31 | 27 / 3 |
| Warm QP | 6 | 6 | 6 | 6 / 0 |

The 50 ms limit mostly exposes early work on large models. Only one
of 238 included MIPLIB entries passed for both solvers. Thirteen HiGHS
exports across the two screens had fractional integer values under the
strict checker. The audit again flagged jkopt's `supportcase26` bound
against the published reference. On `sambal`, both solvers passed the
residual tests but the objectives differed by more than the tolerance.
None of these discrepancies earns a timing win.

On the first 183 paired LP and QP results, jkopt dominated on 68 and
HiGHS on five. The other 110 traded time against residuals. Several
models that appear slow at 50 ms changed rank at one second.

## How to read a trace

1. Check both statuses, the pass columns and the sample counts. An optimal
   status can still fail the original-unit checks or run over budget.
   A dash means no comparison. On timeouts the profile shows the work
   reached by the deadline, which may be entirely setup.
2. Sort positive `jk_excess_ms` from largest to smallest. It gives the
   difference between median times on shared, checked objectives.
   `jk_over_ref` above one favors the peer. On repeated runs,
   `separated=1` means the observed time ranges did not overlap.
3. Look at `jk_hotspots` and `ref_hotspots` side by side. These are the
   three most frequently sampled functions in each process. The percentage
   is a share of that solver's samples. A busy function is a candidate
   for an experiment. Its share alone cannot tell us how much time a
   different algorithm would save.
4. Check `time_and_residuals` for continuous problems. Dominance requires
   no increase in median elapsed time, primal residual, dual residual or
   gap, and a strict decrease in at least one. For MILP inspect incumbent
   feasibility, objective, bound and search status in the trial table.
   The two solvers count nodes and iterations differently.

Each traced input gets equal weight in its family's hotspot percentages.
The family column `lost_ms` totals the positive differences on paired
timing losses only. The last two columns summarize hotspots specifically
on those losses. `peer_only` separately counts coverage misses. Suite names and case
names together identify a model. Several suites reuse instances.

## Measurement protocol

The screen uses one trial per case and a 50 ms solver limit. The strict
elapsed-time gate includes setup. The timer excludes process startup,
input parsing, point export, independent verification and profiling.
The solver's internal time limit can be checked later than this timer.
Both native workers use one solver thread and binary64 arithmetic. The
machine was an Apple M1 Pro. The screen and first retest overlapped
builds or tests. The expanded retest ran after the Rust checks and
large-model retries. Lean replay was still finishing at the start.
The corpus includes earlier development and evaluation models. Use the
screen to choose retests, with fresh data for future generalization claims.

- jkopt uses the `direct` feature, `new_auto` on LPs and QPs, `new` on
  cones and `solve_milp` on integer models. Class comes from the suite.
  Solver construction, structure selection, failed attempts, fallback
  and the final check are timed.
- HiGHS 1.16.1 uses automatic selection, except for the explicit IPM
  suite. The timer includes passing a parsed model into the configured
  solver and calling `run`. QP regularization is `1e-12`.
  Both readers get the same QPS bytes after the existing numeric RHS
  disambiguation. HiGHS rejects some models, including indicator rows.
- Each warm case first solves the preceding LIPMWALK model. The timed
  step replaces the linear costs and row bounds and solves again. Both
  workers check that this update represents the target model. A profile
  repeats updates back and forth across the pair. The unprofiled timer
  measures only the forward update.
- HiGHS cannot directly solve CBLIB SOCPs. Clarabel 0.11.1 supplies the
  timing and quality comparison, using the existing CBF conversion.
  Only jkopt has native samples on this suite.

The [Apple Silicon sampler](harnesses/trace/sample.c) runs only in
separate replay processes. It polls the main thread's program counter
with a requested 200 µs sleep between observations. Symbol resolution
happens after sampling. The worker's start time and elapsed interval
filter out parsing and output. Short solves repeat to fill a minimum
30 ms window, including teardown and reinitialization between solves.
Counts reflect elapsed samples, including waits. Inlining, timing jitter,
the 100,000-sample buffer and abbreviated generic symbols limit attribution.
A different replay status is recorded separately in `profile_status`.
Full symbol histograms remain under the raw output directory.
On a separate four-second `dual3` replay, one second of macOS
`sample` at 1 ms confirmed the leading functions. It found 342 of
791 jkopt samples in `Factorization::refactor` and 132 of 732 HiGHS
samples in `MatrixBase::mat_vec_seq`.

### Checks and limits

LPs use tolerance `1e-8`, convex QPs and cones use `1e-6`.
The harness reuses [LP and QP residual checks](../scripts/compare_netlib.py)
and [CBF checks](../scripts/compare_cblib.py). LPs with a reference
also require objective agreement to `1e-8`. Rounded QP reference errors
are diagnostic. Every paired timing requires agreement between the
objectives within the class tolerance. Infeasible statuses are recorded
separately from checked optima. These runs do not replay infeasibility rays.

MILPs use `1e-8` gap and feasibility tolerances. The
[reference audit](../scripts/compare_miplib.py) checks bounds, gaps and
published results. The [point checker](../scripts/check_milp.py) requires
exactly integral exported coordinates from both solvers. A numerical
solution within a solver's tolerance may fail this stricter condition.
The reported residuals, solution checks and comparisons are numerical.

Native worker exits include `Exit3` for a HiGHS reader failure and
`WallLimit` for a process that exceeded 10 seconds plus three times
the solve limit and its sampling window. The default uncompressed MPS
and QPS cap is 128 MiB. For larger inputs the runner polls worker RSS
every 100 ms and stops it above 3 GiB. It skips large point checks on
overruns. The [large input retry](results/traces/large/cases.tsv)
keeps the original screening misses visible.

## Reproduce

Use the repository's [input fetch and generation instructions](README.md)
and an unmodified HiGHS checkout at `ae2dc9e` under `references/HiGHS`.
The build uses Apple Silicon macOS, the Xcode command line tools, CMake
and mise. The report uses `rustfilt` and `c++filt`. Python dependencies
are pinned in the runner. The solver library has no profiling dependency.
The initial screen used the worker before adding warm and explicit
IPM modes. The other tables use the extended worker. All runs used
the solver at `f70988d`.

```sh
mise exec cmake@3.31.12 -- sh scripts/build_trace.sh
mise exec -- python3 scripts/generated_allocations.py
mise exec -- uv run --no-project --python 3.12 --with numpy==2.5.5 scripts/generated_paths.py
d=.cache/trace
mise exec -- uv run scripts/trace_solvers.py "$d/screen" --suite netlib generated infeasible convex maros lots allocations timing cblib stress unseen transfer difficult holdout miplib
mise exec -- uv run scripts/trace_solvers.py "$d/other" --suite warm controls ipm
mise exec -- uv run scripts/trace_solvers.py "$d/focus" --suite netlib maros controls warm cblib holdout \
  --name sc105 stair stocfor2 bnl2 woodw greenbeb dual1 dual3 qbeaconf cvxqp3_s assignment-1 lipmwalk1 lipmwalk6 sambal neos-3048764-nadi \
  --rounds 5 --limit 1 --window 0.12
mise exec -- uv run scripts/trace_solvers.py "$d/large" --suite stress miplib --max-mib 1536 \
  --name L1_sixm250obs a2864 s100 neos-5114902-kasavu neos-3402454-bohle roi5alpha10n8 supportcase19 square47 neos-2075418-temuka square41 s250r10
mise exec -- uv run scripts/trace_solvers.py "$d/quiet" --suite netlib maros controls warm cblib holdout \
  --name sc105 stair stocfor2 bnl2 woodw greenbeb dual1 dual3 qbeaconf cvxqp3_s assignment-0 assignment-1 assignment-2 assignment-3 lipmwalk1 lipmwalk6 sambal chainsing-1000-1 neos-3048764-nadi \
  --rounds 5 --limit 1 --window 0.12
mise exec -- uv run scripts/trace_solvers.py "$d/long" --suite ipm netlib --name dfl001 greenbeb --limit 5 --window 0.12
mise exec -- uv run scripts/trace_solvers.py "$d/retry" --suite maros stress miplib \
  --name stadat3 a2864 neos-3402454-bohle square47 --wall 30 --max-mib 1536
mise exec -- uv run scripts/trace_solvers.py "$d/a2864" --suite stress --name a2864 --wall 60 --max-mib 1536
for run in screen other focus large quiet long retry a2864; do
  mise exec -- python3 scripts/report_traces.py "$d/$run" "$d/tables/$run"
done
```

To cross-check the native sampler against the system profiler, start
a standalone worker with repeated solves. Run each command from the
repository root on macOS.

```sh
d=.cache/trace
cp .cache/benchmarks/maros/dual3.qps "$d/dual3.mps"
for solver in jkopt highs-run; do
  "$d/bin/$solver" qp "$d/dual3.mps" 1 1e-6 4 /dev/null &
  pid=$!
  sleep 0.1
  /usr/bin/sample "$pid" 1 1 -file "$d/$solver.sample"
  wait "$pid"
  sed -n '/Sort by top of stack/,+3p' "$d/$solver.sample" | rustfilt | c++filt
done
```

For a single problem pass `--suite netlib --name woodw` with a fresh
output directory. Rerunning the same command resumes completed records.
The runner checks worker hashes and budgets before resuming. Use a new
directory after changing the implementation, scripts or input manifests.
