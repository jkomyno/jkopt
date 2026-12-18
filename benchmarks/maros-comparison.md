# Maros–Mészáros at tight tolerances

For the five-round, 0.5-second comparison against PIQP 0.8.2 and
Gurobi 14, see [the later Maros sweep](pareto.md#full-comparison-at-584e196).

The ten-second runs on this page used the earlier signed gap. The [follow-up review](solver-review.md) uses absolute price terms and checks projected points.

This page compares jkopt's `auto` method with four open-source QP solvers on all 138
Maros–Mészáros problems at `1e-6` and `1e-8`. Before this run, jkopt had only been
measured at `1e-4` and against no other QP solver (see "Maros–Mészáros quadratic
programs" in [README.md](README.md)).

## Result

Every count below is an independently verified solve. The solver must report success
within 10 s, and the returned point must pass the same KKT check in original units.

| Tolerance | Solver | Verified (round 1, round 2) | SGM10 time, median of rounds |
| --- | --- | --- | --- |
| `1e-6` | jkopt `auto` | 137, 137 | 0.335 s |
| `1e-6` | PIQP | 126, 126 | 0.706 s |
| `1e-6` | Clarabel | 125, 125 | 0.874 s |
| `1e-6` | ProxQP | 85, 85 | 3.695 s |
| `1e-6` | OSQP | 56, 56 | 5.169 s |
| `1e-8` | jkopt `auto` | 135, 135 | 0.405 s |
| `1e-8` | Clarabel | 117, 117 | 1.324 s |
| `1e-8` | PIQP | 116, 116 | 1.259 s |
| `1e-8` | ProxQP | 84, 83 | 3.751 s |
| `1e-8` | OSQP | 46, 46 | 5.936 s |

SGM10 is the shifted geometric mean of seconds with a 10 s shift. A failed or late
solve costs the full 10 s. qpbenchmark uses the same shift and charges the time limit
when a solver returns no solution ([report.py](https://github.com/qpsolvers/qpbenchmark/blob/cf108a94fe9d3f8e8094d79fd29196f6255bd1b3/qpbenchmark/report.py)).

jkopt's lead comes from the number of problems it solves. On problems that both
solve, it is slower than PIQP and level with Clarabel. The next table uses the problems
that both jkopt and the other solver verified in both rounds, with each problem's
median time:

| Tolerance | Pair | Problems | SGM10 jkopt | SGM10 other | jkopt faster on |
| --- | --- | --- | --- | --- | --- |
| `1e-6` | jkopt, PIQP | 125 | 0.128 s | 0.087 s | 28 |
| `1e-6` | jkopt, Clarabel | 124 | 0.223 s | 0.206 s | 54 |
| `1e-6` | jkopt, ProxQP | 85 | 0.026 s | 0.815 s | 61 |
| `1e-6` | jkopt, OSQP | 56 | 0.046 s | 0.119 s | 40 |
| `1e-8` | jkopt, PIQP | 115 | 0.121 s | 0.097 s | 19 |
| `1e-8` | jkopt, Clarabel | 115 | 0.221 s | 0.226 s | 53 |
| `1e-8` | jkopt, ProxQP | 83 | 0.071 s | 0.729 s | 58 |
| `1e-8` | jkopt, OSQP | 46 | 0.040 s | 0.118 s | 34 |

PIQP is faster than jkopt on most problems that both solve. Clarabel is about even.
On the 51 problems that all five solvers verified at `1e-6`, the SGM10 times were
0.0106 s for PIQP, 0.0139 s for Clarabel, 0.0212 s for jkopt, 0.0332 s for OSQP and
0.555 s for ProxQP. On the 42 such problems at `1e-8` they were 0.0099 s, 0.0158 s,
0.0134 s, 0.0307 s and 0.278 s.

### jkopt alone

The Rust harness sweep, checked by the independent verifier, gives the same counts.
One run per tolerance:

| Tolerance | Harness `Optimal` | Verifier passes | Both | Harness SGM10 solve time |
| --- | --- | --- | --- | --- |
| `1e-6` | 137/138 | 137/138 | 137 | 0.314 s |
| `1e-8` | 135/138 | 135/138 | 135 | 0.394 s |

The harness mean excludes setup. The comparison above includes it, so its means are
slightly higher. Among verified points, the largest normalized primal residual, dual
residual and gap were `9.25e-7`, `8.06e-7` and `9.91e-7` at `1e-6`, and
`8.05e-9`, `9.72e-9` and `9.59e-9` at `1e-8`.

### jkopt failures for follow-up

All of them reach the 10 s limit without meeting the tolerance. Residuals are from the
independent check, in the order primal, dual, gap. Ranges cover the sweep and both
comparison rounds.

| Problem | Tolerance | Primal | Dual | Gap | Failing residual | Other solvers that verified it |
| --- | --- | --- | --- | --- | --- | --- |
| `qpilotno` | `1e-6` | 2.7e-6 to 5.0e-6 | 1.6e-6 | 6.8e-4 | all three, gap worst | Clarabel, PIQP |
| `qpilotno` | `1e-8` | 2.9e-6 to 3.3e-6 | 1.6e-6 | 6.8e-4 | all three, gap worst | Clarabel |
| `qscfxm3` | `1e-8` | 9.0e-6 to 1.4e-5 | 3.1e-9 to 4.4e-9 | 2.4e-7 to 3.3e-7 | primal, gap | Clarabel, PIQP, ProxQP in round 1 |
| `cvxqp3_l` | `1e-8` | 4.0e-8 to 6.6e-8 | 0 | 1.3e-7 to 2.1e-7 | primal, gap | none |

On `cvxqp3_l`, Clarabel stopped with `AlmostSolved` at a point that passes the check
at `1e-8`.

`qpilotno` is stuck near a gap of `6.8e-4` at both tolerances. At `1e-4` it passed
in 0.13 s with a gap of `1.05e-5` ([earlier sweep](results/maros-auto-m1-pro.tsv)), so
the stall sits between `1e-4` and `1e-6`.

## Why the other solvers fail

Round 1 at `1e-8`, by cause:

| Solver | Did not report success | Reported success, failed the check | Killed or past the limit |
| --- | --- | --- | --- |
| Clarabel | 16 `AlmostSolved`, 1 `MaxTime`, 1 primal infeasible | 2 primal, 1 dual | 0 |
| PIQP | 13 iteration limit, 1 primal infeasible | 2 gap, 2 dual | 4 killed |
| ProxQP | 12 primal infeasible, 2 iteration limit | 1 dual | 39 killed |
| OSQP | 74 iteration limit, 8 time limit, 2 inaccurate, 5 infeasible | 3 | 0 |

Seven of Clarabel's 16 `AlmostSolved` points pass the check: `cvxqp2_l`, `cvxqp3_l`,
`laser`, `qbeaconf`, `qcapri`, `qisrael` and `qscagr25`. Their objectives lie between
`1.6e5` and `2.0e8`, so an absolute gap of `1e-8` is a relative gap between `5e-17`
and `6e-14`. They still count as failures, because every solver must report success.
OSQP keeps its default limit of 4000 iterations, as qpbenchmark does. ProxQP and OSQP
report `huestis` primal infeasible. Its constraint coefficients go down to `2e-21`.

## Method

- **Problems.** All 138 QPS files pinned in [`maros.tsv`](maros.tsv), with digests
  checked before each read.
- **Threads.** One per solver. The script sets `OMP_NUM_THREADS`,
  `OPENBLAS_NUM_THREADS`, `VECLIB_MAXIMUM_THREADS` and `RAYON_NUM_THREADS` to 1,
  Clarabel's `max_threads` and PIQP's `num_threads` to 1. jkopt is built without
  the `threads` feature.
- **Limit.** 10 s per solve. Clarabel and OSQP get it as `time_limit`. PIQP and
  ProxQP have no time limit, so their process is killed 1 s after the limit. jkopt
  enforces the limit itself.
- **Timing.** jkopt's time starts before `Solver::new_auto` and covers setup and solve.
  The Python solvers' time covers solver construction, setup and solve through the
  bindings. Reading the QPS file and building the matrices are outside the timer for
  all of them. A result later than 10 s fails.
- **Order.** Each problem runs all five solvers before the next problem. The starting
  solver rotates by one with each problem and each round.
- **Isolation.** jkopt runs in a fresh harness process per problem. Each Python solver
  has its own worker process, restarted after a kill or crash.
- **Check.** HiGHS reads the QPS file. The script maps each solver's duals to jkopt's
  row convention and calls `measure` from
  [`compare_netlib.py`](../scripts/compare_netlib.py) with the Hessian product from
  [`verify_maros.py`](../scripts/verify_maros.py). This is the verifier's check. The
  primal residual is the 2-norm of the bound violations of `Ax` and `x` over
  `1 + ‖b‖`. The dual residual is the 2-norm of the prices that point at an infinite
  bound over `1 + max(‖c‖, ‖Qx‖, ‖Aᵀy‖)`. The gap is relative to
  `1 + |primal objective| + |dual objective|`. All three must be at or below the
  tolerance.

### Solver settings

The settings follow qpbenchmark's `high_accuracy` convention, with the tolerance
ε in place of `1e-9`. That convention sets absolute tolerances and zeroes the relative
ones ([test_set.py](https://github.com/qpsolvers/qpbenchmark/blob/cf108a94fe9d3f8e8094d79fd29196f6255bd1b3/qpbenchmark/test_set.py),
[solver_settings.py](https://github.com/qpsolvers/qpbenchmark/blob/cf108a94fe9d3f8e8094d79fd29196f6255bd1b3/qpbenchmark/solver_settings.py)).

| Solver | Settings |
| --- | --- |
| Clarabel | `tol_feas = tol_gap_abs = ε`, `tol_gap_rel = 0` |
| PIQP | `eps_abs = eps_duality_gap_abs = ε`, `eps_rel = eps_duality_gap_rel = 0`, `check_duality_gap = True` |
| ProxQP (sparse) | `eps_abs = eps_duality_gap_abs = ε`, `eps_rel = eps_duality_gap_rel = 0`, `check_duality_gap = True` |
| OSQP | `eps_abs = ε`, `eps_rel = 0` |
| jkopt | `--method auto --tolerance ε` |

Everything else keeps its default.

This run differs from qpbenchmark in four ways. The tolerances are `1e-6` and
`1e-8` instead of `1e-9`. The time limit is 10 s instead of the 1000 s that
[the Maros test set](https://github.com/qpsolvers/maros_meszaros_qpbenchmark/blob/afa738d9a66aca7f5ae223034c72f2e9c6866aff/maros_meszaros.py)
uses. The acceptance check is jkopt's relative one, not qpbenchmark's absolute
infinity norms. And every solver gets a time limit or a kill, where qpbenchmark gives
one only to solvers that accept it.

### Sensitivity to relative tolerances

jkopt stops on the same relative measures that the check uses. The others stop on
absolute measures in their own scaling. `--relative` also sets each relative tolerance
to ε. One round each:

| Tolerance | Solver | Verified, absolute (round 1) | Verified, relative | Either | SGM10, relative |
| --- | --- | --- | --- | --- | --- |
| `1e-6` | PIQP | 126 | 116 | 131 | 1.285 s |
| `1e-6` | Clarabel | 125 | 117 | 127 | 1.310 s |
| `1e-6` | ProxQP | 85 | 73 | 87 | 4.271 s |
| `1e-6` | OSQP | 56 | 47 | 59 | 5.912 s |
| `1e-8` | PIQP | 116 | 119 | 128 | 1.106 s |
| `1e-8` | Clarabel | 117 | 115 | 124 | 1.434 s |
| `1e-8` | ProxQP | 84 | 75 | 87 | 4.165 s |
| `1e-8` | OSQP | 46 | 48 | 55 | 5.764 s |

Relative stopping trades the failures to converge for points that the check rejects,
mostly on the gap. Neither setting closes the count gap. The "Either" column counts a
problem solved under at least one of the two settings, which no single run achieves.

## Fix to the verifier

HiGHS drops constraint coefficients with magnitude at most its `small_matrix_value`
(`1e-9`) while reading. That removed 594 entries from `hues-mod` and `huestis` and
2527 from `ksip`. The verifier then checked jkopt's points against a different
problem. On `huestis` the dual residual came out as `6.35e-6` while jkopt reported
`9.85e-8` at `1e-6`. [`verify_maros.py`](../scripts/verify_maros.py) now rebuilds the
matrix from the `COLUMNS` section when HiGHS's count differs from the manifest. It
fails if any HiGHS entry differs or if HiGHS dropped an entry above its threshold.
Before the fix the verifier passed 135 points at `1e-6` and 133 at `1e-8`. After it,
137 and 135, and its residuals for these three problems match jkopt's own. The
comparison script uses the same reader, so every solver gets the full matrix.

## Caveats

- One machine and two rounds, one round for the relative settings. Verified counts
  did not change between rounds except ProxQP at `1e-8`. Per-round SGM10 values
  differ by under 3%.
- Other agents compiled Rust with two jobs on the same machine during the runs.
- Python solver times include binding overhead such as copying matrices into the
  solver. qpbenchmark notes the same limitation.
- A 10 s limit favors fast solvers and is far below qpbenchmark's. ProxQP fails
  mostly by timeout here. The Maros test set
  [lists ProxQP timeouts](https://github.com/qpsolvers/maros_meszaros_qpbenchmark/blob/afa738d9a66aca7f5ae223034c72f2e9c6866aff/maros_meszaros.py)
  of 20 to 60 minutes on many of the same problems.
- Objective errors against the published BPMPD values are recorded but are not part
  of verification. See the `liswet8` note in [README.md](README.md).

## Versions and machine

- Apple M1 Pro, 10 cores, 32 GB, macOS 27.2.1.
- jkopt at commit `d5e849b` plus uncommitted solver changes (SHA-256 of
  `git diff d5e849b -- src tests Cargo.toml Cargo.lock benchmarks/harnesses` starts
  with `5a8758a6e471`). Rust 1.100.0, release profile, `--features direct`.
- Python 3.14.6 via uv 0.13.13. Clarabel 0.11.1, PIQP 0.8.1, ProxSuite 0.8.4, OSQP 1.1.3,
  HiGHS 1.16.1 (highspy), NumPy 2.5.5, SciPy 1.18.1.
- qpbenchmark reference at commit `cf108a9`, Maros test set at commit `afa738d`.

## Commands

```sh
python3 -I scripts/fetch_benchmarks.py --suite maros
mkdir -p .cache/runs
for tol in 1e-6 1e-8; do
  points=$(mktemp -d)
  mise exec -- cargo bench --locked --bench maros --features direct -- --method auto --max-nnz 2300000 --time-limit 10 --tolerance $tol --points "$points" > .cache/runs/maros-auto-$tol.tsv
  uv run --python 3.15 scripts/verify_maros.py "$points" --max-nnz 2300000 --tolerance $tol > .cache/runs/maros-kkt-$tol.tsv
  uv run --python 3.14 scripts/compare_maros.py --tolerance $tol --rounds 2 > .cache/runs/maros-compare-$tol.tsv
  uv run --python 3.14 scripts/compare_maros.py --tolerance $tol --relative --solvers clarabel piqp proxqp osqp > .cache/runs/maros-compare-$tol-relative.tsv
done
```

The comparison script prints one TSV row per solve and the summaries to standard
error. It builds the harness once and copies the executable, because the build
directory can be cleaned while it runs. Check the reader and each solver's dual
mapping with:

```sh
uv run --no-project --python 3.14 --with clarabel==0.11.1 --with highspy==1.16.1 --with numpy==2.5.5 --with osqp==1.1.3 --with piqp==0.8.2 --with proxsuite==0.8.4 --with scipy==1.18.1 python -B scripts/test_compare_maros.py
```

Raw outputs are in [`results/`](results/). The `maros-auto-*` and `maros-kkt-*`
files hold the harness sweeps and their independent checks. The `maros-compare-*`
files hold every comparison solve.
