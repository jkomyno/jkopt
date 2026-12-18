# Cross-solver CPU audit

The claim that jkopt wins every benchmark is **false** for solver revision
`d3a55ae`. The broad runs below used the same solver code throughout.
The new [trial records](results/pareto/) include failed attempts.
A single verified counterexample suffices to reject universal dominance.

The [later QP comparison](pareto.md#tall-dense-qps-at-c9a306e) revisits
`ksip` and repeats the full Maros sweep after the projection change.

## How to read the results

Each count compares the medians on models where both solvers passed
every round. Wins are strict time comparisons without a noise margin.
Coverage is the number of cases passing every round for that solver.
Retests remain separate. Models and seeds recur between suites, so
adding the table rows would double-count problems.

All solvers ran with one thread per solve on the same Apple Silicon host.
Different suites sometimes ran concurrently. These are local observations
and small differences may be noise. The limits are per solve. Input
parsing and independent checking are outside the solve timer. For QPs
the peer timer includes solver setup, including Gurobi model construction
after starting the environment. Solver-specific conversion costs differ.
The archive records solver status as well as independent checks.
jkopt includes solver construction and solve on LP, QP and conic inputs.
LP peers time HiGHS `run` and Gurobi `optimize` after model construction.
All tables show coverage across each whole suite, with license-restricted
comparisons broken out separately in the text.

## Linear programs

The full LP runs use an objective error threshold of 1e-8 as well as
independent primal, dual and gap checks at 1e-8. Both HiGHS 1.16.1 modes
used the requested tolerances. The IPM run explicitly selected interior
point. The default algorithm remained automatic. Gurobi LP feasibility and
optimality tolerances were 1e-8. Netlib and the earlier generated
families were used in development. Fresh seeds test new instances
of those families, so they give no guarantee on unseen structures.

| Suite | Peer | jkopt passed | Peer passed | jkopt faster / shared |
|---|---|---:|---:|---:|
| Netlib, 91 | HiGHS | 88 | 85 | 81 / 84 |
| Netlib, 91 | HiGHS IPM | 88 | 87 | 83 / 86 |
| Generated, 244 | HiGHS | 244 | 243 | 241 / 243 |
| Generated, 244 | HiGHS IPM | 244 | 244 | 242 / 244 |
| Fresh, 120 | HiGHS | 120 | 120 | 120 / 120 |
| Fresh, 120 | HiGHS IPM | 120 | 120 | 119 / 120 |
| Fresh, 120 | Gurobi 14 | 120 | 120 | 120 / 120 |

The 244 cases include 12 larger assignment models beyond the earlier
232-case Gurobi comparison. The fresh suite uses seeds 122041–122043.
The single fresh timing loss was `signed-pairs-512` at seed 122043,
5.56 ms against 5.01 ms for HiGHS IPM. Jointly comparing solve time
and each residual, jkopt dominated on 77 of 120 against each HiGHS
mode and 88 of 120 against Gurobi. A faster solve can have a larger
residual within tolerance.

At one second, jkopt timed out at least once on `greenbeb`, `pilot87`
and `dfl001`. HiGHS also had timeouts and some optimal statuses missed
the external thresholds. Five rounds at five seconds recovered all
eight selected Netlib models for all three solvers. HiGHS remained faster
on `80bau3b`, `greenbeb`, `stocfor2` and `woodw`. HiGHS IPM remained faster
on `maros-r7`, `nesm` and `stocfor2` and won on `greenbeb` and `dfl001`.
Both peers also beat jkopt on both scalings of `unit-pairs-512` at seed
121888 over eight rounds.

| dfl001, five-round medians | Time (s) | Primal residual | Dual residual | Gap |
|---|---:|---:|---:|---:|
| jkopt | 2.243 | 3.91e-13 | 2.35e-11 | 6.96e-10 |
| HiGHS IPM | 1.291 | 7.99e-14 | 1.64e-16 | 3.79e-14 |

## Quadratic programs

The 138 Maros–Mészáros QPs ran twice with a 0.5 s limit and a 1e-6
independent KKT tolerance. The objective error is recorded separately.
Gurobi used absolute feasibility and optimality tolerances and a relative
barrier convergence tolerance. The common external check decides
acceptance. PIQP and OSQP used 1e-6 absolute and zero relative
tolerances. PIQP checked the duality gap with those tolerances.
Clarabel used 1e-6 feasibility and absolute gap with zero relative gap.
The Gurobi license excluded 102 models, leaving 36 runs per
round eligible. On those 36 models jkopt passed all 36 and Gurobi
passed 30 in both rounds. This subset favors small models.

| Peer | jkopt passed | Peer passed | jkopt faster / shared | jkopt dominates / shared with residuals |
|---|---:|---:|---:|---:|
| PIQP 0.8.1 | 127 | 120 | 35 / 118 | 11 / 118 |
| Clarabel 0.11.1 | 127 | 111 | 67 / 109 | 6 / 109 |
| OSQP 1.1.3 | 127 | 50 | 38 / 50 | 14 / 50 |
| Gurobi 14 | 127 | 30 | 25 / 30 | 4 / 30 |

The five largest slowdowns relative to PIQP were retested at two seconds
over five rounds. PIQP again won all five. On `ksip` jkopt took 460 ms,
PIQP 5.53 ms, Clarabel 15.36 ms and Gurobi 16.57 ms. The other four
were `stadat3`, `stadat2`, `qshare2b` and `qscfxm2`.

Rerunning the 11 jkopt timeouts twice with a three-second budget
recovered `boyd1`, `cont-200`, `cvxqp2_l` and `exdata`. PIQP passed two
other models in that group. Clarabel passed three, including two
jkopt missed. All 11 were outside the Gurobi license. A coverage advantage depends on which
models and time limits a workload uses.

## Second-order cone programs

All 41 CBLIB models ran twice with a 0.5 s limit and a 1e-6 threshold
on the linear, cone, dual and gap checks. jkopt passed four. One more
model, `chainsing-10000-1`, reached optimal status after the deadline
and therefore failed the timing check.

| Peer | Peer passed | jkopt faster / shared | jkopt dominates / shared with residuals |
|---|---:|---:|---:|
| Clarabel 0.11.1 | 8 | 0 / 4 | 0 / 4 |
| SCS 3.3.2 | 6 | 1 / 4 | 0 / 4 |
| ECOS 2.0.14 | 9 | 0 / 3 | 0 / 3 |

Clarabel used 1e-6 feasibility and absolute and relative gap tolerances.
SCS used 1e-6 absolute and relative tolerances. ECOS used 1e-6 for
feasibility and both gap tolerances.

Five rounds at two seconds on the four jkopt passes plus
`sched_50_50_scaled` gave the same timing counts among shared passes.
jkopt again passed the three `chainsing-1000` cases and `sambal`.
On `sambal`, Clarabel took 0.340 ms and jkopt 2.703 ms.
Two additional rounds at five seconds covered the seven jkopt misses
where a peer passed, plus `chainsing-10000-1`. ECOS passed all eight,
Clarabel six, SCS four and jkopt two. The jkopt passes were
`chainsing-10000-1` and `sched_50_50_scaled`. The timer for Clarabel,
SCS and ECOS includes solver setup and solve after converting CBF
inputs. The harness independently recomputes cone residuals in CBF units.

## Mixed integer programs

The MIPLIB comparison uses the release CLI with one thread, a 1e-8
tolerance, a six-second process deadline and a 256 MiB expanded-input
cap. Peers used 1e-8 for absolute and relative MIP gap and primal
feasibility. HiGHS and Gurobi also set integer feasibility to 1e-8.
A pass requires optimal or infeasible status inside the solve
budget and consistency with the manifest and bounds. jkopt and Gurobi
also export incumbents for independent checking. HiGHS and SCIP
report objective and bound without this additional point check.
Infeasibility statuses are checked against the manifest.

The resource comparison minimizes solve time, wall time and peak
resident memory jointly. Wall time and peak RSS include parsing and
startup. The peers run via Python bindings and jkopt uses a native
executable. These process footprints cannot establish a solver-only
memory advantage. LP, QP and conic records lack comparable peak RSS.
The results cannot establish joint accuracy, time and memory dominance.

The 240-case run is a short-budget screen with one trial at 0.25 s
per model. Three inputs exceeded the expansion cap for all solvers.
The license excluded 199 more cases for Gurobi. Shared samples are
too small to establish general speed rankings. Among the 38 inputs
remaining for Gurobi, jkopt passed eight and Gurobi four. On the
15 license-eligible holdout cases, jkopt passed six and Gurobi five.

| Suite | Peer | jkopt passed | Peer passed | jkopt faster / shared | jkopt dominates / shared with resources |
|---|---|---:|---:|---:|---:|
| MIPLIB 240 | HiGHS | 24 | 2 | 2 / 2 | 2 / 2 |
| MIPLIB 240 | SCIP 10 | 24 | 2 | 2 / 2 | 2 / 2 |
| MIPLIB 240 | Gurobi | 24 | 4 | 4 / 4 | 4 / 4 |
| Holdout 60 | HiGHS | 23 | 7 | 5 / 7 | 5 / 7 |
| Holdout 60 | SCIP 10 | 23 | 7 | 5 / 6 | 5 / 6 |
| Holdout 60 | Gurobi | 23 | 5 | 4 / 5 | 4 / 5 |

The pinned manifest rejects jkopt's `supportcase26` bound. A ten-second
[retest](results/pareto/miplib-audit-reference.tsv) reproduced the
rejection while all three peers timed out. Running
`python3 scripts/check_chain_schedule.py` on the same input gave
1745.124182346033 to rounding in both decimal and binary64 arithmetic,
agreeing with jkopt. The [reference discrepancy](milp-23.md#why-the-official-audit-fails)
remains unresolved. The 24 passes exclude it.

On the separate 60-model holdout at one second, HiGHS had seven
input errors and 46 timeouts. SCIP had 53 timeouts. Gurobi had 45
license exclusions and ten timeouts. jkopt had 37 timeouts. A
five-round retest of five holdout cases used two seconds per solve
and a ten-second process deadline. On `f2gap801600` the process
measurements show the tradeoff.

| Solver | Solve (ms) | Wall (ms) | Peak RSS (MiB) |
|---|---:|---:|---:|
| jkopt | 76.96 | 88.42 | 8.30 |
| HiGHS | 54.45 | 155.62 | 47.03 |
| Gurobi | 50.16 | 176.77 | 52.53 |

## Reproduce the counts

From the repository root, use the checked-in TSVs. The tests check
model membership on the full manifests and counts on the generated
and targeted subsets. Each requires matched limits and one record for each expected
solver and round. The report flags duplicates and incomplete trials.

```sh
python3 -B scripts/test_pareto_report.py
python3 -B scripts/pareto_report.py
python3 -B scripts/pareto_report.py --quality --suite generated-fresh-audit
python3 -B scripts/pareto_report.py --losses --suite maros-audit-retest --suite cblib-audit-retest
python3 -B scripts/pareto_report.py --suite miplib-audit-reference
python3 -B scripts/pareto_report.py --suite netlib-highs-full --suite generated-highs-full --suite generated-fresh-audit
python3 -B scripts/pareto_report.py --quality --suite netlib-audit-retest --suite maros-full --suite cblib-full
python3 -B scripts/pareto_report.py --resources --suite miplib-full --suite miplib-holdout --suite miplib-audit-retest
python3 -B scripts/pareto_report.py --require-dominance --suite maros-full
```

For the `dfl001` table, filter [the retest](results/pareto/netlib-audit-retest.tsv)
by name and take each solver's column medians for `seconds`, `primal`,
`dual` and `gap`. The last command intentionally exits 1. It checks timing on continuous
models and also checks wall time and RSS on MILPs. For continuous
models, `--quality` separately compares the coordinate medians of time,
primal residual, dual residual, gap and any cone residual. It requires
all coordinates no worse and at least one strictly better, even for
differences far below the acceptance tolerance. A median vector may
not correspond to any single run. License exclusions remain unresolved.

## Repeat the runs

Use the cached inputs matching the repository manifests. The following
commands produce individual TSVs on standard output. The Gurobi runs
require a local license. Keep each result separate.

```sh
uv run scripts/compare_netlib.py --tier 2 --rounds 3 --time-limit 1 --tolerance 1e-8 --solvers auto highs highs-ipm
uv run --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 2 --time-limit 0.5 --solvers jkopt piqp clarabel osqp gurobi
uv run scripts/compare_cblib.py --rounds 2 --time-limit 0.5
mise exec -- cargo build --locked --release --bin jkopt
uv run --with gurobipy==14.0.0 scripts/compare_miplib.py target/release/jkopt --solvers highs scip gurobi --seconds 0.25 --wall 6 --max-mib 256
```

For the 60-case MILP run use `--manifest benchmarks/holdout.tsv --seconds 1`.
For the generated LP runs use the Netlib command with four rounds and
`--generated-seed` for each entry below. Add `--with gurobipy==14.0.0`
to `uv run` and append `gurobi` to the solver list only for the fresh
runs. The seed is stored in the `manifest` column.

| Generated LP selection | Seeds |
|---|---|
| Standard | 121731, 121831, 121893 |
| `--mixed-only` | 121734, 121781–121791, 121834, 121881–121891, 121893 |
| `--small-mixed-only` | 121892, 121893 |
| `--narrow-only` | 121732, 121733, 121832, 121833, 121893, 121910–121914 |
| `--narrow-sizes 1024 1536` | 121832, 121910, 121911, 121912 |
| `--cascade-only` | 121921–121923 |
| Fresh, five selections per seed | 122041–122043 |

For each fresh seed run each of `--mixed-only`, `--narrow-only`,
`--cascade-only`, `--chains-only` and the standard selection with
`--max-dimension 2000`. Use the retest TSVs for the selected names,
budgets and round counts. No solver changes were made between runs.
