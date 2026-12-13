# MIPLIB set partitioning on Apple M1 Pro

The [manifest](stress.tsv) includes six MIPLIB 2017 development models. The
[solver](../docs/architecture.md#set-partitioning-at-the-root) uses
the root LP's row prices and a packed representation of the rows
covered by each column. It runs on one CPU thread. No reference costs,
model names or known solutions enter the search.

The [airline follow-up](airline.md) revisits the two largest models,
`air04` and `air05`, with row reductions and neighborhood search.

The [assignment follow-up](milp-assignment.md) closes two more proofs
on the ten-model set, `qap10` and `supportcase18`.

## Follow-up on the three missed proofs

The initial comparison below identified three models where HiGHS proved the
optimum and jkopt timed out. These cases now inform development.
All results here use one M1 Pro CPU thread, 1e-8 tolerances and
a 100,000 LP limit for jkopt. Both jkopt binaries used release builds
with `direct,wgpu`. The MILP search ran on the CPU.

### Time to proof against the previous build

The [paired run](results/milp-root-before-after-m1-pro.tsv) gave
`2d3fd9d` and `6cd7dce` 30 seconds per model. Each ran once, alternating
which build went first. The runner checked each incumbent against the
original MPS using a separate reader and compared every proof with
the pinned MIPLIB optimum. The ratios use the 30-second limit for
each unfinished proof. They are lower bounds on the speedup in this
run. Solver time excludes loading the model. Wall time includes process
startup, parsing and solution export.

| Model | Before | After | Solver speedup | Wall before | Wall after | Wall speedup |
|---|---:|---:|---:|---:|---:|---:|
| mod010 | >30 s | 201.548 ms | >148× | 30.02 s | 216.05 ms | >138× |
| disctom | >30 s | 1.535 ms | >19,549× | 30.02 s | 21.57 ms | >1,390× |
| neos-913984 | >30 s | 1.477 ms | >20,309× | 30.07 s | 75.34 ms | >398× |

[Three additional solves per model](results/milp-root-trials-m1-pro.tsv)
record first incumbent time, LP counts, iterations and peak process RSS.
The new build's median solve times were 201.65 ms on `mod010`,
1.67 ms on `disctom` and 1.43 ms on `neos-913984`. The first incumbent
on `mod010` arrived after a median 20.48 ms. All three trials took
389 LP solves and 4,907 simplex iterations to prove its optimum.

- On `neos-913984`, 1,000 signed equalities each require one choice
  of cost one. Greedy assignment met all 76 weighted quotas.
- On `disctom`, 100 disjoint row totals fix the sum at 5,000, with
  cost −1 per selected cell. Rectangle exchanges matched the remaining
  totals. Both [fixed-cost problems](../docs/architecture.md#fixed-cost-binary-groups)
  finished before the root LP.
- On `mod010`, 144 unit equalities cover every column. The model also
  requires 46 selections with a separate weighted capacity of 20.
  [Pair branching](../docs/architecture.md#larger-partitions) uses the
  unit rows while every LP retains both side constraints.

### Five-second comparison on all ten models

In a [single alternating comparison](results/milp-root-highs-m1-pro.tsv)
both solvers proved the same five optima. With a one-second shift and
timeouts charged five seconds, the geometric mean to proof was 1.518 s
for jkopt and 2.033 s for HiGHS 1.16.1. This is a 1.34× ratio across
the ten models. The first run on these models is preserved below.

| Model | jkopt solver | HiGHS solver | Solver speedup | Wall speedup |
|---|---:|---:|---:|---:|
| mod010 | 200.79 ms | 450.18 ms | 2.24× | 2.13× |
| disctom | 1.61 ms | 2,140.81 ms | 1,327× | 88.93× |
| neos-913984 | 1.53 ms | 698.48 ms | 456× | 11.36× |

jkopt ran as a fresh CLI process and exported each feasible point.
HiGHS ran through highspy in the existing Python process. The wall
times reflect these different interfaces. HiGHS found feasible points
on eight models and jkopt on seven. The independent reader measured
zero maximum violation on all seven jkopt incumbents. HiGHS alone
found solutions to `qap10` and `supportcase18`, and jkopt alone found
one on `eilC76-2`. Neither found one on `neos-2328163-agri`.
Both timed out with feasible points on `neos-820879`.

### Reproduction

Save the earlier and current release binaries as `$before` and `$after`.
Use the same fetch command as in the first run below.

```sh
set -- mod010 disctom neos-913984
uv run scripts/compare_roster.py "$after" --before "$before" --limit 30 --trials 1 --names "$@"
python3 scripts/run_stress.py stress --names "$@" --method milp --tolerance 1e-8 --nodes 100000 --seconds 30 --wall 40 --binary "$after"
set -- supportcase16 supportcase14 mod010 neos-2328163-agri qap10 supportcase18 disctom neos-820879 neos-913984 eilC76-2
uv run scripts/compare_roster.py "$after" --limit 5 --trials 1 --names "$@"
python3 scripts/check_partition.py "$after" --capacity 7
```

The capacity test adds a weighted upper bound to each of 256 seeded
partitions. The exact subset dynamic program tracks the remaining
capacity, and the point checker recomputes the load from the selected
columns. All 256 proofs matched, including bounds checked at earlier
stops. The original 256 cases also passed.

## First run on ten additional binary models

We [froze the inputs and selection rule](stress-sources.md#selection-and-references)
in `7ffb6b0` before running either solver. The
[matched run](results/partition-holdout-m1-pro.tsv) used jkopt `1a5bf27`
and HiGHS 1.16.1 on one M1 Pro CPU thread, with a five-second solver
limit, one trial, 1e-8 tolerances and alternating solver order.

| Outcome | jkopt | HiGHS |
|---|---:|---:|
| Proved optimal | 2 | 5 |
| Timed out with a feasible solution | 3 | 3 |
| Timed out without a feasible solution | 5 | 2 |
| Shifted geometric mean to proof | 3.230 s | 2.029 s |

The mean uses a one-second shift and charges each timeout five seconds.
Both solvers proved `supportcase14` and `supportcase16`. HiGHS also
proved `mod010`, `disctom` and `neos-913984`. The independent MPS checker
reported zero maximum violation on all five jkopt incumbents. Feasibility
for HiGHS uses its own report. Neither solver proved an incorrect optimum
against the pinned references.

Only `eilC76-2` has all unit coefficients and every row constrained to
equal one. On that case jkopt found a feasible cost of 3,630.856792
against a reference of 762.514782, while HiGHS found no incumbent.
The other nine models test broader MILP behavior. The different model
structures and time limits prevent pooling these results with the six
development cases below.

```sh
set -- supportcase16 supportcase14 mod010 neos-2328163-agri qap10 supportcase18 disctom neos-820879 neos-913984 eilC76-2
python3 scripts/fetch_stress.py --names "$@"
mise exec -- cargo build --release --locked --features direct,wgpu --bin jkopt
uv run scripts/compare_roster.py target/release/jkopt --limit 5 --trials 1 --names "$@"
```

## Pair branching and five-row cuts

On an Apple M1 Pro, jkopt at `a41c74d` proved all six optima within
45 seconds per model. HiGHS 1.16.1 proved five. Both solvers used one
CPU thread, a relative gap tolerance of 1e-8 and the same input order
within each MPS. The [matched run](results/partition-pairs-highs-m1-pro.tsv)
alternated which solver went first. Each time below is a single solve,
excluding input parsing. All six models influenced development.

| Model | jkopt | HiGHS | Verified jkopt cost |
|---|---:|---:|---:|
| air03 | 0.048 s | 2.141 s | 340,160 |
| air04 | 26.151 s | 21.721 s | 56,137 |
| air05 | 21.550 s | 19.876 s | 26,374 |
| nw04 | 0.247 s | 21.566 s | 16,862 |
| eil33-2 | 0.047 s | Timeout | 934.007916 |
| irp | 0.087 s | 13.474 s | 12159.492836 |

The shifted geometric mean was 2.114 s for jkopt and 15.788 s for
HiGHS, a 7.47× ratio with a one-second shift and timeouts charged
45 seconds. HiGHS was faster on both large airline models. A shorter
deadline can change the ranking. A separate MPS reader checked all six
jkopt schedules against their original rows, bounds, integrality and
objective. The maximum violation was zero. Optimality relies on
numerical solver bounds, with objectives also checked against MIPLIB.

The [earlier build](airline.md#reoptimization-and-root-cuts) used
three-row cuts and split individual columns. The new search adds
[five-row inequalities and branches on pairs of rows](../docs/architecture.md#larger-partitions).
A separate [256-LP comparison](results/partition-pairs-progress-m1-pro.tsv)
holds the solve count fixed, including cut rounds. Both builds reached
that limit with open proofs. The gap on `air04` fell from 0.482% to
0.215% and on `air05` from 0.755% to 0.524%. The second model took
3.43 s versus 3.24 s previously. Peak RSS at this limit stayed below
40 MiB on both. This memory measurement covers only the first 256 LPs.

### Reproduce the pair comparison

Build both revisions with the same release flags. Use the current
revision's binary for the HiGHS run and each binary in turn for the
fixed LP budget.

```sh
python3 scripts/fetch_stress.py --names air03 air04 air05 nw04 eil33-2 irp
mise exec -- cargo build --release --locked --features direct,wgpu --bin jkopt
uv run scripts/compare_roster.py target/release/jkopt --limit 45 --trials 1 --names air03 air04 air05 nw04 irp eil33-2
python3 scripts/run_stress.py stress --names air04 air05 --method milp --nodes 256 --tolerance 1e-8 --seconds 20 --wall 30 --binary target/release/jkopt
```

### Independent small-model checks

Run `python3 scripts/check_partition.py target/release/jkopt` for 256
seeded models with 157 binary variables. Each repeats and shuffles 13
equalities ten times to exercise row reduction. An exact dynamic program
on the original 13 rows computes the optimum. The script alternates
minimization and maximization, checks every exported schedule and verifies
that interrupted bounds improve or stay fixed without excluding the optimum.
With LP budgets of 1, 9, 19 and 2,048, respectively 11, 56, 25 and 164
additional cases closed. Every final objective matched the oracle.

## First evaluation

Commit `0b65d5b` reserved `air04`, `air05` and `irp` until the first
implementation (`1b148b8`) was committed. The other three models
informed development. The [matched runs](results/partition-first-m1-pro.tsv)
used three one-second trials per build. Each solver proved the same
set of optima across its three trials.

| Group | Model | Baseline | First implementation |
|---|---|---:|---:|
| Development | air03 | 99 ms | 64 ms |
| Development | nw04 | 3.61% gap | 250 ms |
| Development | eil33-2 | 24.86% gap | 35 ms |
| Holdout | irp | 1.51% gap | 0.30% gap |
| Holdout | air05 | 4.20% gap | 4.20% gap |
| Holdout | air04 | No incumbent | No incumbent |

The first implementation proved all three development cases and
**zero of three holdouts**. It found the optimal solution on `irp` but
could not prove it. In a separate [one-second comparison](results/partition-first-highs-m1-pro.tsv)
HiGHS 1.16.1 proved none of the six models.

## Follow-up

The initial search branched on a row whose cheapest remaining choice
was most expensive, giving priority to forced selections. On `irp`
thousands of affordable columns covered a few common rows. The
follow-up (`8945b24`) counts remaining choices on models with at most
128 rows whenever a list exceeds 32 columns. It then tries the row
with fewest choices. This uses a fixed array of 128 counters.

The follow-up proved **four of six** in each of three trials, up from
one for the baseline (`e48cf7e`). All six have now influenced development.
[Raw trials](results/partition-m1-pro.tsv) include all 36 runs. The
table gives median times with a one-second solver limit. Every exported
solution passed the independent checks with zero violation.

| Model | Baseline solve | Follow-up solve | Follow-up wall | Lower bound | Cost |
|---|---:|---:|---:|---:|---:|
| air03 | 99 ms | 48 ms | 78 ms | 340160 | 340160 |
| nw04 | Timeout | 248 ms | 399 ms | 16862 | 16862 |
| eil33-2 | Timeout | 48 ms | 67 ms | 934.007916 | 934.007916 |
| irp | Timeout | 85 ms | 122 ms | 12159.492836 | 12159.492836 |
| air05 | Timeout | Timeout | 1.024 s | 25877.609 | 27012 |
| air04 | Timeout | Timeout | 1.027 s | 55535.436 | None |

The shifted geometric mean fell from 810 to 346 ms, a **2.34×**
improvement. Charge each unfinished solve one second, take the median
for each model, add one second, take the geometric mean, then subtract
one second. The new branching rule improved `air03` but slowed
`eil33-2` from 35 to 48 ms relative to the first implementation.

The two largest row counts are 426 on `air05` and 823 on `air04`.
Both need more than one mask word. With the follow-up build, separate
runs limited to one LP node took 339 and 989 ms respectively, including
the root cover search. Neither produced a feasible point at the root.

### Fractional reference precision

The MIPLIB reference for `irp` is 12159.49283539698. Every objective
coefficient in the distributed MPS has at most six decimal places.
In separate solves, jkopt and HiGHS selected two different sets of
eight columns. Summing the MPS costs as decimal numbers gives exactly
**12159.492836** for each set.

| Solver | Selected columns |
|---|---|
| jkopt | C3279, C5854, C6944, C12309, C16416, C16947, C18306, C19582 |
| HiGHS | C3279, C5854, C6944, C12309, C16416, C16961, C18291, C19582 |

The benchmark allows absolute slack of 1e-8 when checking whether an
integer reference lies between the bound and incumbent. For fractional
references it uses the larger of 1e-8 and 1e-10 times the reference
magnitude. The solver tolerances are unchanged.

## Comparison with HiGHS

In [one pair per model](results/partition-highs-m1-pro.tsv) with a
15-second limit, jkopt proved four optima and HiGHS 1.16.1 proved two.
Using the same one-second shift and charging unfinished solves 15
seconds gives 1.693 s for jkopt and 11.027 s for HiGHS. The ratio of
these scores is 6.51×. The comparison covers one machine and six
models used during development.

| Model | jkopt solve | HiGHS solve | Solve speedup | jkopt wall | HiGHS wall | Wall speedup |
|---|---:|---:|---:|---:|---:|---:|
| air03 | 47.8 ms | 2.183 s | 45.6× | 77 ms | 2.232 s | 28.9× |
| nw04 | 250.3 ms | Timeout | >59× | 412 ms | 15.399 s | >36× |
| eil33-2 | 48.0 ms | Timeout | >312× | 73 ms | 15.026 s | >204× |
| irp | 84.7 ms | 13.506 s | 159.4× | 130 ms | 13.573 s | 104.1× |
| air05 | Timeout | Timeout | — | 15.030 s | 15.033 s | — |
| air04 | Timeout | Timeout | — | 15.037 s | 15.043 s | — |

Speedups measure time to proof. For HiGHS timeouts, the lower bounds
divide 15 seconds by the unrounded jkopt time and round down.
On `nw04` HiGHS had already found the optimum with 3.25% left to prove.
On `eil33-2` it stopped with an 18.56% gap.

HiGHS gave better solutions and bounds on the two larger airline
models. On `air05` it reached 26,402 with a 1.59% gap. jkopt reached
26,983 with a 4.10% gap. On `air04` HiGHS reached 56,148 with a
0.85% gap while jkopt still had no incumbent.

## Reproduction

Use the CPU MILP path with release builds enabling `direct,wgpu`.
The [comparison script](../scripts/compare_roster.py) alternates run
order and applies a relative gap tolerance of 1e-8. HiGHS also uses
absolute gap and integer feasibility tolerances of 1e-8. jkopt has a
100,000 LP node limit. The [independent MPS reader](../scripts/check_milp.py)
checks every exported jkopt point outside the timers. It checks
feasibility and objective value. The solver establishes the bound.

Solver time excludes parsing. jkopt wall time includes launching
the CLI, reading the MPS and exporting a solution when available.
HiGHS wall time includes model construction and reading the MPS
in a Python process with imports complete and no solution export.

```sh
set -- air03 nw04 air05 air04 eil33-2 irp
python3 scripts/fetch_stress.py --names "$@"
work=$(mktemp -d)
for rev in e48cf7e 1b148b8 8945b24; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
done
before="$work/e48cf7e/target/release/jkopt"
first="$work/1b148b8/target/release/jkopt"
after="$work/8945b24/target/release/jkopt"
for binary in "$first" "$after"; do
  uv run scripts/compare_roster.py "$binary" --before "$before" --limit 1 --trials 3 --names "$@"
done
for name in air04 air05; do
  "$after" solve ".cache/benchmarks/stress/$name.mps" --method milp --tolerance 1e-8 --node-limit 1 --time-limit 3 || test "$?" -eq 1
done
uv run scripts/compare_roster.py "$first" --limit 1 --trials 1 --names "$@"
uv run scripts/compare_roster.py "$after" --limit 15 --trials 1 --names "$@"
```
