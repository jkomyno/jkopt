# Fleet scheduling under a 250 ms budget

All three solvers found feasible schedules in all 30 larger search runs.
**The largest opportunity for jkopt was the quality of its root schedule.**
On seed 1001, after one node, its cost was 448 and bound was 276.
The best checked cost was 293. Improving the schedule could close 155
cost units of that initial gap and tightening the bound could close 17.
Every seed showed a larger median shortfall on cost than on the bound.
The follow-up below tests insertion on larger instances.

## Reproduce

From the repository root, run

```sh
mise exec -- cargo build --locked --release --bin jkopt
mise exec -- uv run scripts/fleet.py --smoke > /tmp/fleet-smoke.jsonl
mise exec -- uv run scripts/fleet.py > /tmp/fleet.jsonl
mise exec -- uv run scripts/fleet.py --replay /tmp/fleet.jsonl
```

To audit the [198 saved results](results/fleet.jsonl) without building
a solver, run `mise exec -- uv run scripts/fleet.py --replay benchmarks/results/fleet.jsonl`.
Replay checks the trial roster, recomputes schedule costs, compares bounds
with feasible costs across solvers and trials, and repeats tiny enumeration.
A bound below a feasible cost can still be invalid. Large-instance optimality
counts rely on solver status.

To reproduce the larger comparison, add `--larger` to both generation
and replay. Use `--binary PATH` to select an archived release CLI.

## Root repair

[The repair](../src/pdlp/milp/repair.rs) recognizes disjoint binary
choices with packing rows and activation switches. It reserves resources
for required groups first, ranks options by the LP relaxation, tries at
most 32 group orderings, reinserts cheaper feasible options and closes
unused switches. Only an independently checked point can improve the
incumbent. The lower bound is unchanged.

| Cases | Before median root gap | Repaired median | Worst repaired | Full searches on time and optimal |
| --- | ---: | ---: | ---: | ---: |
| [4 vehicles, 18 jobs](results/fleet-repair.jsonl) | 44.36% | 4.18% | 17.22% | 30/30 |
| [5 vehicles, 24 jobs](results/fleet-larger.jsonl) | [39.51%](results/fleet-larger-before.jsonl) | 4.25% | 8.51% | 5/30 |

The larger seeds 2001 through 2006 use 12 slots and the same five rotations
and 250 ms budget. The heuristic was fixed before that run. Median root
cost fell from 622 to 388. Median bound stayed at 371.5. All jkopt root
probes finished in time. HiGHS and SCIP had median gaps of 0.13% and 0%
with 15 and 2 late root probes. For full searches they reported 17 and
24 on-time optima. Builds overlapped the larger runs. The median final
jkopt gap including late returns rose from 0.79% to 1.43%, with the same
5 on-time optima before and after. The initial solution improved. These
runs establish no improvement in full search or speed.

## Model

The [generator](../scripts/fleet.py) assigns each job to one vehicle and
one integer start within a release-to-deadline window. Jobs occupy one
to three consecutive slots. No two jobs may occupy the same vehicle in
the same slot. A vehicle's energy use cannot exceed its battery charge
times its binary activation flag. Each optional job can instead incur
a skip penalty. Minimize activation charges, energy costs and skip penalties.
Every required job can run on a different vehicle, so feasibility is
deliberately easier than finding a good schedule. Travel and charging
between jobs are outside the model.

Each JSON schedule lists a zero-based vehicle and start per job.
A pair of nulls denotes a skipped job. The checker tests binary values,
assignment, windows, overlap, energy, activation and total cost against the
generated job data independently of the MPS rows. Seeds 0, 1 and 2 have
two vehicles, five jobs and six slots. Exhaustive enumeration gave costs
120, 82 and 100. All three unrestricted searches matched every optimum
within the one-second tiny-case budget.

## Original matched trials before repair

Seed 10 was the development case. Seeds 1001 through 1006 were reserved
for this run with four vehicles, 18 jobs, four required jobs and ten slots.
Five rounds per seed rotated solver order. All solvers used the same MPS
file, a fresh model, one thread and tolerance 1e-8. Each root probe used
a one-node limit. Each separate full search allowed one million nodes.
Both had a 250 ms solve limit. Solvers differ in their definition of
a node and the work allowed there. Root includes presolve, heuristics
and available cuts.

| Solver | First incumbent ms, median (range) | On-time optimal | Overruns | Median root gap | Final gap, median (max) |
| --- | ---: | ---: | ---: | ---: | ---: |
| jkopt | 0.186 (0.163 to 0.207) | 30/30 | 0 | 44.36% | 0% (<1e-12%) |
| HiGHS 1.16.1 | 5.585 (4.220 to 6.582) | 30/30 | 0 | 0% | 0% (<1e-12%) |
| SCIP 10.0.2 | 2.539 (1.834 to 2.974) | 30/30 | 0 | 0% | 0% (0%) |

Each cell below gives the median one-node bound / median full-search
cost. The relative gap is (cost − bound) / cost, floored at zero.

| Seed | jkopt | HiGHS | SCIP |
| --- | ---: | ---: | ---: |
| 1001 | 276 / 293 | 293 / 293 | 293 / 293 |
| 1002 | 224 / 225 | 225 / 225 | 224.44 / 225 |
| 1003 | 383 / 385 | 385 / 385 | 385 / 385 |
| 1004 | 226 / 232 | 232 / 232 | 232 / 232 |
| 1005 | 375 / 375 | 375 / 375 | 375 / 375 |
| 1006 | 199 / 203 | 203 / 203 | 203 / 203 |

The jkopt release CLI reported solve time and time to first incumbent.
For HiGHS and SCIP the Python wall clock ran around optimization, with
callbacks for the first improving solution. Parsing, process startup
and independent validation were outside the timers. Only final incumbents
were independently checked. No root probe or search exceeded 250 ms on
this run. The Apple M1 Pro release CLI had SHA-256
`f622da5aa776bde585db35aa76931e9cf5a068fafe2a5b56e5f7fdb8eed6797e`.

An [earlier run during concurrent builds](results/fleet-loaded.jsonl)
used the pre-change binary with SHA-256
`eb8c8aea0d7e776c3020ede765921323acea7691b34ad74557882202244bc419`.
The same median root gaps appeared, but jkopt, HiGHS and SCIP returned
only 28, 25 and 20 on-time optimal schedules respectively. Replay either
file with the same command. Host load, build differences and callback
costs limit timing comparisons. These six synthetic instances distinguish
early schedule quality much better than final solution quality.
