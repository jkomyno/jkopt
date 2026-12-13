# Large airline partitions on Apple M1 Pro

This follow-up uses the two unresolved cases from the
[first set partitioning comparison](partition.md). Both models
influenced development. Timings use the original row order, one CPU
thread and release builds with `direct,wgpu`.

## Time to a feasible cover and root progress

[Root trials](results/airline-root-m1-pro.tsv) use one LP node and
a three-second limit. Each entry is the median of three runs.
Time to the first point includes original-model verification.
Root time includes presolve, the LP solve and any cover searches.
The iteration count measures simplex work. The node limit leaves
the proof open, so the stress runner marks these runs unaccepted.

| Model | Build | First point | LP iterations | Root time | Cost at root | Peak RSS |
|---|---|---:|---:|---:|---:|---:|
| air04 | Baseline `ff599b2` | None | 11,091 | 970 ms | None | 30.8 MiB |
| air04 | Row reductions `2aa3404` | 1.06 ms | 2,809 | 461 ms | 57,528 | 30.0 MiB |
| air04 | Final `d47ad37` | 1.14 ms | 2,809 | 831 ms | 56,138 | 30.1 MiB |
| air05 | Baseline `ff599b2` | None | 3,852 | 346 ms | None | 22.9 MiB |
| air05 | Row reductions `2aa3404` | 0.74 ms | 1,125 | 138 ms | 29,888 | 32.1 MiB |
| air05 | Final `d47ad37` | 0.75 ms | 1,125 | 340 ms | 26,374 | 32.5 MiB |

The intermediate build completed root processing 2.10× and 2.51×
faster than the baseline. The final build spent an additional 370 ms
and 202 ms respectively on root processing. Peak resident memory
increased by 9.6 MiB on `air05`.

The [interval search](../docs/architecture.md#set-partitioning-at-the-root)
found initial costs of 57,528 and 29,888. Its speed relies on enough
columns spanning consecutive rows to cover every row. The remaining
solver paths still work when that ordering is absent.

Removing redundant rows and omitting implied upper bounds cut the
simplex iteration count by 75% on `air04` and 71% on `air05`.
The [neighborhood search](../docs/architecture.md#larger-partitions)
uses some of the saved time to replace groups of columns. It verifies
the final proposal against the original rows and costs. The separate
node queue prioritizes branches with the weakest lower bounds.

## One-second comparison

Across [three alternating trials per build](results/airline-m1-pro.tsv)
the costs and bounds repeated on each model. All nine exported
solutions passed independent feasibility and objective checks with
zero violation. Neither build proved either optimum.

| Model | Build | Bound | Feasible cost | Relative proof gap |
|---|---|---:|---:|---:|
| air04 | Baseline | 55,535.44 | None | — |
| air04 | Final | 55,579.61 | 56,138 | 0.995% |
| air05 | Baseline | 25,877.61 | 27,012 | 4.200% |
| air05 | Final | 25,979.59 | 26,374 | 1.495% |

The [pinned MIPLIB optima](stress.tsv) are 56,137 and 26,374.
The final costs are one unit above and equal to these references
respectively. The reported gaps use the solver's own bounds. The
references enter only the comparison script.

In a [separate regression run](results/airline-regression-m1-pro.tsv)
both builds still proved `air03`, `nw04`, `eil33-2` and `irp` in under
one second each. The six-model proof count remains four.

## Fifteen-second comparison

In [one pair per model](results/airline-highs-m1-pro.tsv) both solvers
reached the time limit. Lower cost is better. A higher lower bound
rules out more possible improvement.

| Model | Solver | Bound | Feasible cost | Relative proof gap |
|---|---|---:|---:|---:|
| air04 | jkopt | 55,620.65 | 56,138 | 0.922% |
| air04 | HiGHS 1.16.1 | 55,669.00 | 56,148 | 0.853% |
| air05 | jkopt | 26,034.28 | 26,374 | 1.288% |
| air05 | HiGHS 1.16.1 | 25,982.00 | 26,402 | 1.591% |

jkopt found the cheaper schedule on both models. It also had a higher
bound on `air05`. HiGHS had a higher bound and smaller gap on `air04`.
Neither run establishes a time-to-proof speedup. For jkopt, the extra
time improved the bounds while the costs stayed at the one-second
values.

## Reoptimization and root cuts

This follow-up changes the proof search on the same two development
models. It preserves the verified costs of 56,138 and 26,374.
The [architecture notes](../docs/architecture.md#larger-partitions)
describe the cuts and the assumptions behind the basis snapshots.

### Twelve LP solves

The [three trials per build](results/airline-reoptimization-m1-pro.tsv)
rotate the build order and use a 30-second ceiling. Each run reached
the 12-solve limit with a proof still open. The budget includes the
root, every reoptimization after adding cuts and any branch LPs.
The table gives medians. Changes to the relaxation or pivot sequence
can change which branches the solver explores.

| Model | Build | Pivots | Time | Lower bound | Peak RSS |
|---|---|---:|---:|---:|---:|
| air04 | Previous `51d35dc` | 68,260 | 9.647 s | 55,602.75 | 31.42 MiB |
| air04 | Parent basis `dfb5254` | 4,397 | 1.030 s | 55,602.75 | 30.30 MiB |
| air04 | With cuts `b95d3c3` | 3,762 | 0.954 s | 55,653.93 | 36.80 MiB |
| air05 | Previous `51d35dc` | 4,159 | 0.617 s | 25,963.77 | 33.81 MiB |
| air05 | Parent basis `dfb5254` | 2,179 | 0.449 s | 25,972.83 | 33.20 MiB |
| air05 | With cuts `b95d3c3` | 1,890 | 0.435 s | 26,032.07 | 37.41 MiB |

The median time to process 12 LPs improved by 10.12× and 1.42×.
The baseline and parent-basis builds visited only branch LPs after
the initial root. The last build spent part of that budget tightening
the root and used more memory. At 12 solves neither queue can fill.
Local load varied, while the pivot counts repeated for every build
and model. These ratios measure progress under a work limit. Time to
prove optimality remains unknown.

### Time limits

Across [three one-second trials](results/airline-cuts-m1-pro.tsv),
the median gap on `air04` fell from 0.995% to 0.862%. On `air05`
it fell from 1.495% to 0.978%. All 12 exported schedules passed the
independent check with zero violation. The [four regression cases](results/airline-cuts-regression-m1-pro.tsv)
still finished with proofs in under one second.

In [one fresh 15-second pair per model](results/airline-cuts-highs-m1-pro.tsv),
jkopt found cheaper schedules and stronger lower bounds than HiGHS
on both models. Both solvers reached the deadline on both models.

| Model | Solver | Bound | Feasible cost | Relative proof gap |
|---|---|---:|---:|---:|
| air04 | jkopt `b95d3c3` | 55,873.60 | 56,138 | 0.471% |
| air04 | HiGHS 1.16.1 | 55,669.00 | 56,148 | 0.853% |
| air05 | jkopt `b95d3c3` | 26,176.38 | 26,374 | 0.749% |
| air05 | HiGHS 1.16.1 | 25,982.00 | 26,402 | 1.591% |

The two new jkopt schedules passed independent verification with
zero violation. The six-model proof count remains four. Both airline
instances informed the design, so the comparison gives no estimate
of performance on unseen problems.

## Reproduce

The comparison script checks exported jkopt solutions using a separate
MPS reader. Solver times exclude input parsing. The jkopt wall timer
includes CLI startup and solution export. The HiGHS timer includes
model construction and reading the model after Python imports.
Both use a relative gap tolerance of 1e-8. HiGHS also sets absolute
gap and integer feasibility tolerances to 1e-8.

```sh
set -- air04 air05
python3 scripts/fetch_stress.py --names "$@" air03 nw04 irp eil33-2
work=$(mktemp -d)
for rev in ff599b2 2aa3404 d47ad37; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
  for trial in 1 2 3; do
    python3 scripts/run_stress.py stress --names "$@" --method milp --nodes 1 --tolerance 1e-8 --seconds 3 --binary "$work/$rev/target/release/jkopt"
  done
done
before="$work/ff599b2/target/release/jkopt"
after="$work/d47ad37/target/release/jkopt"
uv run scripts/compare_roster.py "$after" --before "$before" --limit 1 --trials 3 --names "$@"
uv run scripts/compare_roster.py "$after" --before "$before" --limit 1 --trials 1 --names air03 nw04 irp eil33-2
uv run scripts/compare_roster.py "$after" --limit 15 --trials 1 --names "$@"
```

For the follow-up, use the same archive and release build steps with
`51d35dc`, `dfb5254` and `b95d3c3`. Run the three builds in that order,
then rotate the starting build once for each subsequent trial.

```sh
for rev in 51d35dc dfb5254 b95d3c3; do
  python3 scripts/run_stress.py stress --names air04 air05 --method milp --nodes 12 --tolerance 1e-8 --seconds 30 --wall 40 --binary "$work/$rev/target/release/jkopt"
done
before="$work/51d35dc/target/release/jkopt"
after="$work/b95d3c3/target/release/jkopt"
uv run scripts/compare_roster.py "$after" --before "$before" --limit 1 --trials 3 --names air04 air05
uv run scripts/compare_roster.py "$after" --before "$before" --limit 1 --trials 1 --names air03 nw04 irp eil33-2
uv run scripts/compare_roster.py "$after" --limit 15 --trials 1 --names air04 air05
```
