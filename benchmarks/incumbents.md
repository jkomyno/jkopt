# Time to a feasible integer point on Apple M1 Pro

The [previous search](reoptimization.md) reached the first child on two
models and returned no integer points on the four hard cases. The
[integer dive](../src/pdlp/milp/dive.rs) now finds a feasible schedule on
`nursesched-medium-hint03` before simplex starts. The other three models
do not meet its structural requirements.

The [subsequent roster experiment](roster.md) uses this schedule as
a starting point and measures the cost of improving it.

## Incumbent quality

Across three one-second trials the schedule appeared after 41.35, 42.41
and 42.79 ms of solver time. The timer starts after MPS parsing and
includes preprocessing and verification. The solver continued searching
until the deadline. The same schedule cost appeared in all three trials
with a fixed iteration budget.

- The [independent checker](../scripts/check_milp.py) read the MPS with
  HiGHS, matched all 34,248 columns by name, checked integrality and
  bounds, and recomputed all 14,062 row activities and the objective
  from a separate one-second export. Maximum violation was zero.
- The objective was 3,208. The [manifest](stress.tsv) gives a reference
  optimum of 115. The solver proved only a lower bound of zero and
  reported a 100% relative gap.
- All four one-second searches timed out. None proved optimality. A
  limited solve can write a verified incumbent with exit code 1.

## Cost of the heuristic

[All 54 trials](results/incumbents-m1-pro.tsv) compare `9c64828` and
`aeafcc0` on one CPU thread with f64, tolerance 1e-8 and release builds
with `direct,wgpu` enabled. Each row below uses the median of three
fresh processes per build with alternating build order. Time limits
are soft. Fixed iteration measurements include preprocessing. The
one-second measurements use a separate run with up to 100,000 nodes.

| Instance | Iteration cap | Previous ms | New ms | Iterations in one second, before → after |
|---|---:|---:|---:|---:|
| nursesched-medium-hint03 | 11,500 | 524.80 | 597.79 | 13,836 → 13,634 |
| physiciansched3-3 | 5,000 | 209.29 | 210.82 | 13,318 → 13,301 |
| supportcase22 | 450 | 689.39 | 725.46 | 799 → 779 |

The fixed nurse workload took 14% longer. End-to-end timing variation
also affected models that skipped the dive. On the constant-cost model
`supportcase30` both builds visited 63 nodes in one second. Its median
time through the first child changed from 0.296 to 0.292 ms.

## Rounding experiment

The [diagnostic](../examples/rounding.rs) solves the original relaxation
with PDHG, rounds the integer coordinates and changes the objective
to minimize distance to the rounded binary coordinates. It retains
the same solver session, stops on a repeated consecutive target or
after six rounds, and allows 128 iterations and 150 ms per solve.
The [trace](results/rounding-m1-pro.tsv) records LP statuses and
violations of the original rows after rounding at threshold 1e-8.
Timing includes solver construction and all preceding rounds.

| Model | Violated rows after first rounding | Fewest violated rows |
|---|---:|---:|
| nursesched-medium-hint03 | 2,000 | 1,850 |
| physiciansched3-3 | 2,942 | 2,926 |
| supportcase22 | 11 | 11 |
| supportcase30 | 1,028 | 1,028 |

The distance objective alone produced no feasible integer point in this
experiment. Most LP solves stopped at the time limit. The diagnostic
remains separate from the default solver.

## Reproduce

```sh
python3 scripts/fetch_stress.py --names supportcase22 supportcase30 nursesched-medium-hint03 physiciansched3-3
work=$(mktemp -d)
for rev in 9c64828 aeafcc0; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
done
after="$work/aeafcc0/target/release/jkopt"
python3 scripts/compare_root.py "$work/9c64828/target/release/jkopt" "$after" --reopt
uv run scripts/check_milp.py --binary "$after" --incumbent nursesched-medium-hint03
mise exec -- cargo run --locked --release --example rounding -- \
  .cache/benchmarks/stress/{supportcase30,nursesched-medium-hint03,physiciansched3-3,supportcase22}.mps
```
