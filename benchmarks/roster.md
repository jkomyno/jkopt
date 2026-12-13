# Improving a feasible roster on Apple M1 Pro

The [first incumbent](incumbents.md) on MIPLIB's
`nursesched-medium-hint03` cost 3,208. The new search reduced it to
**128**. The [reference optimum](stress.tsv) is 115. The objective fell
by a factor of 25.1 and the excess above the reference fell by a factor
of 237.9, from 3,093 to 13. The reference only enters the comparison.

This is one model used during development. Both versions reached the
one-second limit at the root with lower bound zero and a 100% solver
gap. The reduction measures solution quality. We have no proof of a
tighter bound in this comparison. The [subsequent pricing experiment](calendar-pricing.md)
raises the lower bound while keeping the same schedule cost.

## Matched CPU measurements

[Raw trials](results/roster-m1-pro.tsv) compare `6eee9aa` with `37dd456`.
Each cell is the median of three fresh processes per build with
alternating order, one f64 CPU thread and tolerance 1e-8. The solve
timer starts after parsing. The first incumbent timer stops at the
initial verified point, before exchanges begin.

| Nurse model | Before | After |
|---|---:|---:|
| Cost after one second | 3,208 | 128 |
| First feasible point | 42.37 ms | 41.22 ms |
| LP iterations in one second | 13,478 | 12,261 |
| Peak RSS at the one-second limit | 167.03 MiB | 165.31 MiB |
| Solve time through 11,500 LP iterations | 557.50 ms | 873.70 ms |

All three one-second trials and all three fixed-work trials returned
the same costs in their respective builds. The fixed LP workload took
316 ms longer with exchanges. Under a one-second limit the solver
completed 9% fewer LP iterations. The RSS measurements include the
whole process and vary between runs.

The other three models skipped the heuristic. Neither build returned an
incumbent on those models within one second. Both visited 63 nodes on
`supportcase30` in the median trial. Fixed-work times changed from
204.45 to 203.86 ms on `physiciansched3-3` and from 672.72 to 677.11 ms
on `supportcase22`.

The [independent checker](../scripts/check_milp.py) used HiGHS to read
the original MPS and match all 34,248 variables by name in separate
one-second exports. It recovered both reported objectives with zero
violations of bounds, integrality or the 14,062 rows.

## How the search works

After the integer dive, a [matrix scan](../src/pdlp/milp/roster/compile.rs)
looks for consecutive cover equalities ordered by day and shift, followed
by at-most-one rows ordered by worker and day. It supports 2–128 workers,
3–31 days, one to four shift types and up to eight groups of days.
It requires nonnegative integer prices and a match between the compact
score and the original variable cost of the seed. It never reads names.

The [search](../src/pdlp/milp/roster.rs) samples four workers and pairs
the most expensive with a uniformly drawn worker. Swapping a contiguous
interval preserves cover and daily exclusivity. Only those two workers
need rescoring. A shift change that preserves working days reuses the
calendar cost. Three-day penalties are recomputed only for windows that
overlap the exchange. The search accepts occasional uphill moves while
keeping the best plan. It stops after 1,500 batches of up to 2,048
proposals or at the midpoint of the time budget, checked between batches.

The compact score can miss private constraints. The solver fixes the
proposed assignments in a fresh dive, reconstructs auxiliary variables,
and checks the original objective, rows, bounds and integrality. A failed
or unimproved proposal leaves the original incumbent intact. The search
never changes the relaxation or supplies a lower bound.

## Storage and portability

A worker uses a 32-bit work mask and 32 shift bytes. At 30 workers,
two plan buffers and cached scores occupy 2,400 bytes of array data.
The read-only prices use 118 shared blocks of 128 unsigned 16-bit
values plus 30 worker records of 208 bytes, totaling 36,448 bytes.
The sampler uses one 272-byte acceptance table per epoch and allocates
nothing per move. These sizes exclude the MPS, compilation scratch
space, the column map, container overhead and the LP solver.

Independent searches could share the price buffers and keep separate
plans and random states. The current implementation runs one CPU
search. GPU throughput and embedded memory limits remain untested.

## Reproduce

```sh
python3 scripts/fetch_stress.py --names supportcase22 supportcase30 nursesched-medium-hint03 physiciansched3-3
work=$(mktemp -d)
for rev in 6eee9aa 37dd456; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
  uv run scripts/check_milp.py --binary "$work/$rev/target/release/jkopt" --incumbent nursesched-medium-hint03
done
python3 scripts/compare_root.py "$work/6eee9aa/target/release/jkopt" "$work/37dd456/target/release/jkopt" --reopt
```
