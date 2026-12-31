# How much work does a branch LP need?

[Eliminating bounded decisions](milp-elimination.md) saved 73,657 LPs
on the sample. On seven larger problems a one-second search sometimes
ended with a weaker bound. This comparison separates the work of solving
the same LPs from the progress a solver can make on a deadline.

The [run list](results/milp/throughput/runs.tsv) compares three
[release binaries](results/milp/throughput/binaries.sha256) on an M5
Pro, December 31, 2026. Each uses `direct` on one CPU thread. The MILP
runs use tolerance `1e-8`, one second per solve and the listed LP caps.
The first solver alternates within tables. Each row pair scores the
same two outputs against both supplied and [audited references](milp-sample.md#why-the-scores-differ).

| Build | Changes |
| --- | --- |
| `99393f81` | Starting point from the [order study](milp-orders.md) |
| `da03a5fd` | Bounded variable elimination |
| `c53397d5` | Elimination plus the simplex changes below |

## Storage and arithmetic

At the end of a [simplex pivot](../src/pdlp/simplex.rs), the solver
can use the same memory to refine and check a solution. The primal
and dual trials fit into the space used for edge weights. The tail
of the solution vector holds row activities, then corrections or
prices. Pivot buffers hold the two matrix products when no pivot is
active. Tests overwrite recycled buffers and alternate feasible and
infeasible solves.

The [branch search](../src/pdlp/milp.rs) lends the next LP the last
dual vector and any rejected primal vector. A successful incumbent
keeps ownership of its point. Simplex starts keep the basis and skip
two unused dense vectors. Synchronous branch solves go directly to
the same termination and reporting checks.

The [residual check](../src/pdlp/kkt.rs) skips zero contributions
where both factors are finite and uses slices inside the row loop.
A local comparison against the preceding calculation covered 16,384
generated LPs and QPs including extreme scales and cancellation.
Products and measures matched bit for bit, treating pairs of NaNs
as equal. The independent public LP and QP checks are below.

## Fixed work

The 14 controls include the seven models with weaker timed bounds,
six other unfinished models and `qnet1`. LP limits range from 32 to
8,400. Times exclude parsing and export. Instruction counts cover
the whole process. Each total below sums the per-model medians
within one comparison.

| Earlier build | Pairs | Earlier instructions | New instructions | Earlier seconds | New seconds |
| --- | ---: | ---: | ---: | ---: | ---: |
| `99393f81` | 84 | 35.753 billion | 35.073 billion | 1.715 | 1.711 |
| `da03a5fd` | 56 | 35.755 billion | 35.072 billion | 1.740 | 1.692 |

Against `99393f81`, all 84 pairs agreed on status, objective, bound,
residual, LP and pivot counts. Instructions fell in 78 pairs, by
1.90% on the median totals. The 0.19% difference in total median
solve time is small. Summing all six rounds gives 10.295 seconds
before and 10.303 after.

Against `da03a5fd`, 48 of 56 solves ran faster. The median totals fell
2.73%. All seven affected models had lower median times in this
comparison, though `neos17` improved just 0.11%. On `sp98ir` median
time rose 2.98%. All objectives, bounds and residuals matched.
In [one solve](results/milp/throughput/retry-large.tsv)
`neos-1396125` took 17,725 pivots instead of 18,019.
The search can change its order as the time budget runs down, even
with the same LP cap.

Three more layouts used half the LP limits. All 42 pairs agreed
on results and search counts. In 28 trials with shuffled and rescaled
rows, instructions fell 1.48% and solve time fell 0.43%. In 14 with
reversed order, instructions fell 1.59% and solve time rose 0.55%.

## Sample and wider controls

The 24 sample models each ran 49 times. Both the unmodified model
and its rewritten form must pass the point check. Both builds passed
all 1,176 audited checks and 1,127 supplied ones. The only difference
between scores is [`ic97_potential`](milp-sample.md#why-the-scores-differ).

| All 1,176 solves | `99393f81` | `c53397d5` |
| --- | ---: | ---: |
| Solves without an LP | 784 | 833 |
| LP relaxations | 536,503 | 462,846 |
| Pivots | 9,488,151 | 9,313,142 |
| Instructions, billions | 1,456.90 | 1,449.56 |
| Total solve time, seconds | 70.34 | 70.03 |
| Slowest call, ms | 496 | 502 |
| Largest measured violation | 2.49e-9 | 2.49e-9 |

All LP and pivot savings came from `flugplinf`. The 15 trials
per model in the first four sample tables spent 6.40 of 21.33
seconds on `timtab1`. It accounted for 2,578,621 of 2,783,525 pivots.

Four additional rewrites per model used two fresh seeds for
[shifted domains](results/milp/throughput/new-shift.tsv) and
[linked copies](results/milp/throughput/new-copy.tsv). Both builds
passed 96/96 audited and 92/96 supplied checks. The new build used
37,738 LPs and 752,070 pivots, down from 50,165 and 780,555.
Solve time fell from 5.750 to 5.700 seconds.

Across [five rounds of the 72-model panel](results/milp/throughput/compact.tsv),
both `99393f81` and `c53397d5` passed **55/72 supplied and 59/72
audited** each round, with 13 timeouts. All incumbent objectives
matched. Of the 65 interrupted pairs, 30 had stronger bounds and
five had weaker ones. Three losses were on `neos17` and two on
`gen-ip054`. Total retired instructions fell from 1,709.84 to
1,686.00 billion. Wall-clock limits allow different amounts of work.

At [64 LPs](results/milp/throughput/fixed.tsv) both passed 50/72
supplied and 54/72 audited, with identical objectives and bounds.
`flugplinf` saved ten LPs and 33 pivots. `neos-1396125` used 855 more
pivots in this run.

Both builds passed 59 audited checks with [shifted integer domains
and mixed row changes](results/milp/throughput/compact-mixed.tsv)
and 59 with [signed copies](results/milp/throughput/wider.tsv).
With [both changes](results/milp/throughput/wider-mixed.tsv),
`ran14x18-disj-8` timed out, leaving 58. Both builds reported
numerical errors on `glass4` in both mixed layouts and on `sp98ir`
in the last one.

## Allocation counts

The [probe](milp-coordinates.md#allocation-counts) records heap
requests made by a solve on a parsed problem. Requested bytes
include replacements on growth. Peak live bytes measure the
largest amount simultaneously outstanding on one solve. They
exclude stack space, other processes and the allocator's own
metadata.

The groups below overlap. The last row includes all 12 heap
tables, each of which repeated byte for byte. The candidate
reduced requests and bytes in 130 of 374 pairs and peak live
bytes in 93 pairs. None of the three measures increased on
any pair.

| Solves | Requests before | Requests after | Bytes before | Bytes after | Peak before | Peak after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 14 controls | 901,429 | 771,772 | 682,076,178 | 541,141,882 | 7,660,144 | 7,596,168 |
| 72 at 64 LPs | 420,985 | 417,342 | 479,861,974 | 462,855,995 | 7,784,004 | 7,694,468 |
| 72 reversed at 32 LPs | 354,228 | 351,992 | 444,860,438 | 435,336,723 | 7,786,342 | 7,722,470 |
| All 374 | 2,356,568 | 2,073,512 | 2,649,543,843 | 2,403,329,900 | 18,350,584 | 18,350,584 |

The first row holds the search fixed at 40,437 LPs and 258,843
pivots. Each control improved all three measures. The other rows
include the work saved on `flugplinf`. The [archive test](../scripts/test_report_milp_heap.py)
checks unchanged results and pivot counts on every other model.

## Continuous controls

The [LP and QP builds](results/milp/throughput/controls/binaries.sha256)
compare `99393f81` with `c53397d5` on a ten-second budget. A separate
implementation checked primal and dual feasibility and the gap on
exported points. The LP tolerance was `1e-8`, the QP tolerance `1e-6`.

| Method | Rounds | Verified each round | Within reference tolerance | Change in total solve time |
| --- | ---: | ---: | ---: | ---: |
| [Netlib automatic](results/milp/throughput/controls/auto.tsv) | 6 | 91/91 | 91/91 | +0.07% |
| [Netlib simplex](results/milp/throughput/controls/simplex.tsv) | 6 | 91/91 | 91/91 | +0.67% |
| [Maros–Mészáros](results/milp/throughput/controls/maros.tsv) | 2 | 138/138 | 132/138 | −0.29% |

The first two LP rounds prompted four more with [automatic selection](results/milp/throughput/controls/confirm-auto.tsv)
and [explicit simplex](results/milp/throughput/controls/confirm-simplex.tsv).
Explicit simplex took more time in all six rounds. Automatic selection
split evenly. All 1,368 pairs matched in status, residuals, gaps and
objectives, including the six QP reference discrepancies on `hs118`,
`hues-mod`, `huestis`, `liswet8`, `powell20` and `qscsd8`. Both LP
methods also had identical iteration counts on every input. The
[recount test](../scripts/test_report_relaxations.py) checks each
row and computes the reference differences from the manifests.

## Reproduce the comparison

Follow the [MILP build and run steps](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/throughput/runs.tsv`. Use the
[runs](results/milp/throughput/runs.tsv) to select the earlier binary.
Only `retry-*` uses `da03a5fd`. Run `mise run bench-test` to recount the
[passes](results/milp/throughput/passes.tsv) and
[allocation changes](results/milp/throughput/allocations.tsv).

For the continuous panels, follow the [LP](netlib.md) and [QP](maros.md)
input instructions in checkouts of `99393f81` and `c53397d5`.
Build with `mise exec -- cargo build --locked --release -p jkopt --features direct --bench netlib --bench maros --message-format json`.
Copy the reported executables to `$BEFORE` and `$AFTER` as `netlib`
and `maros`. Leave both checkouts in place so the harnesses can read
the data. From the checkout with this study, run

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 RAYON_NUM_THREADS=1
for method in auto simplex
do
  mise exec -- uv run --no-project scripts/check_netlib_regressions.py \
    "$BEFORE/netlib" "$AFTER/netlib" --method "$method" --rounds 2 > "$OUT/$method.tsv"
  mise exec -- uv run --no-project scripts/check_netlib_regressions.py \
    "$BEFORE/netlib" "$AFTER/netlib" --method "$method" --rounds 4 > "$OUT/confirm-$method.tsv"
done
mise exec -- uv run --no-project scripts/compare_maros.py --solvers jkopt \
  --baseline "$BEFORE/maros" --candidate "$AFTER/maros" \
  --rounds 2 --time-limit 10 --tolerance 1e-6 > "$OUT/maros.tsv"
```
