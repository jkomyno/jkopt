# MILP basis rebuilds on Apple M5 Pro

The [paired solves](results/pivots/paired.tsv) compare `354c56c` with
`95014e0`, including branch storage changes in `b288429`. Both release
builds used Rust 1.100 with `direct` on macOS and one solver thread.
Builds alternate order. Times are
medians of solver seconds, excluding MPS parsing and independent checks.

| Input | Nodes | Pairs | Before | After | Iterations | Incumbent | Best bound |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| cod105 | 2 | 4 | 4.303 | 3.660 | 11,033 | −12 | −18 |
| assign1-5-8 | 2,500 | 6 | 0.416 | 0.414 | 34,197 | 212 | 186.78535 |

Both hit the node limit. The time reduction on `cod105` was 14.9%.
The 0.3% difference on `assign1-5-8` was within run variation. Neither
bound moved. The gap target was 1e-6 for both builds and the status
audit. Feasibility still required 1e-8. Omitting `--gap` preserves
the legacy study settings and TSV layout.

## Where the work went

A diagnostic baseline logged each update, forward solve and successful
rebuild. These instrumented runs are separate from the timings above.

| Input | Mean off-diagonal entries per update | Mean nonzeros after forward solve | Rebuilds | Time inside rebuilds |
| --- | ---: | ---: | ---: | ---: |
| cod105 | 1,013 | 1,020 of 1,028 | 71 | 2.749 s |
| assign1-5-8 | 119 | 156 of 167 | 689 | 0.066 s |

On `cod105`, the active matrix started with 16,120 entries on average.
The final factors averaged 152,373 off-diagonal entries. Across the
run, 1.18 billion numeric updates were accompanied by repeated scans
of columns totaling 1.31 billion entries before pivot removal. Scans
built and cleared a row-to-slot map for every affected column.

Once 128 to 1,024 columns remain and the shortest is at least a quarter
full, the solver borrows the previous transpose's row buffer. It assigns
compact indices to the remaining rows and maintains one map per active
column. The table uses at most 4 MiB. Sparse columns outside that regime
share one scratch map. Both paths preserve the same swaps and arithmetic
order. Row adjacency now uses CSR-width indices, and rebuilds reuse
busy rows, basis weights and upper-factor workspace. Parking a MILP
branch also reuses the current path to restore and replay intervals.

A generation counter for one scratch map took 3.68 s on `cod105` in
an exploratory run. A separate 16-bit table reached 3.36 s but needed
extra persistent storage. Dense update storage and paired forward solves
did little for `assign1-5-8`.

In a [separate threshold experiment](results/pivots/threshold.tsv),
`before` is the selected build and `after` lowers the minimum from
128 to 32 columns and the required density from 25% to 5%. Median
`assign1-5-8` time fell from 0.400 to 0.390 s in six pairs. The
lower threshold allows an index up to five times the size of the
active entries on a 64-bit host. It also raised [peak live memory](results/pivots/threshold-heap.tsv)
on this case from 2.49 to 2.57 MB, above the original 2.53 MB.
On `cod105` it raised peak live memory from 37.69 to 39.08 MB.
The selected threshold keeps peak memory below baseline on both inputs.

## Memory

[Allocation histories](results/pivots/heap.tsv) use macOS full stack
logging and count allocations under `pdlp`. Peak live bytes count
outstanding allocations in that scope. Process RSS, parser storage,
anonymous VM and allocator overhead are outside this measure.
MB values use decimal units.

| Input | Allocations before → after | Cumulative MB | Peak live MB |
| --- | ---: | ---: | ---: |
| cod105 | 230,197 → 171,413 | 279.49 → 186.38 | 39.56 → 37.69 |
| assign1-5-8 | 280,250 → 278,711 | 172.17 → 163.16 | 2.53 → 2.49 |

## Verification

Separate trace builds recorded pivot row, entering and leaving columns
and pivot value bits. At each successful rebuild they fingerprinted
the basis, ordered factor rows, diagonals and entry bits. The two logs
matched byte for byte on each input, with 5,491 pivots and 71 rebuilds
on `cod105`, and 27,889 pivots and 689 rebuilds on `assign1-5-8`.

The eight additional MIPLIB cases in the `extra` panel use eight nodes
and a 10 s guard. Only `eil33-2` closed the gap. These single pairs
check equivalence. The `shuffled` and `reverse` panels ran alongside
compilation and use two nodes with a 20 s guard. The first `cod105`
times rose by 4% and 12%, respectively. After compilation finished,
four alternating pairs per permutation gave these medians.

| cod105 row order | Iterations | Before (s) | After (s) | Reduction |
| --- | ---: | ---: | ---: | ---: |
| Shuffle seed 81 | 13,764 | 4.389 | 3.764 | 14.2% |
| Reverse | 15,684 | 6.268 | 5.375 | 14.2% |

Across all 30 pairs in the [full results](results/pivots/paired.tsv), status, objective, bound,
node count and iteration count matched within every pair. Every
returned point passed the check against the original MPS, with a
maximum measured violation of 1.42e-13. Row order changed the search
enough to outweigh the storage improvement. Reversing the rows raised
the iteration count by 42% on both builds.

A separate rational audit verified all 50,000 two-variable LPs at seeds
3,300,000 through 3,349,999. Maximum relative objective error was
7.52e-13 and maximum scaled violation was 3.37e-14. The maximum absolute
violation was 2.86e-6 at seed 3,318,223. This audit applies a scaled
1e-8 tolerance to LPs with large coefficients.

## Reproduction

Build each revision with the same command and save its executable
as `$before` or `$after`. Use the scripts from `6189069` or later.
The heap cases use the uncompressed MPS files
from the same manifest. The paired table joins solver output with the
maximum violation printed by the independent point checker.

```sh
mise exec -- cargo build --locked --release --features direct --bin jkopt
compare_milp_pivots() {
  mise exec -- uv run scripts/compare_miplib_root.py "$before" "$after" \
    --gap 1e-6 --iterations 10000000 "$@"
}
compare_milp_pivots --names cod105 --nodes 2 --seconds 60 --repeat 4
compare_milp_pivots --names assign1-5-8 --nodes 2500 --seconds 60 --repeat 6
compare_milp_pivots --nodes 8 --seconds 10 \
  --names pk1 mas74 glass4 timtab1 air05 bppc4-08 markshare2 eil33-2
for order in 81 reverse
do
  compare_milp_pivots --names assign1-5-8 cod105 --nodes 2 --seconds 20 --row-order "$order"
  compare_milp_pivots --names cod105 --nodes 2 --seconds 60 --row-order "$order" --repeat 4
done
mise exec -- python3 scripts/netlib_heap.py "$before" "$after" --milp-nodes 2 --only cod105.mps
mise exec -- python3 scripts/netlib_heap.py "$before" "$after" --milp-nodes 2500 --only assign1-5-8.mps
mise exec -- cargo build --locked --release --example audit_simplex
mise exec -- python3 scripts/check_small_lp.py target/release/examples/audit_simplex \
  --batch --point --start 3300000 --seeds 50000
```
