# Packing proofs, simplex updates and fixed-radius plates

The baseline is `e03464a` on an Apple M5 Pro, macOS, Rust 1.100, release
builds, one solver thread and binary64. The MILP CLI and CBLIB harness use
`direct`. The LP trace uses default features. These are development cases.
The changes apply to specific input structures and work budgets.

## MILP

The [packing comparison](results/packing-and-plates/cod105.tsv) uses
`e88ef3e` and the [assignment comparison](results/packing-and-plates/assign.tsv)
uses `e5016fd`. Both alternate build order with a 1e-6 gap target, a
60-second limit and independent checks of exported points. Solver and
process times are medians. The [heap samples](results/packing-and-plates/heap.tsv)
count allocations with a pdlp stack frame in macOS malloc history. They
exclude MPS parsing, anonymous VM and allocator overhead.

| Model | Node cap | Pairs | Solver ms | Process ms | Peak live MB |
| --- | ---: | ---: | ---: | ---: | ---: |
| cod105 | 2 | 5 | 3,632.66 → 3.84 | 3,644.84 → 15.31 | 37.69 → 1.18 |
| assign1-5-8 | 2,500 | 7 | 401.28 → 345.25 | 407.09 → 350.76 | 2.49 → 2.37 |

On `cod105` the old run spent 11,033 iterations reaching a node limit
with incumbent −12 and bound −18. The new proof closes the bound at −12
before simplex. This explains the 946× solver and 238× process ratios.
No general triangular solve speedup follows from this result.

For a uniform binary packing, the solver guesses distinct b-bit column
labels from shared rows. It explicitly checks that **every** pair at
Hamming distance below d shares an actual unit-capacity row. Here b is
11 and d is 6. Among s selected columns, each bit separates at most
s²/4 pairs. Summing distances gives ds(s−1)/2 ≤ bs²/4. Since b = 2d−1,
s ≤ 2d. The solver tries the origin and a cyclic orbit of b labels,
accepting only a full-size feasible witness on the original rows.
The [12 permutations](results/packing-and-plates/permutations.tsv)
shuffle rows, whole MPS column groups, or both using Python Random with
the listed seeds, rows first. All 12 exported points passed against the
original model. The Rust tests include a second family size, parity
rejection and incompatible row bounds.

For short dense basis updates, a contiguous coefficient vector saves
the row indices and permits direct access during a transpose solve.
Starting from a unit vector, only previous pivot rows can become nonzero.
Visiting these in sorted order preserves summation order. The rebuild
threshold counts retained nonzeros, excluding dense padding.
On `assign1-5-8` both builds used 34,197 iterations and returned 212
with bound 186.7853485051. Time fell 14%. Closing that gap remains open.

The [extra eight models](results/packing-and-plates/milp-controls.tsv)
and [two alternative row orders](results/packing-and-plates/row-order.tsv)
used eight nodes. All paired statuses, objectives and bounds agreed.
The iteration count differed on `timtab1` (69,517 versus 69,296) with
a time-limited heuristic. Two trials per extra model are insufficient
to resolve the small timing differences. Assignment incumbent quality
still varies across row orders.

## HSD

The [60 LP relaxations](results/packing-and-plates/hsd.tsv) use the
[earlier limits](recovery.md#lp-certificates) of three or 30 seconds,
two workers and 1e-4. The previous column records the
[original 50-proof panel](results/solver-progress/hsd.tsv).
Relative to the [55-proof repeat](results/recovery/quiet.tsv), HSD
recovered `ns1456591_ub` and retained all earlier proofs. The Rust
verifier accepted 39 infeasibility and 17 unboundedness certificates
on the original models. The [feasible controls](results/packing-and-plates/feasible.tsv)
passed all 154 independent Netlib checks at two tolerances. Every
iteration count matched the [earlier controls](results/recovery/feasible.tsv). The
feasible controls overlapped builds and are used for correctness only.

The missing witness on `ns1456591_ub` was a feasible starting point.
Two half-weight return trips can satisfy a visit partition while
balancing the flow. A greedy pass takes pairs with fewer additional
equalities first, then uses free columns for remaining equalities.
The solver checks the entire point and improving ray before reporting
unboundedness. The model now takes two pivots. The three-second
`atlanta-ip_if` control still passes.

| Timeout | Last unresolved step |
| --- | --- |
| 30n20b8_ub | The reduced 51-column direction missed exact cancellation. A separate feasibility trial also missed equalities. |
| dws012-02_ub | The six-column ray failed replay on the decimal coefficients as parsed into binary64. |
| atlanta-ip_ub | The ray passed. A zero-cost trial took 10,053 pivots and still left equality violations in the starting point. |
| eva1aprime6x6opt_if | No separating multiplier survived the original-model check within budget. |

## SOCP

The [41-model run](results/packing-and-plates/panel.tsv) compares
automatic selection at 1e-6 and 0.5 seconds. The
[tight run](results/packing-and-plates/tight.tsv) gives each grid 35
seconds at 1e-8. Both use the same [independent objective intervals](results/plates/bounds.tsv)
for the two builds, keyed by input hash. The final comparison tied
at **24/41** on the short panel and **8/8** at the tighter tolerance.
The [intermediate run](results/packing-and-plates/panel-intermediate.tsv)
gave 23/41 versus 24/41. Only `qssp90` differed. The baseline sometimes
finished its last step just before its internal cutoff.

The half-budget fallback discarded a nearly centered `qssp90` solution.
A full Newton step with both the smoothing term and estimated gap within
1% of the objective scale can now use three quarters of the wall time.
Half the iterations remain reserved for fallback. Original KKT checks
and the overall deadline still apply. In [five paired repeats](results/packing-and-plates/qssp90.tsv)
the baseline missed five times. The revised trial passed five times
with a median of 259.5 ms. A separate [400 ms comparison](results/packing-and-plates/qssp90-short.tsv)
on the final build gave 0/5 versus 5/5, median 257.1 ms for the new build.
That follow-up overlapped the radius controls. The results show greater
timing margin on this case. They do not establish another general panel win.

The [RSS samples](results/packing-and-plates/rss.tsv) measure the whole
`qssp180` harness under macOS `/usr/bin/time -l`. A first row scan counts
distinct ball and balance pairs and free-column links. A second fills
exactly sized arrays in sorted order. This removes a full transpose.
Across three alternating pairs, median peak RSS fell from 352.76 MB to
324.01 MB. Median solver time was 2.093 versus 2.088 seconds with
identical residuals at the printed precision and 25 iterations each.
Releasing the input string early had no measurable effect. A geometric
separator ordering raised RSS to 374 MB and was dropped.

Fixed positive radii are supported when the singleton defining each
head admits an exact quotient. Scaling the load and free coordinates by
the largest radius keeps the Newton equations invariant under a common
change of units. Both primal and dual coordinates are restored before
the KKT check. The [controls](results/packing-and-plates/controls.tsv)
include radius 0.25 and 3, row scaling and the existing rounded-coefficient
cases. Radius trials check the modified model, then divide the primal by
the common factor and apply the original interval. Rounded cases carry
no objective reference. All 11 existing checks passed on both builds.
The six new radius cases timed out at two seconds on the baseline and
passed on the final build. These variants do not add models to the panel.

## Independent bounds on the 180 grids

Both archive objectives fall outside the checked intervals in decimal
and binary64 arithmetic. The solver proposes witnesses. The Python audit
checks the algebra against each archived input separately from the solver.

| Model | Binary64 lower | Binary64 upper | Archive |
| --- | ---: | ---: | ---: |
| nql180 | −0.927728623355 | −0.927728619046 | −0.927643944230289 |
| qssp180 | −6.639610849686 | −6.639610841712 | −6.639113368495221 |

On `qssp180`, the third coordinates contain a right inverse. The audit
checks every coefficient of a two-step mixed forward difference,
including the truncated edges, with row scale of magnitude at least 1/8.
After dividing by that scale, summing over same-parity suffixes in both
directions cancels the differences. At most 180 × 90 terms contribute,
so the infinity norm of a right inverse is at most 129,600. This replaces
the dense inverse estimate in the [smaller-grid argument](plates.md).
The full rational residual and the dual ball supports still determine
the two bounds.

On `nql180`, the balance equations have the form Bp + at = 0 with
objective −t. Each triple (X,Y,Z) contributes a disk ((X−Y)/2,Z).
Unlike on the three smaller NQL grids, the load need not vanish.
Sparse elimination proposes a rational primal with t = 1 and prices y.
Integer replay checks every balance. Dividing by the largest disk norm
gives a feasible load. For each triple of prices (u,v,w) from Bᵀy,
the audit requires u + v = 0. The contribution then has magnitude at
most the norm of (u−v,w). Summing those bounds and dividing by the
negative load price aᵀy bounds −t below. Integer square-root ceilings
and outward decimal rounding keep both endpoints conservative.

## Reproduction

Build the release CLI with `mise exec -- cargo build --locked --release --features direct --bin jkopt`
and save each executable separately. For the two primary MILP comparisons use

```sh
mise exec -- uv run scripts/compare_miplib_root.py "$before" "$packing" --gap 1e-6 --iterations 10000000 --names cod105 --nodes 2 --seconds 60 --repeat 5
mise exec -- uv run scripts/compare_miplib_root.py "$before" "$updates" --gap 1e-6 --iterations 10000000 --names assign1-5-8 --nodes 2500 --seconds 60 --repeat 7
mise exec -- python3 scripts/netlib_heap.py "$before" "$packing" --allow-optimal --milp-nodes 2 --only "$models/cod105.mps"
mise exec -- python3 scripts/netlib_heap.py "$before" "$updates" --milp-nodes 2500 --only "$models/assign1-5-8.mps"
```

For LPs use the default-feature release `trace` harness with
`JKOPT_METHOD=hsd` and arguments `relaxation MODEL.mps LIMIT 1e-4 0 PROOF`.
Use a fresh proof path on each run. For conic cases use the
[plate replay commands](plates.md#replay), including the audit and controls.
The final LP and conic builds use `f76ee13`. The intermediate panel and
the five 500 ms `qssp90` repeats used the trial budget change before the
radius extension. To repeat the shorter comparison append
`--only qssp90 --rounds 5` and set `--time-limit 0.4` in the paired command.
