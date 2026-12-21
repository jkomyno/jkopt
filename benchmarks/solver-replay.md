# Sparse LPs, schedule packing and unbounded LPs

These local CPU replays follow [the M5 Pro study](speed.md). The reference
build is `966cf7b`. The trials used Rust 1.100, release or bench builds with
`direct`, and one solver thread. Times exclude file parsing and external
verification. The trials measured LP ordering (`e207145`), anchor recovery
(`9961cc5`) and schedule packing (`d250216`) separately. Some replays
overlapped compilation or other checks, so small timing differences
deserve little weight.

## Sparse LPs

On [five alternating rounds](results/solver-replay/dfl001.tsv) at
`1e-8`, both jkopt builds took 32 Newton steps on `dfl001`. The new build
was **1.71× faster**. HiGHS-IPM remained 1.30× faster than the new build
and more accurate. The comparison recomputed residuals from the original
model and exported solutions. Reference error is reported separately.

| Solver | Median s | Primal | Dual | Gap | Relative objective error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Previous | 1.3884 | 3.91e-13 | 2.35e-11 | 6.96e-10 | 1.20e-9 |
| New | 0.8108 | 3.45e-13 | 2.26e-11 | 6.39e-10 | 1.13e-9 |
| HiGHS-IPM | 0.6242 | 7.99e-14 | 1.64e-16 | 3.25e-14 | 6.20e-14 |

A [single tighter replay](results/solver-replay/dfl001-tight.tsv) at
`1e-9` took 1.490 and 0.863 s. The gap fell from 5.01e-11 to 2.06e-11,
and primal error rose from 3.37e-14 to 3.58e-14. All three solvers passed.

The augmented factor had 2,232,992 entries. Forming a Schur complement
with the same minimum-degree strategy barely changed this count.
Recursive graph separators reduced it to 1,310,981. Allowing more fill
when merging adjacent blocks took it to 1,364,224 and improved the median
from 0.841 s to 0.811 s. The solver keeps the original symbolic analysis
and allocates the full numeric factor only on fallback. A forced failure
test checks that the original equations can still produce a direction.

[macOS allocation tracing](results/solver-replay/heap.tsv) attributed
115,318 → 103,214 allocations, 3.089 → 2.509 GB cumulative bytes and
46.34 → 35.23 MB peak live bytes to stacks containing `pdlp`. The last
figure fell 24%. This is scoped heap traffic. It excludes anonymous VM
regions and allocator overhead. Dense matrix products inside the sparse
factorization still account for most cumulative allocation volume.

- The [91-case Netlib sweep](results/solver-replay/netlib.tsv) used a 3 s
  cap. Both builds verified 91/91 and met the reference error target.
  The other 90 models kept the same maximum residual. HiGHS-IPM passed
  89/91, missing primal tolerance on `grow22` and `greenbea`.
- On [five permutations](results/solver-replay/order.jsonl) of `dfl001`,
  the previous LP path passed one and the new path passed all five in
  0.861–1.410 s. The trace harness used the earlier speed study's saved
  worker as the control. To regenerate the MPS inputs, use
  `trace_solvers.permutations(root, "dfl001", "dfl001", 5, start_seed=400)`.
  Run each through the `trace` LP worker in automatic mode and call
  `trace_solvers.verify` on the exported point.
- The [Maros regression sweep](results/solver-replay/maros.tsv) retained
  133/138 at `1e-6` and 1.8 s. The five timeouts were `boyd2`,
  `cont-201`, `cont-300`, `cvxqp1_l` and `cvxqp3_l`.

## Unbounded LPs

The [HSD replay](results/solver-replay/hsd.tsv) retained all 41 earlier
proofs and added two. The 41 previously verified MIPLIB relaxations
received their original 30 s limit. The 19 prior timeouts received 3 s
each, matching [the short diagnostic](results/speed/hsd.tsv). Two workers
ran the `trace` harness with `JKOPT_METHOD=hsd`, `relaxation`, tolerance
`1e-4` and zero repeat window. A claim counts only when the Rust certificate
verifier accepts it on the original problem and it matches the dataset
label. These individual benchmarks were not formalized in Lean.

- On `shipsched_ub`, 1,132 rows still failed replay after private-column
  repair. A move on a shared column is now accepted only after checking
  every affected row. The complete proof passed in 0.361 s.
- On `neos6_ub`, tightening only sufficiently wide inequalities during
  phase I left room to round on a grid with spacing 2⁻³². Equalities
  retained their original right-hand sides. The proof passed in 0.436 s.
- The remaining 17 timeouts comprise eleven unbounded and six infeasible
  models. No direction by itself counts as an unboundedness proof.
  Infeasibility of a tightened auxiliary problem cannot certify the input.

## Fleet scheduling

The [replay](../scripts/replay_fleet.py) used 12 slots per vehicle, a
250 ms solver limit and a `1e-6` target. Each seed produced two MPS files
with identical coefficients in opposite row and column orders. The
script alternated builds, audited schedules against physical constraints
and recomputed costs. HiGHS supplied the reference optima. Every new
optimal cost and reported bound also agreed with the reference within
`1e-6`. This is reference agreement and primal checking. No independent
optimality certificate was replayed for these MILPs.

| Vehicles × jobs | Runs | Optimal within limit, old → new | Total solver s, old → new | p99 ms, old → new |
| --- | ---: | ---: | ---: | ---: |
| [4 × 18](results/solver-replay/fleet4.tsv) | 200 | 196 → 200 | 1.027 → 0.024 | 250.0 → 1.40 |
| [5 × 24](results/solver-replay/fleet5.tsv) | 2,036 | 2,021 → 2,036 | 7.280 → 0.435 | 180.9 → 2.81 |
| [6 × 30](results/solver-replay/fleet6.tsv) | 400 | 389 → 400 | 3.548 → 0.433 | 250.0 → 8.89 |
| All | 2,636 | 2,606 → 2,636 | 11.855 → 0.892 | 250.0 → 3.61 |

Total solver time fell **13.3×**, largely from eliminating long searches.
Median time moved from 55.5 to 52.4 µs. All new runs finished without
branch-and-bound, up from 2,562. The slowest took 120.3 ms. Percentiles
use nearest rank and include timeouts. The previous build reported
optimal on reversed 7769 after 253.8 ms, so it missed the deadline.

Seeds 8301–8400 on six vehicles and 8401–8500 on five were reserved for
confirmation after tuning. Across those 400 runs, on-time optima
rose from 397 to 400, p99 fell from 183.0 to 2.95 ms, and median time
moved from 64.5 to 63.4 µs. All other seeds were used for development or
seen before final tuning. The two orders test sensitivity to presentation
and are not independent models.

For fixed-charge assignments, the pooled load calculation gives a lower
bound. A failed short search now rotates placement order. Fully explored
cheaper profiles can be skipped. On difficult profiles the solver lists
job subsets that fit each machine's exact load and slot conflicts.

For any signed integer job prices, a schedule has to collect the sum of
all selected job prices exactly once. If even the sum of the machines'
individual maximum earnings falls short, that profile is impossible.
Changing the prices guides the search. Rejection requires a strict integer
inequality on complete lists. The next profile can reuse prices, but has
to recompute every maximum. At most 16 machines can select a job, so each
round changes its price by at most 15 in magnitude. The initial magnitude
is capped at 512, with 160 rounds and at most 64 jobs.

If the price test is inconclusive, an exact cover search tries disjoint
subsets and checks placements again with a shared slot mask. A cutoff
cannot establish infeasibility. Only completed lower price bands can
raise the inherited bound. The general branch-and-bound solver remains
available. Zero nodes in the data means the structured search finished
before branch-and-bound. It still did enumeration and search.

Checking only pairs of jobs missed conflicts on 7367 and 7644. Trying
larger search limits alone left 7310 open. On the six-vehicle test,
8236 needed several related price exclusions and 8278 exceeded the first
subset cap. Reusing prices, ordering the lists by decreasing size and
looking up the final complement helped. At 250 ms, the structured search
now gets up to about 167 ms, previously 25 ms. The allowance is the
larger of the old 10% and two thirds capped at 175 ms. This can leave
less time for general search if packing fails. The separate feasibility
pump budget is unchanged.

## Reproduction

Use frozen executables built with the `direct` feature. The comparison
scripts use the repository's cached inputs. Adjust the binary paths in
these commands for each build.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mise exec -- uv run scripts/compare_netlib.py --tier 2 --solvers before auto highs-ipm --before-binary "$old_netlib" --auto-binary "$netlib" --time-limit 3 --tolerance 1e-8
mise exec -- uv run scripts/compare_netlib.py --tier 2 --solvers before auto highs-ipm --before-binary "$old_netlib" --auto-binary "$netlib" --time-limit 3 --tolerance 1e-8 --only dfl001 --rounds 5
mise exec -- python3 scripts/netlib_heap.py "$old_netlib" "$netlib" --scope pdlp --only dfl001
mise exec -- uv run scripts/compare_maros.py --solvers jkopt --time-limit 1.8 --tolerance 1e-6
mise exec -- uv run scripts/replay_fleet.py "$old_cli" "$cli" --fresh 7301 7401 7601 7701 7801 7901 8001 8401
mise exec -- uv run scripts/replay_fleet.py "$old_cli" "$cli" --fresh-only --shape 4 18 12 --fresh 8101
mise exec -- uv run scripts/replay_fleet.py "$old_cli" "$cli" --fresh-only --shape 6 30 12 --fresh 8201 8301
```
