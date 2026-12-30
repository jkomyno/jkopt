# Splitting a column across two variables

On the frozen MILP sample, signed copies of decision variables reduced
the previous solver to 19 audited passes in 144 trials. Recovering the
shared decisions raised that to **144/144**. The unchanged supplied
references accepted **138/144**. Each of the six orders reached 3,942
on `ic97_potential`, the [integer optimum](milp-sample.md#why-the-scores-differ).

We compared `f31fae63` with `0a37088a` on December 30, 2026. Both release
builds used `direct`, one M5 Pro CPU thread, no GPU, one second per
invocation and tolerance `1e-8`. The runner alternated which solver
went first. Process instructions include parsing and export. Solver
time excludes them. The [run list](results/milp/copies/runs.tsv)
and [digests](results/milp/copies/binaries.sha256) identify the
commands and binaries, including the intermediate build `d12d27f5`.

## Sample

Each of the two rewrites used three seeds on the same 24 models.
All 102 new optimal points passed the independent feasibility check.
The largest residual was 1.59e-10 rounded up. The other 42 trials
agreed with the reference infeasibility classifications. These are
numerical results. The benchmark does not prove infeasibility in Lean.

| Across 144 paired trials | Previous | New |
| --- | ---: | ---: |
| [Copies alone](results/milp/copies/copies.tsv), audited passes | 11/72 | 72/72 |
| [Combined rewrite](results/milp/copies/mixed-copies.tsv), audited passes | 8/72 | 72/72 |
| Timeouts | 125 | 0 |
| Finishes before the first LP | 0 | 96 |
| LP relaxations | 917,221 | 65,939 |
| Simplex pivots | 8,752,828 | 1,152,726 |
| Retired instructions | 2,610.39 billion | 190.39 billion |
| Solver time | 127.24 s | 9.47 s |
| Longest solve | 1.012 s | 0.468 s |

The totals include timeouts. Among 144 pairs, 140 took less time
and fewer instructions. The four increases were infeasibility
checks on `dell` and `flugplinf`. The largest was `dell` with seed
683251, from 6.73 to 15.76 ms despite 56 fewer pivots. Nine trials
used more LPs and eight used more pivots.

Under a one-LP cap, [copies](results/milp/copies/single.tsv) and
[combined copies](results/milp/copies/single-mixed.tsv) each improved
from one to 18 audited passes out of 24. Across both, pivots fell from
96,297 to 10,944. Twelve pairs ran slower. One previous solve took
1.070 seconds. Six models still needed more than one LP in both forms,
`exp-1-500-5-5`, `timtab1`, `bienst2`, `flugplinf`, `neos-3610040-iskar`
and `qnet1`.

## How the solver recovers a decision

The [generator](../scripts/mps_forms.py) selects a third, rounded up,
of the original columns that occur at least twice. For each, it moves
a nonempty proper subset of entries to a new unbounded continuous
column `z`. A scaled equality requires `z = x` or `z = -x`. An entry can
be a cost or a row coefficient. The combined form first reverses and
translates selected binary variables, changes units and signs, splits
equalities, duplicates rows, adds some explicit slacks and puts the
objective in its own equation. Rows and columns are shuffled. The
sample gained between six and 586 columns from copying alone.

The [runner](../scripts/check_milp_forms.py) checks each definition
and eliminates it in rational arithmetic to compare the two models.
It checks each returned point in the rewritten model and again after
mapping back to the original. The solver receives the MPS file alone.

1. [Signed substitution](../src/pdlp/milp/reduce/aliases.rs) requires
   two equal coefficient magnitudes and an equality at zero. It composes
   signs before translating integer origins. Only free continuous
   coordinates can disappear. An inconsistent cycle leaves a restriction
   on the surviving column. An inexact sum cancels the reduction.
2. When several owners qualify, [the choice](../src/pdlp/milp/reduce/aliases/anchors.rs)
   favors separate terms and patterns of row membership already present
   in this problem. An integer owner can expose a hidden discrete choice.
   Other bounded columns and the equations linking them stay in the model.
3. The solver reuses a zeroed cost vector to merge one sparse row at a
   time. It allocates space for a projected solution when an incumbent
   exists. The original costs, bounds and integrality are checked again
   after restoring signed coordinates.

## Generated models

The first 1,792 trials use independently computed optima and a one-LP
limit. All new solves finished before the first LP. The previous build
used 606,367 pivots. In total the new build took 0.303 seconds of solver
time, down from 25.82. Retired instructions fell from 653.79 billion to
42.29 billion. Eight pairs used more instructions and two ran slower.
Presolve and discrete search still consume CPU time at zero pivots.

| Schedule or model | Copies | Combined |
| --- | ---: | ---: |
| [Eight families](results/milp/copies/general.tsv) including job windows and shortfalls | 16 → 256/256 | [20 → 256/256](results/milp/copies/general-mixed.tsv) |
| [Equipment replacement](results/milp/copies/renewal.tsv) | 6 → 384/384 | [3 → 384/384](results/milp/copies/renewal-mixed.tsv) |
| [Inventory](results/milp/copies/stock.tsv) | 0 → 128/128 | [0 → 128/128](results/milp/copies/stock-mixed.tsv) |
| [Transport](results/milp/copies/transport.tsv) | 4 → 128/128 | [4 → 128/128](results/milp/copies/transport-mixed.tsv) |

An intermediate build left five of these trials open. In a peak
schedule and four shortfall problems a continuous quantity could
represent the same column as an integer decision. Keeping the decision
visible recovered the five proofs. A separate comparison with this
intermediate build used fresh seeds for [job windows and seven other
families](results/milp/copies/fresh.tsv), [replacement plans](results/milp/copies/fresh-life.tsv)
and the two combined forms. Both reached 2,112/2,112 optima without an LP.

## Unchanged inputs and prior rewrites

Two repetitions in three [ordinary orders](results/milp/copies/sample.tsv)
and three [rewrites without copies](results/milp/copies/sample-mixed.tsv)
retained all 216 audited and 207 supplied passes. Both builds used
94,544 LPs and 1,674,281 pivots. Total solver time increased from 13.71
to 13.85 seconds. Retired instructions rose from 282.33 billion to
282.35 billion. In three additional rounds on the four slowest
models, 65 of 72 pairs were slower. Across [ordinary](results/milp/copies/repeat-sample.tsv)
and [combined](results/milp/copies/repeat-mixed.tsv) forms solver
time rose from 19.39 to 19.62 seconds with the same LP and pivot
counts. On ordinary `timtab1` trials the median rose from 407 to
416 ms.

## Allocation counts

We repeated each [allocation measurement](milp-coordinates.md#allocation-counts)
twice. The first six tables compare the previous and intermediate
solvers. The next six compare the intermediate and new solvers. Both
copies of every intermediate row match exactly. Each table also
reproduced byte for byte. The counts cover a solve after parsing on
one thread. Peak means the largest live allocation total in a single
trial. Sizes use decimal MB.

| Panel and LP cap | Trials | Allocations | Requested MB | Peak MB |
| --- | ---: | ---: | ---: | ---: |
| [Copies](results/milp/copies/heap-late-copies.tsv), 1 | 24 | 2,812,295 → 19,439 | 31,018.90 → 38.31 | 39.11 → 4.98 |
| [Combined](results/milp/copies/heap-late-mixed.tsv), 1 | 24 | 3,669,206 → 24,500 | 70,019.36 → 66.17 | 155.33 → 17.70 |
| [Generated](results/milp/copies/heap-late-generated.tsv), 1 | 128 | 1,879,832 → 8,756 | 18,933.73 → 6.02 | 13.73 → 0.21 |
| [Replacement](results/milp/copies/heap-late-renewal.tsv), 1 | 96 | 75,708 → 10,081 | 130.73 → 6.70 | 1.30 → 0.05 |
| [Transport](results/milp/copies/heap-late-transport.tsv), 1 | 128 | 74,505 → 27,182 | 25.74 → 10.67 | 0.15 → 0.05 |
| [Original](results/milp/copies/heap-late-original.tsv), 64 | 72 | 599,774 → 599,773 | 1,648.53 → 1,648.53 | 9.84 → 9.84 |

Some reductions come from avoiding LPs. Among the 48 copied sample
trials, four required more allocations. Requested bytes and peak usage
rose in three, `markshare2`, `timtab1` and `neos-3610040-iskar`.
Compared with the intermediate build, all 48 needed fewer allocations,
fewer bytes and less peak memory. Across the 72 originals both LP and
pivot counts matched throughout. The saving was one allocation of
5,008 bytes. Three peak totals fell and none rose.

## Wider controls

No previously accepted answer was lost within a paired comparison.
Scores below use the same one-second limit. Each of three ordinary
rounds returned the same counts.

| Form | Supplied, before → after | Audited, before → after | New timeouts | New numerical errors |
| --- | ---: | ---: | ---: | ---: |
| [Original](results/milp/copies/compact.tsv) | 53 → 53 | 57 → 57 | 15 | 0 |
| [Previous combined form](results/milp/copies/compact-mixed.tsv) | 41 → 41 | 43 → 43 | 28 | 1 |
| [Copies](results/milp/copies/wider.tsv) | 6 → 53 | 6 → 57 | 15 | 0 |
| [Combined with copies](results/milp/copies/wider-mixed.tsv) | 4 → 39 | 4 → 41 | 28 | 3 |

The two rows with 57 audited passes cover different sets.
With copies, `aligninq` closed at 2,713 in 862 LPs but `sp150x300d`
timed out with cost 69 and bound 41. The mixed copy form reported
numerical errors on `glass4`, `sp150x300d` and `sp98ir`. Rewriting
can change the search order and amplify small residuals.

Compared with the previous build on the same form, the timed gap
increased on `berlin_5_8_0`, `gmu-35-50`, `sp150x300d` and `sp98ir`
with copies, and on `sp150x300d` in the combined copy form.
On the unchanged models, median bounds weakened on `gen-ip002`,
`gen-ip054`, `mas74` and `mas76`. In the previous combined form,
five timed bounds weakened on `misc07`, `assign1-5-8`, `mas74`,
`mas76` and `neos17`.

At [64 LPs](results/milp/copies/fixed.tsv), objectives and bounds
matched for all 72 originals. We also replayed 15 originals and
five previous rewrites at higher fixed limits. Of the 20 bounds, 18
matched. At 3,000 LPs on [`neos17`](results/milp/copies/repeat-spread.tsv)
the gap fell from 15.99% to 15.91%. At 3,400 LPs on the
[combined `misc07`](results/milp/copies/repeat-mixed-small.tsv)
the gap grew from 30.68% to 34.16% and pivots rose from 69,616
to 92,889.

## Reproduce the comparison

Follow the [build and run instructions](milp-coordinates.md#reproduce-the-comparison)
using `runs=benchmarks/results/milp/copies/runs.tsv` and all three
revisions. To include Rust allocation counts, build `jkopt-heap` for
each revision. Rerun the heap rows and compare the tables byte for
byte. Use the same thread settings for the independent checks.

```sh
mise exec -- uv run --no-project --python 3.12 --with highspy==1.16.1 --with numpy==2.5.5 \
  python -m unittest discover -s scripts -p 'test_check_milp_forms.py'
mise run bench-test
```
