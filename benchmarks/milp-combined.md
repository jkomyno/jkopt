# Changing costs, units and variable origins together

The 24-model MILP sample passed all 27 combined rewrites at one
second per solve. [Audited coverage](results/milp/combined/passes.tsv)
rose from 638 to 648 out of 648. The supplied checks rose from
611 to 621. Each pass contains 17 optima and seven infeasibility
decisions. The difference between scores is the [reference value
of `ic97_potential`](milp-sample.md#why-the-scores-differ). The same combination still
causes timeouts on the wider panel.

## What changes

The [runner](../scripts/check_milp_forms.py) moves costs across
equalities, shifts switches and wider variables, reverses signs,
scales and splits rows and adds redundant rows. It introduces
slacks for all inequalities, writes the price as an equation and
moves some terms to copies in different units. Orders also change.
Across 648 trials this produced 133,713 copies, 42,312 transfers
and 50,102 shifts of variables other than switches.

The runner checks the inverse changes with rational arithmetic and
tests returned points in both coordinate systems. A [negative
control](../scripts/test_check_milp_forms.py) changes the final
price after combining the transformations. It must fail the model
comparison.

Two interactions caused the missed results.

- A bill can charge for both bounded purchases and free subtotals.
  When only the total has a price, the [copy reduction](../src/pdlp/milp/reduce/aliases.rs)
  considers that price when choosing which free unit to keep. This
  leaves the original domains on bounded and integer terms.
- Moving several origins to zero can require rounding a price
  equation. Eliminating the total first can allow every surviving
  constant to be represented exactly. The [solver](../src/pdlp/milp/units.rs)
  retries the shift after projection. If reversing a switch would
  still round the offset, canceling equality prices can expose
  another exact representation. The same row, price and gap
  checks apply after expansion.

## Sample with a one-second limit

| Orders | Pairs | Supplied checks | Audited checks | LPs | Pivots |
| --- | ---: | ---: | ---: | ---: | ---: |
| [First six](results/milp/combined/combined.tsv) | 144 | 134 → 138 | 140 → 144 | 53,450 → 50,489 | 1,197,472 → 1,042,407 |
| [Nine more](results/milp/combined/further.tsv) | 216 | 203 → 207 | 212 → 216 | 79,451 → 75,861 | 1,773,478 → 1,607,166 |
| [Twelve fresh](results/milp/combined/fresh.tsv) | 288 | 274 → 276 | 286 → 288 | 102,584 → 101,390 | 2,254,078 → 2,195,668 |

The last twelve orders were held until the solver changes were
committed. The ten recovered timeouts were six on `qnet1`, three
on `neos-480878` and one on `neos-3627168-kasai`. Total LPs fell
3.29%, pivots 7.27%, instructions 22.91% and solve time from 40.48
to 30.12 seconds. The gains were concentrated. Instructions rose
in 334 pairs. [Fixed-budget replays](results/milp/combined/heap-extra-leaves.tsv)
confirmed three pivot increases.

| Model | Order | LPs | Pivots |
| --- | ---: | ---: | ---: |
| `qnet1` | 81459237 | 154 → 85 | 6,837 → 8,935 |
| `qnet1` | 334915681 | 93 → 154 | 7,653 → 19,329 |
| `dell` | 152383842 | 1 → 1 | 273 → 286 |

On the [50 earlier passes](milp-conversions.md#paired-checks-on-the-full-panels)
all results, residuals, LPs and pivots matched. Both builds used
421,149 LPs and 8,914,326 pivots. Solve time was 52.43 seconds
before and 52.38 after. Instructions changed by less than 0.01%.
On 12 independent generator panels at a one-LP limit both builds
matched all 466 optima and six infeasibility decisions before the
first LP.

## Compact panel

| Budget and layout | Pairs | Supplied checks | Audited checks |
| --- | ---: | ---: | ---: |
| [Original, one second](results/milp/combined/compact.tsv) | 216 | 183 → 183 | 195 → 195 |
| [Combined, one second](results/milp/combined/timed-compact-combined.tsv) | 72 | 53 → 54 | 56 → 57 |
| [Combined, 64 LPs](results/milp/combined/compact-combined.tsv) | 216 | 144 → 146 | 153 → 155 |

The same seven models timed out on each original round. Four
bounds strengthened, eight weakened and nine tied. On the combined
layout `neos-480878` recovered. The seven timeouts were joined
by `enlight8`, `enlight_hard`, `markshare_4_0`, `neos-4954672-berkel`,
`neos-5140963-mincio`, `neos-911970`, `noswot` and `pigeon-08`.
Two bounds strengthened and four weakened by more than `1e-8`.
The incumbent on `neos-4954672-berkel` worsened from 4,105,422
to 4,463,148. The other incumbent objectives held.

Across 70 distinct LP limits from pairs where both builds timed
out, replays without a deadline matched on status,
objective, bound, residual, LPs, pivots and peak bytes. Nine used
more allocations. At 64 LPs, two more `qnet1` trials closed and
61 trials reached the limit. The five other pivot differences
[disappeared without a deadline](results/milp/combined/heap-extra-pivots.tsv).
The [216 short](results/milp/combined/short.tsv) and [three longer](results/milp/combined/closed.tsv)
controls kept the same results and work counts.

## Allocations

Each [allocation probe](results/milp/combined/allocations.tsv)
ran twice with the same LP limit and no time limit. Repeats matched
byte for byte. Requested bytes include reallocations. Peak is the
largest number of bytes live at once in any one solve.

| Combined models | Pairs | Requests before → after | Bytes before → after | Peak bytes before → after |
| --- | ---: | ---: | ---: | ---: |
| [Sample, 128 LPs](results/milp/combined/heap-combined.tsv) | 192 | 492,118 → 259,111 | 1,702,745,122 → 682,555,386 | 21,114,833 → 17,977,704 |
| [Compact, 64 LPs](results/milp/combined/heap-compact-combined.tsv) | 144 | 590,514 → 525,875 | 2,157,667,509 → 1,705,366,003 | 21,249,772 → 18,267,424 |
| Independent models, one LP | 472 | 62,205 → 62,205 | 67,202,771 → 67,202,771 | 557,816 → 557,816 |

Among the 336 sample and compact pairs, 62 requested more bytes
and eight had higher peaks. None used more LPs. The sample gained
eight checked optima at 128 LPs and the compact panel gained three
at 64 LPs. The 363 earlier probes had identical allocation counts,
requested bytes and peaks.

## Reproduce

On January 2 the runs used one Apple M5 Pro CPU thread, binary64,
release builds with `direct` and no GPU. Tolerance was `1e-8`.
Instructions and cycles include the full CLI process. Solve time
excludes parsing and export. Some checks ran concurrently.

The [run list](results/milp/combined/runs.tsv) and [digests](results/milp/combined/binaries.sha256)
compare `0d5b29d3` with `fa190c41`. Follow the [build instructions](milp-windings.md#reproduce-the-comparison)
and use the later runner to reproduce both sides.

```sh
mise exec -- uv run --no-project scripts/check_milp_forms.py \
  "$AFTER/jkopt" --baseline "$BEFORE/jkopt" \
  --panel sample --form combined --orders 146519173
mise run bench-test
```
