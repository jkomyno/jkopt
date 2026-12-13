# Milestone 11. Incumbents and bounds on 178 MIPLIB models

The [previous comparison](milp-10.md) found 84 feasible points but
many had no finite bound. This experiment measures two stages separately.
First it limits each jkopt build to one LP node and one iteration. Then
it gives the new build and HiGHS a 250 ms solve budget.

## Before the root LP finishes

The [paired diagnostic](results/milp-11-root-m1-pro.tsv) includes
presolve, primal heuristics and up to one simplex iteration. A bound
can come from the variable box, row prices or a combinatorial argument.
These numbers do not measure the value of a fully solved LP relaxation.

| Metric | Before | After |
| --- | ---: | ---: |
| Finite bounds | 19 | 165 |
| Bounds equal to zero | 7 | 50 |
| Feasible points | 71 | 72 |
| Points without a finite bound | 59 | 5 |
| Proven optima | 6 | 9 |
| Median solver time | 6.58 ms | 7.99 ms |

Of 150 improved bounds, 146 became finite and four tightened existing
bounds. No bound weakened. A finite bound can still be far from the
optimum. On `air05` the bound rose from zero to 19,543 against an
incumbent of 29,888. On `decomp2` the new bound of −160 is one unit
below the incumbent.

Of 71 shared feasible points, 24 improved, 46 were unchanged and one
worsened. The pass revisits [sparse exchanges](../docs/architecture.md#sparse-repair)
in different orders and keeps the best verified point. The dive deadline
still applies. The cost on `fast0507` rose from 220 to 222 in this run.
It was 220 in the separate 250 ms run.

## Fixed-charge networks

The [network pass](../docs/architecture.md#fixed-charge-networks)
reuses routes, can undo earlier shipments and charges cuts against the
fixed cost of each directed arc. The original MPS also constrains each
arc's capacity. All four points below passed the independent MPS check
with zero measured violation.

| Model | Earlier cost | New cost | New lower bound | Method |
| --- | ---: | ---: | ---: | --- |
| beasleyC3 | — | 762 | 698 | Directed cuts |
| mc11 | 52,143 | 11,765 | 11,594 | Directed cuts |
| p200x1188c | 119,347 | 15,078 | 15,078 | Directed Steiner tree |
| sp150x300d | 138 | 69 | 69 | Series and parallel reduction |

Both exact cases closed before the first LP. For the other two the
remaining gaps were 8.40% and 1.45%. The earlier costs here come from
the one-iteration diagnostic. In particular, the previous build
improved `sp150x300d` to 89 with the full 250 ms budget.

### Five repeated proofs

[Five trials per solver](results/milp-11-network-m1-pro.tsv) gave
both solvers five seconds each and a separate 15-second process limit.
Both proved both optima in every trial. Ratios divide the HiGHS median
by the jkopt median using unrounded times.

| Input | jkopt solver | HiGHS solver | Solver ratio | Process ratio |
| --- | ---: | ---: | ---: | ---: |
| p200x1188c | 1.513 ms | 494.656 ms | 326.9× | 34.8× |
| sp150x300d | 0.451 ms | 32.344 ms | 71.6× | 10.0× |

Process timing includes startup, parsing and output. The first jkopt
process for `p200x1188c` took 4.45 s, including 56.7 ms of solver time.
The raw results include that outlier. These speedups describe two
selected networks. They do not estimate performance on arbitrary MILPs.

## Full 250 ms budget

| Metric | [Previous jkopt](milp-10.md) | [New jkopt](results/milp-11-paired-m1-pro.tsv) | HiGHS 1.16.1 |
| --- | ---: | ---: | ---: |
| Feasible points | 84 | 85 | 65 |
| Accepted proofs | 10 | 12 | 2 |
| Median RSS | 24.55 MiB | 24.32 MiB | 73.28 MiB |
| Shifted time | 236.60 ms | 233.49 ms | 248.09 ms |

The previous column uses the recorded milestone 10 run. The new
comparison ran each solver once per model. The shifted geometric mean
uses a one-second shift and charges the full budget for every unaccepted
proof. HiGHS proved one infeasibility and one optimum. The numerical
stop on `glass4` remains unresolved in jkopt.

The new build returned 172 finite bounds, up from 96. Every feasible
point had a finite bound, compared with 28 missing bounds previously.
There were 36 zero bounds. Among the 84 common jkopt points, 28 improved,
54 were unchanged and two worsened. Of 51 points shared with HiGHS,
jkopt had a better objective on 24 and HiGHS on 23, with four ties at
1e-8 relative or absolute tolerance. That difference is too small to
establish a general lead.

### Regressions and repeatability

* The cost rose from 7,549.26 to 7,609.16 on `binkar10_1` and from
  1,877.91 to 1,940.78 on `supportcase26`. Both runs processed fewer
  LP nodes. With the earlier limits of 872 and 2,218 nodes and three
  seconds available, [both builds matched](results/milp-11-limits-m1-pro.tsv)
  on costs and bounds. This leaves the time-budget regressions open.
* In [five extra one-iteration runs](results/milp-11-repeat-m1-pro.tsv)
  on `fast0507`, the earlier build returned four points and the new
  build three. All returned points cost 220. Both builds can run out
  of time in their initial dive.

## Reproduction

The runs used an Apple M1 Pro with 32 GiB RAM, one CPU thread, f64
and tolerance 1e-8. The baseline is `a30eba8`, the new solver is
`9599507`. Build both with the command below and keep a separate
copy of the earlier executable at `.cache/before`. Use the current
scripts and the [pinned MIPLIB setup](milp-9.md#reproduction).

The workload contains every manifest archive up to 2 MiB compressed.
The cutoff selects 178 of 240 inputs. It is a size filter, and these
models have informed development. The comparison measures regression
performance on this hardware. It cannot establish a general speedup,
GPU performance or performance on the remaining 62 inputs.

```sh
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 - <<'PY' > .cache/milp-11-names
import csv
from pathlib import Path
cache = Path(".cache/benchmarks/miplib")
with open("benchmarks/miplib.tsv") as source:
    for row in csv.DictReader(source, delimiter="\t"):
        if (cache / (row["name"] + ".mps.gz")).stat().st_size <= 2 * 1024**2:
            print(row["name"])
PY
uv run scripts/compare_miplib_root.py .cache/before target/release/jkopt \
  --names $(cat .cache/milp-11-names) > .cache/root.tsv
uv run scripts/compare_miplib.py target/release/jkopt --seconds 0.25 --wall 8 \
  --names $(cat .cache/milp-11-names) > .cache/paired.tsv
python3 scripts/report_miplib.py .cache/paired.tsv --names $(cat .cache/milp-11-names)
```

The [root diagnostic](../scripts/compare_miplib_root.py) also enforces
a 250 ms solve budget, with a six-second process timeout. It checks
both builds against the pinned references and reads each exported
point through highspy. The [paired runner](../scripts/compare_miplib.py)
alternates solver order by manifest index. It verifies jkopt points
independently and uses HiGHS' own feasibility status for HiGHS points.
It checks both solvers' claims against the references. Timeouts keep
their feasible points. Proofs count only within the solve limit.

To repeat the network comparison, run the paired command five times
with `--seconds 5 --wall 15 --names p200x1188c sp150x300d`. For the
short repeatability test, pass only `--names fast0507` to the root
diagnostic five times.
