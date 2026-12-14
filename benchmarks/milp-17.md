# Milestone 17. Automatic decomposition and schedule cuts

The [paired sweep](results/milp-17-paired-m1-pro.tsv) compares
milestone 16 (`ed4a8ce`) with `8d25abf` on the same 178 cached MIPLIB
models. The 62 largest archives are excluded. These are development
results on an Apple M1 Pro with 32 GiB of RAM, one CPU thread, f64
and tolerance 1e-8. The solver uses matrix structure, bounds and costs.
It has no access to input names or published optima.

At 250 ms the new build retained all 14 prior proofs and added three,
a 21.4% increase in proof count. The [shifted geometric mean](milp-15.md)
of time to proof fell 1.92%. The 200× overall target remains open.
The 161 remaining timeouts each incur the entire budget.

| Metric | M16 | M17 |
| --- | ---: | ---: |
| Verified optima | 14 | 17 |
| Models with a verified point | 89 | 90 |
| Numerical stops | 0 | 0 |
| Shifted geometric mean time to proof | 230.516 ms | 226.080 ms |
| Median time to first point when found | 1.838 ms | 1.743 ms |
| Median gap on the 89 shared points | 43.34% | 33.92% |
| Total solver time | 41.442 s | 40.718 s |
| Total process time | 48.537 s | 47.851 s |
| Maximum peak RSS | 224.31 MiB | 225.53 MiB |

The new point was on `neos-3381206-awhea`. Among the 89 common
points, the cost improved on two, tied on 86 and worsened on
`comp07-2idx` from 293 to 309. Of 174 shared finite bounds, 13 improved
and 11 worsened. Both comparisons use 1e-8 relative or absolute
tolerance. Six gaps narrowed, 79 tied and four widened at 1e-8
absolute tolerance. The large change in median comes from a few
models crossing the middle of the distribution. Most gaps were
unchanged. Every exported solution passed its independent audit.

[Five additional pairs per model](results/milp-17-repeat-m1-pro.tsv)
with alternating run order revisited the poorer point and wider gaps.
The median objective on `comp07-2idx` moved from 308 to 309.
Median gaps widened slightly on `mcsched` (59.50% to 59.64%) and
`seymour1` (13.50% to 13.56%). On `seymour` both medians were 13.44%.
On `neos-3024952-loue` the gap narrowed from 78.50% to 78.41%.
The two builds complete different amounts of work under the same
deadline. These repeats leave small regressions to investigate.

## Proof time on the three new cases

In [five alternating pairs per model](results/milp-17-proof-m1-pro.tsv)
with a two-second limit, M16 timed out on all 15 attempts. M17
proved the optimum on all 15. Times below are M17 medians.

| Model | Optimum | Solver | Process |
| --- | ---: | ---: | ---: |
| `exp-1-500-5-5` | 65,887 | 0.421 ms | 12.693 ms |
| `lotsize` | 1,480,195 | 26.263 ms | 40.307 ms |
| `neos-3381206-awhea` | 453 | 0.184 ms | 12.734 ms |

In a [five-second comparison](results/milp-17-highs-m1-pro.tsv),
HiGHS 1.16.1 solved two of the three. On `lotsize` it reached the
time limit without a feasible point. jkopt solved it in 28.5 ms.
A timeout leaves the speed ratio unknown.

We repeated the two completed comparisons in [five alternating pairs
each](results/milp-17-matched-m1-pro.tsv). Both solvers reached the
published optima every time. Ratios divide the HiGHS median by the
jkopt median using unrounded measurements.

| Model | jkopt solver | HiGHS solver | Solver ratio | Process ratio |
| --- | ---: | ---: | ---: | ---: |
| `exp-1-500-5-5` | 0.402 ms | 2,812.036 ms | 6,987× | 248× |
| `neos-3381206-awhea` | 0.173 ms | 697.847 ms | 4,032× | 66× |

Solver time excludes parsing. Process time includes the Rust CLI
or Python highspy worker startup and MPS reading. The independent
audit runs separately. These two models were selected for their
structure and successful proofs. The ratios apply only to them.

### A packing certificate

On `neos-3381206-awhea`, 475 interchangeable bins each have capacity
100. Four item types weigh 45, 36, 31 and 14. The [pattern master](../docs/architecture.md#interchangeable-knapsacks)
reduces 2,375 variables and 479 constraints to 12 maximal pattern
counts and five constraints. It proves optimality in three LP calls
and six iterations.

A short independent certificate assigns prices 2, 2, 1 and 0 to
these item types. No bin can hold more than four units of price.
For example, two items priced at two leave at most 28 units of
capacity, too little for an item priced at one. One item priced at
two leaves room for at most two priced at one. The required price is
`2 × 97 + 2 × 610 + 395 = 1809`. The minimum bin count is therefore
at least `ceil(1809 / 4) = 453`. The exported solution uses 453.

### Production certificates

The [production pass](../docs/architecture.md#coupled-production-paths)
finds five paths with 50 stages on `exp-1-500-5-5` and five with 120
stages on `lotsize`. In both models at most one path can produce at
each time. On `lotsize` each path can also use at most 12 reverse
links. Keeping those limits inside each path matters. Dropping them
in a separate prototype yielded a lower bound of only 858,696.

The [independent checker](../scripts/check_decomposition.py) uses
HiGHS to read the pinned MPS files. It checks the packing inequality
on every feasible single-bin combination. On the production models
it checks the balance, setup and quota rows and uses a separate set
of integer slot prices obtained in a prototype. It enumerates the
intervals and sources directly, without jkopt's shared prefix minima.
The benchmark runner separately checks every exported primal point.

[Seven alternating trials](results/milp-17-layout-m1-pro.tsv) isolate
the change from `1acd655` to `8d25abf`. Storing right endpoints
contiguously and recovering minimizing sources after the cost pass
reduced median solver time on `lotsize` from 46.877 to 27.052 ms
(1.73×). The smaller model went from 0.432 to 0.407 ms. Both versions
took 61 LP calls and 1,247 iterations on `lotsize`, six calls and 24
iterations on `exp-1-500-5-5`. These runs used 200 calls, one million
iterations and two seconds as limits.

## Reproduction

Follow the [cache instructions](milp-11.md#reproduction) for the 178
names. Save the two release binaries as `.cache/before` and
`.cache/after`. For the layout comparison also build `1acd655` as
`.cache/strided`. Use milestone 17 scripts throughout.

```sh
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/check_decomposition.py
uv run scripts/compare_miplib.py .cache/after --baseline .cache/before \
  --seconds 0.25 --wall 8 --names $(cat .cache/milp-11-names) > .cache/paired.tsv
python3 scripts/report_miplib.py .cache/paired.tsv --names $(cat .cache/milp-11-names)
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 100000000 --seconds 0.25 --repeat 5 \
  --names comp07-2idx mcsched neos-3024952-loue seymour seymour1
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 100000000 --seconds 2 --repeat 5 \
  --names neos-3381206-awhea exp-1-500-5-5 lotsize
uv run scripts/compare_miplib.py .cache/after --seconds 5 --wall 15 \
  --names neos-3381206-awhea exp-1-500-5-5 lotsize
uv run scripts/compare_miplib_root.py .cache/strided .cache/after \
  --nodes 200 --iterations 1000000 --seconds 2 --repeat 7 --names lotsize exp-1-500-5-5
```

The five-pair comparison calls the same benchmark driver with the
trial number controlling which solver starts first.

```sh
uv run --with highspy==1.16.1 --with numpy==2.5.5 python - <<'PY'
import csv
import sys
from pathlib import Path

sys.path.insert(0, "scripts")
from compare_miplib import FIELDS, MANIFEST, compare

out = csv.DictWriter(sys.stdout, [*FIELDS, "trial"], delimiter="\t", lineterminator="\n")
out.writeheader()
with MANIFEST.open() as source:
    for row in csv.DictReader(source, delimiter="\t"):
        if row["name"] in {"exp-1-500-5-5", "neos-3381206-awhea"}:
            for k in range(5):
                for r in compare(row, k, Path(".cache/after").resolve(), 5., 15., 256 << 20):
                    out.writerow(dict(r, trial=k + 1))
PY
```
