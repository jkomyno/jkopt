# Milestone 15. Root LP cost and numerical recovery

Compare milestone 14 (`160ec04`) and milestone 15 (`b186efd`) on an
Apple M1 Pro with 32 GiB RAM, one CPU thread, f64 and tolerance 1e-8.
The overall target is 200× lower time to a verified proof across the
178 cached MIPLIB models. Use the same shifted geometric mean as in
[milestone 14](milp-14.md). Add one second to each time, take the
geometric mean, then subtract one second. Charge the full 250 ms
solve budget for each missing proof. A solver that returns early with
an error cannot gain speed by doing so.

## Result at 250 ms

The [paired sweep](results/milp-15-paired-m1-pro.tsv) measured **1.00025×**
on proof time. Both builds proved the same 13 optima. The new build
found one more feasible point on `glass4`. Every exported point passed
an independent check against the input MPS. The sweep includes models
used during development and excludes the 62 largest archives.

| Metric | M14 | M15 |
| --- | ---: | ---: |
| Shifted geometric mean time to proof | 232.049 ms | 231.991 ms |
| Models with a feasible point | 88 | 89 |
| Numerical stops | 1 | 0 |
| Time limits | 164 | 165 |
| Median time to first point when found | 1.894 ms | 1.841 ms |
| Median gap on the 88 shared points | 35.57% | 39.09% |
| Sum of observed solver times | 41.463 s | 41.699 s |
| Sum of process wall times | 48.795 s | 49.073 s |
| Median peak RSS | 25.26 MiB | 25.28 MiB |
| Maximum peak RSS | 242.55 MiB | 235.16 MiB |

A 200× improvement would require 1.160 ms. Even if 177 proofs took
zero time, a single timeout would give `1000 * (1.25^(1/178) - 1)`
or 1.254 ms. Reaching this target requires proving every model.
The main obstacle is the 165 missing proofs.

On the shared points, the objective improved on `pg5_34` and `rail507`
and tied on 86. Of 174 shared finite bounds, 15 improved and 10
worsened. Comparisons use 1e-8 relative or absolute tolerance.
Eight gaps narrowed, 76 tied and four widened at 1e-8 absolute
tolerance. A better feasible point alone cannot close a weak bound.

## Sensitivity to the time limit

[Five alternating pairs](results/milp-15-repeat-m1-pro.tsv) per model
retested the four wider gaps and `fiball` at 250 ms. The table shows
median relative gaps. The selected cases cannot estimate the effect
on the full sweep.

| Model | M14 | M15 |
| --- | ---: | ---: |
| bppc4-08 | 100.00% | 36.31% |
| mcsched | 60.45% | 59.56% |
| neos-3024952-loue | 79.45% | 89.09% |
| neos8 | 195.19% | 195.19% |
| fiball | 75.68% | 56.71% |

The regression persisted on `neos-3024952-loue`. Median iterations
fell from 3,965 to 3,908. At [exactly 3,900 iterations](results/milp-15-loue-m1-pro.tsv)
both builds returned 105,503 with bound 11,133 in all three pairs.
Median time increased from 266.632 to 280.582 ms. The cost of
reaching the same bound deserves further profiling.

## Fixed root work

[Five alternating pairs](results/milp-15-large-m1-pro.tsv) per model
limit the search to one LP solve, 17,000 iterations and four seconds.
The table reports median solver time in milliseconds. The 12,709
iterations on `30n20b8` finish the first LP and hit the node limit.

| Model | Iterations | M14 (ms) | M15 (ms) | M14 / M15 |
| --- | ---: | ---: | ---: | ---: |
| 30n20b8 | 12709 | 129.378 | 121.276 | 1.07× |
| fast0507 | 17000 | 1,740.258 | 900.729 | 1.93× |
| fiball | 17000 | 301.888 | 217.683 | 1.39× |
| rail507 | 17000 | 1,676.116 | 890.689 | 1.88× |

The geometric mean of the per-model speedups was 1.52×.
Both builds matched status, iteration count and printed objective
and dual values in every pair.

Simplex now reuses the transpose solve's row indices and orders
only the prefix of dual breakpoints it needs. In an [intermediate
comparison](results/milp-15-prefix-m1-pro.tsv) of `3767823` and
`56cd325`, selecting the prefix reduced the median on `fast0507`
from 1,743 to 906 ms. Those three pairs used the same limits.

A [separate comparison](results/milp-15-recovery-m1-pro.tsv) against
`cd18588`, before the embedding API, revisits the `fiball` slowdown
from milestone 14. At 17,000 iterations the median fell from 251.390
to 203.658 ms with unchanged objective 266 and bound 86.4361.

## Standalone simplex

[Five alternating pairs per relaxation](results/milp-15-lp-m1-pro.tsv)
use a smaller cap of 2,048 iterations. Times exclude MPS reading.
The two rail models have similar matrices.

| Model | Iterations | M14 (ms) | M15 (ms) | M14 / M15 |
| --- | ---: | ---: | ---: | ---: |
| 30n20b8 | 2048 | 20.607 | 19.512 | 1.06× |
| air05 | 2048 | 72.790 | 56.840 | 1.28× |
| binkar10_1 | 1667 | 21.230 | 21.389 | 0.99× |
| cod105 | 2048 | 835.014 | 836.789 | 1.00× |
| decomp2 | 2048 | 174.885 | 174.288 | 1.00× |
| fast0507 | 2048 | 145.127 | 82.776 | 1.75× |
| fiball | 2048 | 30.770 | 26.234 | 1.17× |
| glass-sc | 671 | 211.311 | 189.141 | 1.12× |
| mas74 | 250 | 0.262 | 0.246 | 1.07× |
| neos-1122047 | 2048 | 160.986 | 162.456 | 0.99× |
| rail507 | 2048 | 140.406 | 81.331 | 1.73× |

The geometric mean of the per-model speedups was 1.17×.
Both builds matched status, iteration count and printed objective
and dual values in every pair.

## Recovery on glass4

In the [five-second run](results/milp-15-glass-m1-pro.tsv) the
baseline stopped at node 93 with a numerical error and no point.
The new solver reached node 76,010 and stopped at the time limit.
The independent MPS check reported zero violation for its point
of cost 2,100,018,400. The lower bound stayed at 800,002,400.
The resulting 61.9% gap leaves substantial work to prove optimality.

The [new dive](../docs/architecture.md#exactly-one-alternatives)
chooses among disjoint alternatives before branching. The incumbent
can cap unbounded positive-cost variables. The solver also tries small
integer ratios when a noisy infeasibility ray fails verification and
rechecks the independent dual bound after a failed relaxation.
These changes preserve the existing proof tests.

## Reproduction

Follow the [cache instructions](milp-11.md#reproduction) for the 178
names. Build each version using the same command and save the two
release binaries as `.cache/before` and `.cache/after`. The benchmark
scripts should come from milestone 15.

```sh
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/compare_miplib.py .cache/after --baseline .cache/before \
  --seconds 0.25 --wall 8 --names $(cat .cache/milp-11-names) > .cache/paired.tsv
python3 scripts/report_miplib.py .cache/paired.tsv --names $(cat .cache/milp-11-names)
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1 --iterations 17000 --seconds 4 --repeat 5 \
  --names fiball fast0507 rail507 30n20b8
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000 --iterations 10000000 --seconds 5 --names glass4
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 100000000 --seconds 0.25 --repeat 5 \
  --names bppc4-08 mcsched neos-3024952-loue neos8 fiball
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1 --iterations 3900 --seconds 2 --repeat 3 --names neos-3024952-loue
# Save a release build of cd18588 as .cache/pre-embedding.
uv run scripts/compare_miplib_root.py .cache/pre-embedding .cache/after \
  --nodes 1 --iterations 17000 --seconds 2 --repeat 5 --names fiball
```

For the prefix comparison use three repeats and omit `rail507`.
For each standalone LP, decompress the pinned MPS and run both
builds with `solve FILE.mps --method simplex --relax --tolerance 1e-8
--threads 1 --iteration-limit 2048 --time-limit 3`. Run the baseline
first in trials 1, 3 and 5. Allow ten seconds per process.
