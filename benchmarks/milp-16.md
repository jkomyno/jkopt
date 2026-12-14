# Milestone 16. Proving optimality with less search

Compare milestone 15 (`0272eed`) with `cdca483` on an Apple M1 Pro
with 32 GiB of RAM. Both builds use one CPU thread, f64 and tolerance
1e-8. All times below are local. The inputs informed development.

## A 17-assignment proof

On `chromaticindex512-7`, both builds found a point of cost four.
The question is whether three could suffice. The model has 36,864
binary variables and 33,791 constraints. A subset of just 17 assignment
rows and their capacity constraints rules out every choice of three
switches. Deleting the other assignments can only relax the model.

The [solver](../docs/architecture.md#matching-lower-bounds) finds a
conflict subgraph from the matrix and checks its conflicts across all
alternatives. The [independent replay](../scripts/check_matching_proof.py)
reads the pinned MPS with HiGHS and enumerates the choices in the
17 rows directly. It checks all four triples of switches and confirms
that enabling all four switches makes the subset feasible. The benchmark
runner checks the exported solution against the full MPS.

[Five alternating trials](results/milp-16-proof-m1-pro.tsv) gave each
build five seconds. The earlier build timed out every time with bound
three and median 37,453 simplex iterations. The new build proved four
in presolve on every run, with zero LP calls. Median solver time was
14.369 ms and median process time was 79.846 ms. The five-second
budget is 348× the new median solve time. The baseline's actual
time to proof remains unknown.

In a [separate five-second comparison](results/milp-16-highs-m1-pro.tsv)
on this model, HiGHS 1.16.1 reported a time limit after 5.515 s and
returned no point. jkopt proved the optimum in 14.040 ms. This single
comparison says little about relative performance on other models.

## The general search

Each probe solves a child relaxation with its own bounds. Keeping the
two [directional bounds](../docs/architecture.md#parallel-probes-and-packed-relaxations)
can save an LP solve when the incumbent improves. In the
[regression test](../src/pdlp/milp/branching.rs), the LP minimizes
`|x − 1/4| + |z − 1/4|` with two binary choices. Both builds spend
eight LP calls and 11 iterations finding a point of cost 0.5.
Milestone 15 stops with lower bound 0.25. Milestone 16 proves 0.5
because the pending sibling already has a checked bound of 0.75.

On models with an integer objective before the offset, jkopt can
also round a conservative [dual minimum](../docs/architecture.md#early-row-prices)
up to the next multiple of the cost GCD during search.

The [19-model diagnostic](results/milp-16-limits-m1-pro.tsv) uses the
milestone 12 selection with limits of 128 LP calls, 40,000 iterations
and six seconds. Both builds hit the node limit on 15 models and the
iteration limit on two. Both timed out on `glass-sc` and proved only
`neos-1122047`.

Three bounds improved and 16 matched. On `30n20b8` the lower bound
rose from 2.0462 to 3 at the same 34,677 iterations. On `binkar10_1`
it rose from 6,637.70 to 6,639.23 and on `mik-250-20-75-4` from
−60,295.75 to −60,222.75. Of 16 common points, only `supportcase26`
changed cost, improving from 2,130.33 to 2,126.09 at 14 extra
iterations. On `neos-1582420` the same bound and point took 10,701
iterations instead of 11,223.

Total solver time rose from 17.732 to 17.763 seconds. The new build
took longer on 15 of 19 inputs in this single pass. The extra bound
checks have a cost, and this run shows no general speed advantage.

## Overall efficiency

The [paired sweep](results/milp-16-paired-m1-pro.tsv) uses the same 178
cached models and [proof metric](milp-15.md) as milestone 15. The 62
largest archives are excluded. An unproved model costs the entire 250 ms
budget. The geometric mean uses a one-second shift.

| Metric | M15 | M16 |
| --- | ---: | ---: |
| Verified optima | 13 | 14 |
| Time limits | 165 | 164 |
| Numerical stops | 0 | 0 |
| Models with a verified point | 88 | 88 |
| Shifted geometric mean time to proof | 232.061 ms | 230.561 ms |
| Median time to first point when found | 1.946 ms | 1.934 ms |
| Median gap on the same 88 models | 39.092% | 39.086% |
| Total solver time | 41.696 s | 41.458 s |
| Total process time | 49.300 s | 48.915 s |
| Median peak RSS | 24.68 MiB | 24.68 MiB |
| Maximum peak RSS | 221.81 MiB | 224.11 MiB |

The new build kept all 13 prior proofs and added one. This lowered
the overall proof metric by 0.65%, far short of the 200× target.
Of 174 shared finite bounds, 24 improved and 10 worsened. Incumbent
costs improved on three inputs, tied on 81 and worsened on four.
Both comparisons use 1e-8 relative or absolute tolerance. Gaps
narrowed on 16, tied on 67 and widened on five at 1e-8 absolute
tolerance. Every solution export passed its independent check.

[Five alternating pairs](results/milp-16-repeat-m1-pro.tsv) retested
the six cases with a worse objective or a wider gap. Median objectives
matched on all six. Median gaps remained wider on two models. Both
completed fewer iterations at the median within the 250 ms budget.

| Model | M15 median gap | M16 median gap |
| --- | ---: | ---: |
| binkar10_1 | 12.075% | 12.055% |
| comp07-2idx | 100% | 100% |
| neos-4738912-atrato | 91.723% | 92.167% |
| neos-957323 | 5.819% | 5.819% |
| rail507 | 44.091% | 44.091% |
| seymour1 | 13.586% | 13.616% |

## Reproduction

Follow the [cache instructions](milp-11.md#reproduction) for the 178
names. Build each revision with the command below and save the two
binaries as `.cache/before` and `.cache/after`. Run the scripts from
milestone 16.

```sh
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/check_matching_proof.py
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 100000000 --seconds 5 --repeat 5 \
  --names chromaticindex512-7
uv run scripts/compare_miplib.py .cache/after --seconds 5 --wall 15 \
  --names chromaticindex512-7
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 128 --iterations 40000 --seconds 6 \
  --names $(tail -n +2 benchmarks/results/milp-12-limits-m1-pro.tsv | cut -f1 | sort -u)
uv run scripts/compare_miplib.py .cache/after --baseline .cache/before \
  --seconds 0.25 --wall 8 --names $(cat .cache/milp-11-names) > .cache/paired.tsv
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 100000000 --seconds 0.25 --repeat 5 \
  --names binkar10_1 comp07-2idx neos-4738912-atrato neos-957323 rail507 seymour1
python3 scripts/report_miplib.py .cache/paired.tsv --names $(cat .cache/milp-11-names)
```
