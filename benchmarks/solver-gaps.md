# Solver coverage and optimality gaps

On the second [72-model run](results/gap-repeat.tsv), jkopt had the
smallest median gap on the 46 models with a usable result from every solver.
**Gurobi led on each solver's usable results and when missing results ranked
last.** On the 55 models with usable gaps from both jkopt and Gurobi, jkopt
won 12, tied 19 and lost 24. On those 55, the median favored jkopt
(2.58% vs 4.88%). On the 56 jointly usable in the first comparison,
the median favored Gurobi (2.04% vs 2.36%).

## Mixed integer results

The [final alternating comparison](results/gap-paired.tsv) isolates
the change between jkopt builds. The median fell from **8.12% to 4.88%**
on the same 61 usable models, a 40% relative reduction. Fourteen gaps
improved, 36 tied and 11 worsened. Both builds had 25 accepted outcomes.
Counting missing results last, the median fell from 8.31% to 7.79%.
The other solvers ran in the separate comparisons below.

The panel uses the [same 72 models](results/choices-four.tsv) as the
previous comparison. Of those, 64 have a reference optimum and eight are
infeasible. Each solver used one thread, one second per model and a target
gap of 1e-8. These are development results. The three models discussed
below informed the implementation.

| Second run | Accepted / 72 | Finite gaps / 64 | Median finite | Median shared / 46 | Median missing last / 64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| jkopt | 24 | 59 | 8.02% | **2.23%** | 8.69% |
| Gurobi 14.0.0 | 19 | 57 | **4.88%** | 3.76% | **8.65%** |
| HiGHS 1.16.1 | 11 | 50 | 17.69% | 12.96% | 33.92% |
| SCIP 10.0 | 12 | 51 | 16.25% | 17.80% | 34.21% |

The [first comparison](results/gap-progress.tsv) uses the initially
measured competitors alongside the preceding jkopt build and a separate
run of the updated binary. The second run rotated all four solvers on
each model. Other builds ran during testing. The change in shared coverage
and timing between runs makes small differences unreliable.

| First comparison | Accepted / 72 | Finite gaps / 64 | Median finite | Median shared / 49 | Median missing last / 64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| jkopt before | 25 | 60 | 8.20% | 2.63% | 8.69% |
| jkopt after | 25 | 60 | 6.46% | **1.78%** | 8.23% |
| Gurobi | 21 | 58 | **2.19%** | 2.13% | **4.97%** |
| HiGHS | 12 | 54 | 10.40% | 8.92% | 18.34% |
| SCIP | 13 | 53 | 14.75% | 15.63% | 28.97% |

The [comparison harness](../scripts/compare_miplib.py) divides the
incumbent to bound distance by the larger of 1 and the absolute incumbent.
The [report](../scripts/report_miplib.py) floors negative roundoff at zero.
It excludes infeasible models from all three gap medians. Missing, rejected
and nonfinite gaps receive positive infinity in the last column. A solver
may still report a partial result when it reaches its time limit. The gap
columns include these final results, including deadline overruns.

Acceptance requires an on-time optimal or infeasible status and passing the
reference checks. These runs independently checked exported jkopt and Gurobi points.
They checked HiGHS and SCIP objectives and bounds against the reference.
The [next comparison](solver-audit.md) also checks HiGHS and SCIP points.
There is no independent replay of the full search trees. Both reports flag
the [disputed reference](milp-23.md#why-the-official-audit-fails) for
`supportcase26`. The rational checker gives 1745.1241823460325, while the
published value is 1745.123813. That result receives no credit.

### Where search improved

The table uses the first comparison. All three gains repeated in the
alternating run. The new incumbents agree with the published objectives.
Their remaining bounds leave the proofs open.

| Model | Change | Incumbent before / after | Bound before / after | Gap before / after |
| --- | --- | ---: | ---: | ---: |
| `neos-911970` | [Price assignment overloads](../src/pdlp/milp/overflow.rs) and exchange jobs | 57.50 / 54.76 | 23.26 / 54.73352 | 59.55% / 0.048% |
| `bppc4-08` | [Price period loads](../src/pdlp/milp/peak/interval.rs) and retry blocked jobs earlier | 60 / 53 | 51.59 / 52 | 14.02% / 1.89% |
| `neos-1430701` | [Release and refill activated quantities](../src/pdlp/milp/activation.rs) | −76 / −77 | −78 / −78 | 2.63% / 1.30% |

The overload bound caps the discount for each job at its minimum additional
cost after two jobs. A third or later job cannot improve a bin's discounted
cost. That makes checking singles and pairs sufficient for the lower bound
even when the full problem permits larger sets. The search for a point
uses two slots per bin. Failure to find a point never proves infeasibility.

### Search budget check

A [separate run](results/gap-capped.tsv) alternated the preceding and
updated builds on the 64 known optima. Each solve had a cap of 1,000
nodes and five seconds. Four earlier runs and three updated runs hit
the time limit. Equal node caps allow different amounts of work in
presolve, heuristics and the root relaxation.

Both builds returned 61 usable gaps. The median fell from 10.48% to
9.04%. Six gaps improved and three worsened by more than 1e-8.
On `timtab1` the incumbent worsened, and `neos-860300` timed out
in both builds. On `neos-3754480-nidda` both the objective and negative
bound improved. The smaller denominator increased the normalized gap.

## Continuous results

The [continuous runs](results/gap-continuous.tsv) used CPU release
binaries, double precision, automatic method selection and the
`direct,threads` features. The last column compares the independently
recomputed gaps on models passing in both builds.

| Suite | Time per model | Tolerance | Verified before / after | Median gap on shared passes |
| --- | ---: | ---: | ---: | ---: |
| Netlib tiers 1 and 2 | 2 s | 1e-8 | 89 / 91 of 91 | 8.26e-17 in both |
| Maros–Mészáros | 0.6 s | 1e-8 | 128 / 131 of 138 | 1.19e-12 in both |
| CBLIB | 0.5 s | 1e-6 | 24 / 28 of 41 | 7.19e-13 in both |

The LP changes recover `dfl001` and `greenbea` from the
[earlier regression](solver-precision.md). The ordinary primal residual on
`greenbea` is close to tolerance at 9.92e-9. A separate short run missed
`pilot87` on time. All 1,000 small LPs passed exported-point checks.

The QP changes recover `boyd1`, `q25fv47` and `qpilotno`. Of the 131
passing KKT checks, 130 also agree with the archived objective within
1%. On `liswet8` the [rational check](../scripts/bound_liswet.py)
encloses the optimum between 714.470059 and 714.470060. The archive
lists 7144.7006. The seven misses were `boyd2`, `cont-201`, `cont-300`,
`cvxqp1_l`, `cvxqp2_l`, `cvxqp3_l` and `exdata`.

The [dense cone solver](../src/pdlp/conic/dense.rs) recovers `nb`,
`nb_L2` and `nb_L2_bessel`. On `nb_L1`, eliminating 793 disjoint
equations reduces the dense system from 915 rows to 122. The recovered
point passed the original model checks with a gap of 1.90e-7.
Large sparse cone problems remain difficult.

## Independent binary blocks

The [eight-round run](results/block-milp.tsv) rotated the four solvers
on 256 independent blocks with six binary choices each. Enumeration
checks the optimal value of every block. All 32 points were feasible
with total cost −2496. Median solver times exclude parsing and export.

| Solver | Median ms | Time divided by jkopt time |
| --- | ---: | ---: |
| jkopt | 0.8105 | 1.0 |
| Gurobi | 2.9459 | 3.6 |
| SCIP | 16.4240 | 20.3 |
| HiGHS | 110.3684 | 136.2 |

This synthetic input rewards independent block detection. The measured
100× advantage over HiGHS applies only to this case.

## Replay

From the repository root, build the release CLI and run the structured
comparison with a local Gurobi license.

```sh
mise exec -- cargo build --locked --release --features direct,threads --bin jkopt
mise exec -- uv run scripts/compare_block_milp.py target/release/jkopt
```

Recompute the second report from the saved rows. The expected exit status
is 1 for the flagged reference. Use `gap-progress.tsv` for the first
report or `gap-paired.tsv` for the alternating comparison.

```sh
panel=benchmarks/results/gap-repeat.tsv
mise exec -- python3 scripts/report_miplib.py "$panel" \
  --manifest benchmarks/miplib.tsv --manifest benchmarks/holdout.tsv \
  --manifest benchmarks/unseen.tsv --manifest benchmarks/transfer.tsv \
  --manifest benchmarks/difficult.tsv \
  --names $(awk 'NR>1 {print $2}' "$panel" | sort -u)
```

To rerun the four solvers, use the cached archives matching the five
manifests. Each command rotates solver order within a manifest.

```sh
panel=benchmarks/results/gap-repeat.tsv
for group in miplib holdout unseen transfer difficult
do
  mise exec -- uv run --with gurobipy==14.0.0 scripts/compare_miplib.py \
    target/release/jkopt --seconds 1 --search-stats --solvers highs scip gurobi \
    --manifest "benchmarks/$group.tsv" \
    --names $(awk -v m="$group" '$1==m {print $2}' "$panel" | sort -u) \
    > "$group.tsv"
done
```
