# QP coverage and remaining timeouts

All four previously missed quadratic programs passed independent checks.
The [paired continuous runs](results/solver-recovery/continuous.tsv) compare
the [scheduling build](solver-followup.md) with the new solver on an Apple
M5 Pro using CPU binary64, automatic method selection and release features
`direct,threads`. Some builds and tests overlapped. These models guided
development, so the times and rankings describe this run.

| Suite | Time target | Tolerance | Previous | Current |
| --- | ---: | ---: | ---: | ---: |
| Netlib LP | 2 s | 10⁻⁸ | 91/91 | 91/91 |
| Maros QP | 0.6 s | 10⁻⁸ | 134/138 | 138/138 |
| CBLIB cone | 0.5 s | 10⁻⁶ | 28/41 | 28/41 |

An additional 1,000 small LPs passed point verification. Each QP needed
optimal status, setup plus solve within budget and independent primal,
dual and gap residuals at or below tolerance on the original model.

| Recovered QP | Setup and solve | Relative gap | Method |
| --- | ---: | ---: | --- |
| boyd2 | 8.40 ms | 6.36 × 10⁻¹³ | Two moments per block with shared bounds |
| cont-201 | 25.80 ms | 2.29 × 10⁻¹² | Boundary control with grid refinement |
| cont-300 | 83.60 ms | 4.84 × 10⁻¹² | Boundary control with grid refinement |
| exdata | 191.28 ms | 7.05 × 10⁻¹³ | Zero-sum quadratic with absolute penalties |

The solver recognizes coefficient patterns and checks candidate solutions
against the original optimality conditions. On the 134 shared successes,
the median gap stayed at 8.86 × 10⁻¹⁵. On all 138 it was 1.36 × 10⁻¹⁴.
The gap on `cont-101` grew from 7.43 to 8.11 × 10⁻¹³ as runtime fell
from 307 to 4.72 ms.

137 objectives also matched the archive within 1%. For `liswet8` the
[separate rational check](../scripts/bound_liswet.py) enclosed the optimum
in [714.470059, 714.470060]. The manifest still lists 7144.7006.

The cone projection now handles cancellation, extreme norms and zero tails.
For products of balls the solver can retain an earlier iterate if it improves
the largest residual at timeout. On `qssp180` the gap fell from 91.37% to
5.64% but cone violation rose from 0.0866 to 0.1141. It still failed.
[Retries at 15 seconds](results/solver-recovery/cone-retry.tsv) verified
`qssp180` in 1.67 s and `nql180` in 3.57 s. The remaining 11 timeouts
include four structural models, five `joint_FC` cases and the primal and
dual `strictmin_2D_43` cases.

## Mixed integer results

The [one-second panel](results/solver-recovery/mip.tsv) used one thread,
rotating order and 10⁻⁸ tolerance. The MILP build preceded the last grid
and cone refinements. Of 72 models, 64 have known optima and eight are
infeasible. Acceptance requires a checked optimal or infeasible result
within budget. Infeasibility checks use reference agreement. The checker
does not replay the full search tree.

The gap divides the incumbent-to-bound distance by the larger of one and
the absolute incumbent, with negative roundoff floored at zero. Finite
medians include checked partial results at timeout, including small
deadline overruns. Shared medians use the intersection across all five
solvers. Missing-last medians assign infinity to missing or rejected gaps.

### Independently checked objectives

| Solver | Accepted / 72 | Finite / 64 | Median finite | Shared / 52 | Missing last / 64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| jkopt | 28 | 63 | 1.677% | 1.118% | 1.782% |
| Previous build | 27 | 62 | 1.782% | 1.121% | 2.239% |
| Gurobi 14.0.0 | 22 | 58 | 1.951% | 1.570% | 3.566% |
| HiGHS 1.16.1 | 13 | 55 | 8.920% | 8.869% | 15.093% |
| SCIP 10.0 | 13 | 54 | 9.379% | 9.379% | 22.264% |

jkopt led all three medians. Gurobi won more individual comparisons
on the 58 cases both could score, with 25 wins, 17 ties and 16 losses.
Against the previous build, jkopt improved 12 gaps, tied 43 and lost seven.

### Published objectives

The same runs give the following scores after restoring the
[published checks](results/solver-recovery/published-checks.tsv).
Gurobi leads when missing results rank last.

| Solver | Accepted / 72 | Finite / 64 | Median finite | Shared / 50 | Missing last / 64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| jkopt | 26 | 61 | 1.887% | 1.235% | 6.232% |
| Previous build | 25 | 60 | 2.239% | 1.238% | 6.244% |
| Gurobi 14.0.0 | 22 | 58 | 1.951% | 1.245% | 3.566% |
| HiGHS 1.16.1 | 13 | 55 | 8.920% | 8.869% | 15.093% |
| SCIP 10.0 | 13 | 54 | 9.379% | 9.379% | 22.264% |

The published objectives exclude both jkopt bounds on
[`noswot`](../scripts/bound_noswot.py) and
[`supportcase26`](../scripts/check_chain_schedule.py). The independent
checks give −41 and approximately 1745.124182346033 respectively.
The optional `--exact-references` flag applies the two corrections to
scoring for every solver. It checks the archive hash, model name,
status and development flag against the manifest. Solver inputs and
the default published references are unchanged.

### Changes and retries

* Pricing assignment overloads with a rounding error bound closed
  `neos-911970` at 54.76 in 102 ms. Its gap fell from 0.04835% to
  5.97 × 10⁻¹⁵ as a fraction.
* A tabu search over binary choices improved `aligninq` from 2741 to
  2713. Its one-second gap fell from 2.59% to 0.379%.
* On `neos-1396125`, route selection followed by LP load assignment
  found a first feasible solution at 3000.05907. Separate infeasibility
  certificates for one-vehicle relaxations raised the bound from
  about 1000 to 2000. The remaining gap was 33.33%.

Of the 44 one-second timeouts, 41 had checked points.
[Five-second retries](results/solver-recovery/mip-retry.tsv) closed
`aligninq` in 1.87 s and `qnet1` in 2.30 s.
[One-minute runs](results/solver-recovery/mip-long.tsv) on the three
cases without points confirmed infeasibility on `neos-2626858-aoos`
in 21.38 s. The solver still lacked an infeasibility proof on
`neos-2656603-coxs` and a feasible point on `pb-market-split8-70-4`.
The [52 unresolved cases](results/solver-recovery/remaining.tsv) include
39 MILPs with checked points but open bounds, the two cases above and
11 cone models. The list records the last attempted budget and the
largest of the primal, cone, dual and gap residuals for each cone model.
All retry scores are separate from the original tables.

## Reproduction

Follow the [build and sweep instructions](solver-audit.md#reproduction)
with the panel below. Add `--exact-references` to `compare_miplib.py`
for the independently checked run. To repeat the retries use
`--jkopt-only` and the names and limits in each retry file. For cones,
use `--solvers jkopt --time-limit 15 --only` followed by the case names.

```sh
mise exec -- uv run scripts/bound_noswot.py
mise exec -- python3 scripts/check_chain_schedule.py
panel=benchmarks/results/solver-recovery/mip.tsv
mise exec -- python3 scripts/report_miplib.py "$panel" --exact-references \
  --manifest benchmarks/miplib.tsv --manifest benchmarks/holdout.tsv \
  --manifest benchmarks/unseen.tsv --manifest benchmarks/transfer.tsv \
  --manifest benchmarks/difficult.tsv \
  --names $(awk 'NR>1 {print $2}' "$panel" | sort -u)
```

The scorer prints the results and exits with status 1. The checker
rejected a HiGHS solution on `ran14x18-disj-8` with violation
1.76 × 10⁻⁷. The independently scored run had no jkopt checker failures.

To replay the published table without timing a new run, replace
`reference`, `accepted` and `check` in a copy of the panel using the
ten rows in `published-checks.tsv`, keyed by model and solver. A dash
in that file denotes an empty check. Score the copy without
`--exact-references`.
