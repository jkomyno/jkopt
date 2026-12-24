# Solver audit against 0.1.4

The strongest coverage was on linear programs. The largest broad accuracy
gain was on quadratic programs. Integer search and second-order cones still
leave the most problems open within the time limits below.

## Ten weaknesses and what changed

| # | Failure mode | Change and check |
| ---: | --- | --- |
| 1 | A rounded product hid a unit of infeasibility next to a row side or cone offset of magnitude 10¹⁶. | Carry the dot product remainder through subtraction and cone translation. Test both the input point and its projection onto the variable bounds. |
| 2 | Quadratic products lost small terms in objectives, reduced costs and complementarity. | Carry the low terms through scaling and pricing. One regression recovers −0.5 where the previous result was −1. |
| 3 | Equal rounded objectives or overflow in the gap denominator could report zero. | Subtract compensated objective sums and rescale an overflowing denominator. Tests recover a gap near 5 × 10⁻¹⁷ and a separate gap of 1/21. |
| 4 | Independent LP rows with unbounded variable domains fell back to repeated simplex pivots. | Price the tight side, recover the balancing variable and check the point. Keep the fallback when the basis fails. |
| 5 | Off-diagonal curvature made sparse equality QPs expensive to factor. | Use a diagonal upper bound on curvature for selected wide Hessians. Keep the full quadratic in the update and the final check. Three large CVXQP models now pass. |
| 6 | Tight QP solves stopped as soon as the first point passed. | Allow up to three more polishing steps within the existing budget. They cost 142 extra iterations across 63 of the 131 shared passes. |
| 7 | Cone refinement could discard an acceptable point or take costly backtracking steps. | Keep the checked point, refine assignment prices inside a bracket and reduce smoothing more gradually in large linked systems. |
| 8 | Assignment repair overlooked private delays and shared peak loads. An interrupted peak search could leave a weak bound. | Price moves against the actual schedule, check the fixed LP and retain a bound from a smaller partition search. |
| 9 | Moving one event broke periodic time windows. | Shift dependent events together, recover the private period counts and accept strict improvements after checking every constraint. The move supplies no proof of optimality. |
| 10 | Two competitor adapters skipped independent point checks. | Export HiGHS and SCIP points and use the same checker as for jkopt and Gurobi. Include the old binary and peers in the same rotating order. |

## Mixed integer results

The panel contains 64 known optima and eight infeasible cases from five
manifests. Each solver used one thread with a one-second target per model
and a gap tolerance of 10⁻⁸. This is a development panel. Scheduling cases
influenced the changes.

In the [final run](results/solver-audit/mip-final.tsv) jkopt tied the
release for the smallest median on the 47 shared models. Gurobi led on
finite gaps and when missing answers ranked last.

| Solver | Accepted / 72 | Finite / 64 | Median finite | Shared / 47 | Missing last / 64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| jkopt | 25 | 60 | 3.52% | 1.30% | 6.67% |
| jkopt 0.1.4 | 25 | 60 | 6.37% | 1.30% | 8.20% |
| Gurobi 14.0.0 | 22 | 58 | 2.04% | 1.85% | 4.97% |
| HiGHS 1.16.1 | 12 | 52 | 11.36% | 8.94% | 21.49% |
| SCIP 10.0 | 13 | 52 | 11.47% | 13.95% | 25.30% |

The finite median fell 45% on the same 60 models as the release.
Twelve gaps improved, 34 tied and 14 worsened. In particular,
`csched010` fell from 46.41% to 27.55%, while `pk1` rose from 81.34%
to 83.72%. The largest gap, on `neos-3754480-nidda`, rose from 6,052%
to 6,288%. Its negative lower bound moved farther from the incumbent.
The middle two values for the new missing-last median were 5.29% on
`ic97_potential` and 8.05% on `mas74`.

On the 56 models with usable gaps from both jkopt and Gurobi, the
medians were 2.02% and 1.95% respectively. jkopt won 13, tied 19 and
lost 24. Against HiGHS, jkopt won 28, tied nine and lost 13 on 50
shared cases. Against SCIP it won 32, tied 13 and lost six on 51.

An accepted result has a checked optimal or infeasible status within the
limit. For known optima, the reported gap is the distance from the incumbent
to the bound divided by the larger of one and the absolute incumbent.
The [scorer](../scripts/report_miplib.py) floors negative roundoff at zero.
It includes partial answers and small solver deadline overruns. “Shared”
restricts the median to models with usable gaps from all five builds.
“Missing last” assigns infinity to every missing or rejected answer.

The [first](results/solver-audit/mip-1.tsv) and
[second](results/solver-audit/mip-2.tsv) runs preceded the timetable
change. The finite median dropped from 6.38% to 3.65% and from 6.27% to
3.38% against the release. Gurobi scored 3.96% and 2.04%. Gurobi led both
when missing results ranked last. The release had slightly lower medians
than the development build on the 46 and 48 shared cases. These shifts
show why a single median gives an incomplete picture.

All runs exclude the [disputed reference for
`supportcase26`](milp-23.md#why-the-official-audit-fails) from finite gaps.
In the first and final runs, the checker found a violation of 1.76 × 10⁻⁷
in the HiGHS solution to `ran14x18-disj-8`. A point check verifies feasibility
and objective. It cannot certify every branch-and-bound decision.

### Repeatable scheduling gains

[Five alternating pairs](results/solver-audit/scheduling.tsv) gave the
same result on every repetition of each case. Each incumbent passed the
independent checker. All three comparisons ended with an open bound.

| Model | Budget | Incumbent before → after | Bound before → after | Gap before → after |
| --- | ---: | ---: | ---: | ---: |
| `assign1-5-8` | 50 ms | 212 → 212 | 190 → 199 | 10.38% → 6.13% |
| `csched008` | 500 ms | 188 → 173 | 171 → 171 | 9.04% → 1.16% |
| `ic97_potential` | 500 ms | 4,210 → 4,118 | 3,868 → 3,868 | 8.12% → 6.07% |

At one second, both builds proved the optimum of 212 for `assign1-5-8`.
The updated timetable search reached 4,084 with a 5.29% gap. Gurobi
reached 3,958 with a 1.20% gap on that case.

## Continuous results

The [paired results](results/solver-audit/continuous.tsv) use CPU binary64
and the automatic method. Each median uses the same verified models on
both sides. These are ratios of cohort medians. An individual model may
show no change. The gap definitions and deadlines differ by family, so
pooling the families would obscure what improved.

| Suite | Limit | Tolerance | Verified before → after | Shared | Median gap before → after |
| --- | ---: | ---: | ---: | ---: | ---: |
| Netlib LP | 2 s | 10⁻⁸ | 91 → 91 of 91 | 91 | 8.28 × 10⁻¹⁷ → 8.28 × 10⁻¹⁷ |
| Maros–Mészáros QP | 0.6 s | 10⁻⁸ | 131 → 134 of 138 | 131 | 1.22 × 10⁻¹² → 5.89 × 10⁻¹⁵ |
| CBLIB SOCP | 0.5 s | 10⁻⁶ | 27 → 27 of 41 | 27 | 5.02 × 10⁻⁸ → 1.11 × 10⁻¹⁰ |

The ratios of unrounded medians were 207× for QP and 452× for SOCP.
Twelve cone gaps improved and 15 tied. Coverage remains a limitation
on the other 14 cone models. A separate exact vertex enumeration
check passed all 1,000 seeded two-variable LPs.

Across the 249 shared verified cases, the sum of reported times rose from
8.26 to 8.57 seconds in this run. LP took 4.68 → 5.09 seconds, QP took
2.64 → 2.45 and SOCP took 0.94 → 1.03. These sums omit timeouts and
the three newly solved QPs. There is no evidence here of a broad speedup.

The three new QP passes were `cvxqp1_l`, `cvxqp2_l` and `cvxqp3_l`.
Of 131 shared QPs, 54 gaps improved and 77 tied. The four misses were
`boyd2`, `cont-201`, `cont-300` and `exdata`. Of the 134 verified points,
133 also matched the archive to 1%. The
[`liswet8` reference discrepancy](solver-gaps.md#continuous-results)
accounts for the difference.

In [five alternating Netlib rounds](results/solver-audit/netlib-rounds.tsv)
before the final cone and timetable changes, the release passed 455/455
attempts. The candidate passed 454/455. It timed out once on `dfl001`
and took 1.32 to 1.42 seconds on the other four runs. It also missed this
deadline in an earlier run during compilation. A timing regression remains
possible.

Two focused cone trials show the accuracy and time tradeoff. On
[12 assignment and scheduling models](results/solver-audit/cone-polish.tsv)
over five rounds, all 60 points per build passed. The median gap fell from
2.79 × 10⁻⁷ to 9.53 × 10⁻¹⁰ while median time rose from 21.53 to 25.45 ms.
On [five pairs of `nql180`](results/solver-audit/linked-cones.tsv) with a
30-second limit, median time fell from 6.00 to 4.11 seconds. The median
gap worsened from 5.78 × 10⁻⁷ to 7.26 × 10⁻⁷. Both pass at 10⁻⁶ and
both miss the main 0.5-second limit. These focused measurements isolate
the cone changes before integration.

### Peer comparisons

[QP comparison](results/solver-audit/qp-peers.tsv) used a license that
excluded 102 of the 138 QPs from Gurobi. On the 36 eligible models, jkopt
verified 36, Gurobi 31, Clarabel 32 and PIQP 33. On the 28 passing all
four checks the median gaps were 1.40 × 10⁻¹⁵, 2.88 × 10⁻¹¹,
3.04 × 10⁻¹⁰ and 1.72 × 10⁻¹⁰ respectively. On the full 138-model suite,
jkopt verified 134, Clarabel 92 and PIQP 111.

In the [LP comparison](results/solver-audit/lp-peers.tsv), jkopt verified
91/91, HiGHS 86/91 and Gurobi 62/64 eligible models. Gurobi's license
excluded 27. The median of the HiGHS to jkopt solve-time ratios on their
86 shared passes was 2.50. HiGHS had the slightly smaller median gap
(7.64 × 10⁻¹⁷ versus 8.04 × 10⁻¹⁷). On the 62 shared with Gurobi, Gurobi
also had the smaller median gap (6.82 × 10⁻¹⁷ versus 8.65 × 10⁻¹⁷).
These differences are near binary64 rounding precision.

### Independent balances

The [block test](../scripts/check_independent_blocks.py) includes an LP
with 8,192 disjoint rows and 32,768 nonnegative variables. Buying a unit
of extra capacity costs five and a unit earns at most four. The checker
therefore knows the exact optimum and verifies every exported variable.

In [five alternating pairs](results/solver-audit/blocks.tsv) all ten
balance solutions passed. The solve used one iteration instead of 10,240.
Median solver time fell from 1.328 s to 1.966 ms (675×). The ranges were
1.199 to 1.367 s before and 1.570 to 2.046 ms after. Median whole-command
time fell from 1.353 s to 27.81 ms (49×). This synthetic structure does
not establish a 100× speedup across families.

## Reproduction

The machine was an Apple M5 Pro. Some builds and suites ran concurrently.
Treat the times as local measurements. The comparison uses the solver at
`d8674be` and the changes in this tree, with the same release profile and
features. The [benchmark guide](README.md) covers input downloads.

Recompute the MILP table from the saved rows. The scorer exits with
status 1 for the flagged reference.

```sh
panel=benchmarks/results/solver-audit/mip-final.tsv
mise exec -- python3 scripts/report_miplib.py "$panel" \
  --manifest benchmarks/miplib.tsv --manifest benchmarks/holdout.tsv \
  --manifest benchmarks/unseen.tsv --manifest benchmarks/transfer.tsv \
  --manifest benchmarks/difficult.tsv \
  --names $(awk 'NR>1 {print $2}' "$panel" | sort -u)
```

Build both revisions with the following command and save the executable
paths from the Cargo JSON. Set `OLD` and `NEW` to the corresponding CLI
paths, `NET` and `QP` to the new benchmark paths, and `OLD_CONE` and
`NEW_CONE` to the CBLIB benchmark paths. The peer runs require a local
Gurobi license.

```sh
mise exec -- cargo build --locked --release --features direct,threads \
  --bin jkopt --bench netlib --bench maros --bench cblib --message-format=json
mise exec -- python3 scripts/check_independent_blocks.py "$OLD" "$NEW"
mise exec -- python3 scripts/check_small_lp.py "$NEW" --method auto --point --seeds 1000
mise exec -- uv run --with gurobipy==14.0.0 scripts/compare_netlib.py \
  --solvers auto highs gurobi --auto-binary "$NET" --tier 2 --time-limit 2 --tolerance 1e-8
mise exec -- uv run --with gurobipy==14.0.0 scripts/compare_maros.py \
  --baseline "$QP" --solvers gurobi clarabel piqp --relative --time-limit .6 --tolerance 1e-8
mise exec -- uv run scripts/compare_cblib.py --method auto --tolerance 1e-6 \
  --time-limit .5 --jkopt-pair "$OLD_CONE" "$NEW_CONE" --rounds 1
for group in miplib holdout unseen transfer difficult
do
  mise exec -- uv run --with gurobipy==14.0.0 scripts/compare_miplib.py \
    "$NEW" --baseline "$OLD" --seconds 1 --search-stats --solvers highs scip gurobi \
    --manifest "benchmarks/$group.tsv" \
    --names $(awk -v m="$group" '$1==m {print $2}' "$panel" | sort -u) \
    > "$group.tsv"
done
```

For the paired QP results, run each Maros executable with
`--precision f64 --device cpu --method auto --tolerance 1e-8 --time-limit 0.6
--max-nnz 2300000 --points DIR` using a fresh directory per build.
Check each directory with `mise exec -- uv run scripts/verify_maros.py
--tolerance 1e-8 --max-nnz 2300000 DIR`. Count a pass when the status is
optimal, setup plus solve time is within budget and all three checked
residuals are at most 10⁻⁸. The QP peer files relabel the executable
provided through `--baseline` as `jkopt`.
