# Conflict learning, cardinality search and root cuts

The CPU comparison uses two release builds with `direct` on an Apple M1 Pro
on December 15, 2026. The baseline is `afc4907` and the new solver is
`03f96a3`. Both use one solver thread and tolerance `1e-8`. A second
single-threaded benchmark shared the host for most runs. Small differences
in timing or in outcomes near deadlines are inconclusive.
The [held-out comparison](holdout.md#december-15-follow-up) reports
the same new solver against HiGHS and SCIP on 60 other models.

The [search changes](../docs/architecture.md#cardinality-rows-and-infeasible-subtrees)
include learning from infeasible LP relaxations, propagating signed
cardinality rows, and solving small all-cardinality models before the
first LP. The [root separator](../docs/architecture.md#root-cuts-and-primal-heuristics)
now tries flow covers alongside MIR. It tries implied bounds only when
both find nothing. In a preliminary 32-node run on `timtab1`, adding
implied bounds in every round lowered the minimization bound by about
20%. That motivated the more selective order.

## Weighted logic models

The [generator](../scripts/compare_logic.py) draws positive costs from
1 through 11 and creates five signed clauses per variable. Each clause
has three distinct variables and permits a hidden random assignment.
The goal is to minimize the cost of true variables. This family exercises
the packed search directly. Each size used seeds 24 through 35, with a
five-second limit and rotating solver order.

All [180 runs](results/branch-logic.tsv) proved the optimum found by a
separate Python enumeration that simplifies clauses after each decision.
The checker also read both jkopt builds' exported assignments through
HiGHS. All 60 new-build proofs completed before the first LP solve.

| Binary variables | Baseline median ms | New median ms | HiGHS 1.16.1 median ms | Median paired speedup over HiGHS |
| ---: | ---: | ---: | ---: | ---: |
| 18 | 3.35 | 0.080 | 0.73 | 9.6× |
| 30 | 10.93 | 0.137 | 28.27 | 215× |
| 50 | 47.49 | 0.395 | 223.68 | 579× |
| 70 | 241.76 | 1.176 | 608.55 | 565× |
| 90 | 759.00 | 2.193 | 1,208.91 | 549× |

The times are solver-reported. Across all 60 pairs, the median speedup
was 92× over the baseline and 364× over HiGHS. The new build exceeded
100× on 46 of 60 against HiGHS. The 10 ms shifted geometric means were
61.03 ms for the baseline, 0.85 ms for jkopt and 137.79 ms for HiGHS.
Including process startup and parsing, the median paired speedup over
HiGHS was 40.8× and 11 pairs exceeded 100×. Those wall times include a
Python worker for HiGHS and a native CLI for jkopt. These speedups apply
only to this planted logic family.

The separate regression checks verified all 2,000 scaled binary problems
and all 80 restricted capacity models. Both builds proved all capacity
optima.

## Switched continuous flows

The [flow oracle](../scripts/check_flow.py) enumerates eight binary
switches for each of 512 seeds. A switch can control several groups
with different polarities. Each unit of flow consumes a weighted amount
of resource from its group and a shared budget. With switches fixed,
assigning resource units in order of decreasing reward gives the exact
optimum. Any unit assigned to a lower reward can move to an available
higher reward without increasing total use. Resource budgets and costs
are integral even when flows are fractional.

Each model ran twice with equivalent upper and negated lower inequalities.
Both builds verified all 1,024 optima, exported assignments and bounds
within the one-second budget. [LP solve counts](results/branch-flow.tsv)
fell from 2,660 to 2,578 in total. The new build needed fewer solves in
36 cases, more in 26 and the same number in 962. Both had a median of
two. The comparison includes all search changes between the two builds.

## General MIPLIB regression

The [256-node comparison](results/branch-tree.tsv) uses the same 51
models as the [earlier cut experiments](refinement.md#general-milps).
Each call had two seconds and one million simplex iterations. Both
solvers reached the node limit on 48 models. At least one build timed
out on each of `30n20b8`, `csched007` and `rococoC10-001000`.
The following counts exclude those three pairs. A change must exceed
`1e-6 × max(1, |before|)` in absolute value.

- Bounds improved on four models and weakened on one. The remaining
  43 tied. On `n5-3`, the lower bound rose from 6,404.33 to 6,427.27.
  On `ran14x18-disj-8`, it fell from 3,463.82 to 3,462.77.
- Of the 30 pairs with feasible points, the new build improved two
  objectives, worsened four and tied 24. On `gmu-35-40`, the objective
  improved from −1,738,628.80 to −2,303,997.46. On `mad`, it worsened
  from 0.905 to 1.4108.
- Total simplex iterations fell 2.6%, from 293,929 to 286,190.
  The node budget counts LP solves. Propagation can close a child
  without charging an LP. The time budget also limits cut rounds.

At [250 ms on 178 models](results/branch-miplib.tsv), both builds proved
20 optima and had no audit failures. Checked feasible points went from
88 to 89. On 88 shared points, the new solver improved two objectives,
worsened seven and tied 79. Median process peak RSS rose from 19.28
to 20.12 MiB. All 178 pairs had finite dual bounds. The new solver
improved 21 bounds and weakened 13. Of the 88 pairs with a gap, 15
gaps narrowed and 10 widened. These short runs show a tradeoff
between proof progress and finding good solutions early.

At [10 seconds on the same 178 models](results/branch-10s.tsv), both
builds proved the same 20 optima, exhausted the clock 157 times and
stopped numerically on `traininstance6`. Every audit passed. The new
build found a feasible point on all 98 baseline successes and added `timtab1`, `roll3000` and `cmflsp50-24-8-8`.
The number of models with a point rose from 98 to 101. Median peak RSS
rose from 32.6 to 34.7 MiB. Both builds had a one-second shifted
geometric mean of 7.42 seconds, charging ten seconds for each unsolved
case.

| 10 s comparison | Better | Tied | Worse |
| --- | ---: | ---: | ---: |
| Objective on 98 shared points | 7 | 78 | 13 |
| Dual bound on 178 pairs | 26 | 142 | 10 |
| Gap on 98 pairs | 19 | 63 | 16 |

The [sweep report](../scripts/report_miplib.py) counts objective, bound
and relative gap wins on separate sets of pairs. Both values must be
finite and pass the audit. It treats values within absolute or relative
tolerance `1e-8` as tied. A stronger bound is higher for minimization
and lower for maximization. A smaller gap is always better.

## Recovering a failed child relaxation

The 10-second sweep exposed a repeatable numerical stop on
`traininstance6`. At depth 859 the relaxation failed the original-unit
check. A cold restart repeated the same failure. In the follow-up build
`368b368`, row propagation and integer rounding on the first retry fixed
3,726 variables. Where available, the retry refactors the packed parent
basis. The [retry design](../docs/architecture.md#early-row-prices)
leaves siblings unchanged.

In [four alternating trials](results/branch-retry.tsv), `03f96a3`
stopped after 1,255 LP solves with no point every time. The new solver
reached 3,532–3,582 solves and returned a checked objective of 38,920
in all four runs. The published optimum is 28,290 and the lower bound
remained zero. The remaining gap is 100%.

A [separate replay](results/branch-recovery.tsv) included the four
historical numerical stops listed in `PROBLEMS.md`. Both builds reached
the 10-second deadline on those four, with matching bounds and two
shared objectives. On `traininstance6`, the recovered point first
appeared at 6.83 seconds. None of the five was solved to optimality.

The [full 178-model replay](results/branch-retry-10s.tsv) at 10 seconds
compares `03f96a3` directly with `368b368`. The retry removed the only
numerical stop. Both proved the same 20 optima with zero audit failures.
Checked point coverage went from 101 to 102, adding only `traininstance6`.
On the 101 shared points, objectives improved twice and worsened four
times. Dual bounds improved 14 times and weakened 10 times across all
178 pairs. The shifted time stayed at 7.42 s. The retry only runs on
failed relaxations, and wall-clock limits can also change the search.

## Final numerical checks

Revision `c4b496b` retains the row side in the compensated dot product
when checking MILP points and the feasible start of an LP ray. A
two-variable test for `2^30 z + x = 2^30` with `z = 1` failed before the
change. Both signs of `x = 2e-8` were indistinguishable from zero after
rounding the activity. The check now rejects both at tolerance `1e-8`
and measures a residual of `5e-9` for the smaller test points.

All 3,000 additional [rational LP checks](../scripts/check_small_lp.py)
on seeds 12,000–14,999 passed, with a maximum normalized objective
error below `5.59e-9`. All 2,000 scaled binary models passed again,
as did 1,024 additional flow cases on seeds 512–1,023.

### Open LP accuracy failures

Extending the simplex oracle to seeds 15,000–26,999 produced 11,996
verified optima, three false optimal claims and one numerical stop.
The [four exceptions](results/branch-lp-exceptions.tsv) reproduce with
identical simplex results on `afc4907` and `c4b496b`. Automatic routing
also reproduced them. The MILP point check and the continuous LP
stopping test have different acceptance criteria.

| Seed | Exact optimum | Reported objective | Normalized error or status |
| ---: | ---: | ---: | ---: |
| 16037 | −98 | −98.0000057220458 | 5.84e-8 |
| 20985 | −24 | −24.0000003576278 | 1.49e-8 |
| 21254 | 92 | 91.9999987483025 | 1.36e-8 |
| 26752 | −8195669953/1073741824 | −7.63281244132668 | NumericalError |

For seed 16037, the first row and `x ≤ 10` imply `y ≤ 1`. The returned
point has `x = 10.000000000000002` and `y = 1.000000715255723`.
After clamping `x` to 10, the first row misses by about `1.43e-6`.
Relative to a side of magnitude `1.61e10`, the residual is small enough
to pass the LP test. Reducing the requested tolerance to `1e-12` still
gave the same simplex answer. The points on seeds 20985 and 21254
are already inside their variable boxes. Rational evaluation of the
exported binary64 values gives maximum row violations of `5.36e-7`
and `1.25e-6` respectively. Clamping alone cannot catch these cases.
The extended check below reproduces the nonzero exit on the historical
builds. The [follow-up](lean-certificates.md) fixes all four and requires
exact Lean replay on the current answers.

### Repeating the logic comparison

The [two-second comparison](results/branch-residual-2s.tsv) against
`368b368` on all 178 development models used the new point checker
for both builds. Both proved the same 20 optima and found feasible
points on the same 95 models, with no failed audits. The shifted
time rounded to 1.657 s for both. Of the common incumbents, two
improved and one worsened. On all 178 pairs, 12 dual bounds improved
and seven weakened. Small timing changes can affect these comparisons.

On a [fresh logic sample](results/branch-final-logic.tsv) with seeds
36–47, all three solvers again proved all 60 optima. The independent
checker used extended-precision products and sums. Median paired solver
speedup was 114.5× over `afc4907` and 397.5× over HiGHS 1.16.1.
The new solver cleared 100× against HiGHS in 46 of 60 cases. Including
worker startup and parsing, the median speedup was 39.95× and 12 cases
cleared 100×. These are planted instances with three literals per row.

## One-second comparison with HiGHS and SCIP

The [three-solver sweep](results/branch-peers-1s.tsv) used the final
solver at `c4b496b`, HiGHS 1.16.1 and SCIP 10.0 with one thread per
solver, rotating order and tolerance `1e-8`. The 178 models are the
[MIPLIB archives up to 2 MiB compressed](milp-11.md#reproduction).
They have guided development for multiple milestones. The results
measure short-budget performance on that set. See the [holdout](holdout.md#december-15-follow-up)
for the different ranking on 60 held-out models at longer budgets.

| Metric | jkopt | HiGHS | SCIP |
| --- | ---: | ---: | ---: |
| Proofs within 1 s | 20 | 5 | 4 |
| Points passing audit | 94 | 96 | 91 |
| Finite bounds passing audit | 178 | 136 | 123 |
| Median relative gap | 25.8% | 36.0% | 53.4% |
| Models contributing to median gap | 94 | 96 | 84 |
| Shifted time, 1 s shift | 0.854 s | 0.980 s | 0.982 s |
| Median peak RSS | 23.45 MiB | 104.53 MiB | 145.14 MiB |
| Solve time over 1.05 s | 1 | 42 | 10 |

All 534 runs passed the reference audit. A separate checker verified
the exported jkopt points. The one-second solve limit starts after
parsing. A separate 12-second process limit covers startup, reading,
solving and writing. Late proofs pay the same one second as timeouts.
SCIP's proof on `neos-787933` at 1.021 s missed the deadline.

Of 72 shared points with HiGHS, jkopt had the better objective on 38,
HiGHS on 26 and eight tied. HiGHS led on dual bounds, winning 61 of
136 comparisons against 36 for jkopt and 39 ties. Against SCIP, jkopt
won 57 of 76 objective comparisons, lost 15 and tied four.

Only three proofs were shared with HiGHS and three with SCIP. jkopt
finished first on all six comparisons and exceeded 100× in solver
time on two against each solver. None of the three comparisons with
HiGHS reached 100× in process time. Across all 178 models the shifted
time ratio against HiGHS was 1.15×. A timeout supplies no exact ratio
of times to proof.

### Ten-second follow-up on the 20 jkopt proofs

We chose the 20 inputs proved by jkopt in the two-second regression
and [ran all three solvers again](results/branch-selected-10s.tsv) with
a ten-second solve limit and a 25-second process limit. Selecting by
jkopt success favors its strengths. This experiment asks how often the
other solvers finish with more time on those particular inputs.

jkopt repeated all 20 proofs. HiGHS and SCIP each proved the same six
models. All 60 runs passed the audit. On those six shared proofs jkopt
was faster every time. The solver-time ratio exceeded 100× on five
of six against each competitor. Including process startup and input
parsing, two ratios exceeded 100× against HiGHS and three against
SCIP. Each other solver timed out 14 times. Those cases contribute
to coverage and are excluded from the paired ratios.

## Reproduction

Build each revision with
`mise exec -- cargo build --release --locked --features direct --bin jkopt`.
Save the executables separately and set `before` and `after` to their
paths. With the cached MIPLIB inputs, run the following from the
repository root. Set `recovered` to the executable at `368b368` and
`final` to the executable at `c4b496b`.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/compare_logic.py "$before" "$after" --offset 24 --seeds 12 --seconds 5
branch_models() {
    tail -n +2 "benchmarks/results/branch-$1.tsv" | cut -f1 | sort -u
}
uv run scripts/compare_miplib_root.py "$before" "$after" --nodes 256 \
  --iterations 1000000 --seconds 2 --names $(branch_models tree)
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --seconds 0.25 --wall 8 --names $(branch_models miplib)
python3 scripts/report_miplib.py benchmarks/results/branch-miplib.tsv \
  --names $(branch_models miplib)
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --seconds 10 --wall 40 --names $(branch_models miplib)
python3 scripts/milp_stability.py "$after" --seeds 400
python3 scripts/compare_capacity.py "$before" "$after" --restricted --rounds 1
python3 scripts/check_flow.py "$before" --seeds 512
python3 scripts/check_flow.py "$after" --seeds 512
uv run scripts/compare_miplib_root.py "$after" "$recovered" --seconds 10 \
  --nodes 1000000000 --iterations 1000000 --repeat 4 --names traininstance6
uv run scripts/compare_miplib.py "$recovered" --baseline "$after" --seconds 10 \
  --wall 40 --names supportcase40 traininstance2 traininstance6 leo1 leo2
uv run scripts/compare_miplib.py "$recovered" --baseline "$after" --seconds 10 \
  --wall 40 --names $(branch_models miplib)
python3 scripts/check_small_lp.py "$final" --start 12000 --seeds 3000
python3 scripts/milp_stability.py "$final" --seeds 400
python3 scripts/check_flow.py "$final" --start 512 --seeds 512
uv run scripts/compare_miplib.py "$final" --baseline "$recovered" --seconds 2 \
  --wall 18 --names $(branch_models miplib)
uv run scripts/compare_miplib.py "$final" --solvers highs scip --seconds 1 \
  --wall 12 --names $(branch_models miplib)
uv run scripts/compare_miplib.py "$final" --solvers highs scip --seconds 10 \
  --wall 25 --names $(branch_models selected-10s)
uv run scripts/compare_logic.py "$before" "$final" --offset 36 --seeds 12 --seconds 5
PYTHONPATH=scripts python3 - <<'PY'
from pathlib import Path
from report_miplib import paired_speedups, read

rows = read(Path("benchmarks/results/branch-final-logic.tsv"))
for field in ("solve_s", "wall_s"):
    print(field, paired_speedups(rows, field))
PY
```

The separate failing accuracy regression uses the following command.

```sh
python3 scripts/check_small_lp.py "$final" --start 15000 --seeds 12000
```
