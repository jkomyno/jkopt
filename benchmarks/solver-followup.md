# Scheduling bounds and precision near cone boundaries

This comparison uses the [previous audit](solver-audit.md) build as
`baseline`. Both binaries used CPU binary64 and the same release features
(`direct,threads`) on an Apple M5 Pro. Some compilation and solver runs
overlapped. The scheduling models informed development.

## Mixed integer results

The [72-model run](results/solver-followup/mip.tsv) used the same
one-second targets, single thread, 10⁻⁸ tolerance, rotating solver order
and reference checks as the [previous run](solver-audit.md#mixed-integer-results).
The table keeps the published references unchanged. Of the 72 cases, 64
have a published optimum and eight are infeasible.

| Solver | Accepted / 72 | Finite / 64 | Median finite | Shared / 49 | Missing last / 64 |
| --- | ---: | ---: | ---: | ---: | ---: |
| jkopt | 25 | 59 | 1.89% | 1.47% | 7.97% |
| Previous audit build | 25 | 60 | 3.38% | 1.47% | 6.48% |
| Gurobi 14.0.0 | 22 | 58 | 2.01% | 1.36% | 4.97% |
| HiGHS 1.16.1 | 12 | 54 | 9.97% | 8.92% | 16.48% |
| SCIP 10.0 | 13 | 53 | 9.00% | 9.88% | 25.32% |

The finite median is sensitive to which cases count. **On the 59 cases
with usable gaps from both jkopt builds, both medians were 1.89%.**
Ten gaps improved, 38 tied and 11 worsened. Gurobi won 24 of 55
pairwise comparisons against jkopt, tied 17 and lost 14.

The checker flags [`supportcase26`](milp-23.md#why-the-official-audit-fails)
for both builds and `noswot` for the new build. The latter shifts the two
middle missing-last cases from `ic97_potential` and `mas74` to `mas74`
and `neos-480878`. All three competitors reached −41 on `noswot` but
kept a bound near −43, so the disputed reference lay inside their intervals.

As a sensitivity check, count only the independently proved `noswot`
result as an additional zero gap. That gives the new build a finite median
of **1.76% on 60 cases**, a shared median of **1.39% on 50** and a
missing-last median of **6.25% on 64**. Gurobi still leads on missing-last
coverage at 4.97%. No manifest, tolerance or stored score was changed.

To recompute the primary table, run the [previous scoring command](solver-audit.md#reproduction)
with `panel=benchmarks/results/solver-followup/mip.tsv`. The three flagged
rows cause exit status 1.

## Scheduling

Each [focused run](results/solver-followup/scheduling.tsv) alternated the
two builds for five pairs. The objectives and bounds below repeated in
every pair.

| Model | Limit | Before | After | Gap before → after |
| --- | ---: | --- | --- | ---: |
| `noswot` | 0.25 s | −41, bound −43 | −41, bound −41 | 4.88% → 0% |
| `ic97_potential` | 1 s | 4,084, bound 3,868 | 4,064, bound 3,868 | 5.29% → 4.82% |

For `noswot` the solver took a median 32.14 ms (31.76 to 32.44 ms).
The previous build hit the limit in all five attempts. The published
reference rejects the new bound. The proof below explains the discrepancy.

For periodic timetables, crossing a period boundary can change the cost
of the event and the period counts on its incident links. The
[move scorer](../src/pdlp/milp/periodic/shift.rs) prices both changes,
including the interaction when two endpoints move together. It accepts
repeated equivalent rows and retries moves after lifting an improved
neighborhood solution back into the full model. Every accepted move must
strictly improve the objective and pass the original constraints.

### Independent proof of the optimum on noswot

The [holdout manifest](holdout.tsv) gives −41.00000885. The objective is
the negative sum of integer quantities. The listed value cannot be exact.

For each of five machines, the model has five possible batches. The
capacity constraints are rows 2–6, 58–62, 105–109, 141–145 and 167–171.
A positive quantity forces its switch on and must finish by the deadline.
Each pair of batches on the same machine shares a binary order variable.
For either value, one separation inequality places one start after the
other batch finishes. Active batches therefore occupy disjoint intervals.

Row 103 requires at least five units of the second product. It takes at
least 2.9762 time units per unit. Every other product takes at least
2.0833. Where both kinds run on a machine, at least one adjacent pair
changes kind. The two order inequalities for every such pair charge at
least 0.66669 for this transition. All three decimal lower bounds are
conservative for the parsed coefficients.

With deadline H and q required units, the largest possible total is
bounded by q plus the nonnegative part of
⌊(H − 2.9762q − s) / 2.0833⌋, with s = 0 for q = 0 and s = 0.66669
otherwise. The nonnegative part allows production of only the required
kind with no changeover. Exclude q whenever 2.9762q exceeds H.

| Deadline | q = 0 | 1 | 2 | 3 | 4 | 5 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 20 (four machines) | 9 | 8 | 8 | 7 | 7 | 7 | 6 |
| 16 (one machine) | 7 | 6 | 6 | 6 | 5 | 5 | infeasible |

The unconstrained total is at most 43. Using two or more machines for
the required product loses at least one unit per machine. Using just one
loses at least two units because q ≥ 5. Either way at most 41 units fit.

The [exact feasible schedule](results/solver-followup/noswot.tsv)
makes five required units followed by two of the first product on the
first machine. The other machines make 9, 9, 9 and 7 units. This reaches
41, proving an objective of −41. This witness was constructed separately
from the [solver export](results/solver-followup/noswot-solver.tsv).
Exact dot products on the parsed binary64 data give maximum violations
of zero and 1.33 × 10⁻¹⁵ respectively.

The [general bound](../src/pdlp/milp/schedule/batches.rs) detects the
inequalities from the matrix and combines machine capacities by dynamic
programming. It rounds occupied time down and capacity up. It does not
use model names or reference values.

The [independent verifier](../scripts/bound_noswot.py) reads the original
model through HiGHS, checks the pair inequalities and enumerates allocations
of the mandatory product using rational arithmetic. It also checks the
witness exactly. Run it from the repository root with the cached holdout.

```sh
mise exec -- uv run scripts/bound_noswot.py
PYTHONPATH=scripts mise exec -- uv run --no-project --with highspy==1.16.1 \
  --with numpy python - <<'PY'
from pathlib import Path
from check_milp import verify
model = Path(".cache/benchmarks/holdout/noswot.mps.gz")
for name in ("noswot", "noswot-solver"):
    verify(model, Path(f"benchmarks/results/solver-followup/{name}.tsv"), -41, exact=True)
PY
```

## Numerical checks

For extreme residuals, squaring could turn a finite error into infinity
or a nonzero error into zero. The [residual calculation](../src/pdlp/kkt.rs)
keeps the ordinary sum of squares and uses scaled norms for exceptional
terms. A missed equality at 10²⁰⁰ now reports relative residual 1.
An invalid row price of 10⁻²⁰⁰ retains its magnitude.

For a cone with head 1 and tail (1, 10⁻⁸), the rounded tail length is
exactly 1. Near equality the [cone check](../src/pdlp/conic.rs) now
evaluates the difference of squared lengths using compensated products
and divides by their sum of lengths. The resulting distance is about
3.54 × 10⁻¹⁷. Tests also scale the entire cone by 10⁻²⁰⁰ and 10²⁰⁰.

[Continuous checks](results/solver-followup/continuous.tsv) used the
[previous budgets and independent checkers](solver-audit.md#reproduction).
Both builds verified 91/91 LPs, 134/138 QPs and 28/41 cone models.
All 253 shared gaps were unchanged. Both builds passed `qssp90` in
this run, accounting for the difference from 27/41 in the prior audit.
Reported times summed to 7.28 and 7.18 seconds across the shared passes.
One round under varying load cannot establish a speedup.
