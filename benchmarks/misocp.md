# Mixed-integer second-order cone benchmarks

The [47-model manifest](misocp.tsv) follows
[Mittelmann's 23 October 2026 list](https://plato.asu.edu/ftp/misocp.html).
The [runner](../scripts/compare_misocp.py) reads CBF archives from
[CBLIB](https://cblib.zib.de/download/all/) and checks their SHA-256 digests.
It preserves each integer column and checks the exported primal point in the
original model, including rotated cones.

## Automatic selection

The [December 26 comparison](misocp-search.md) revisits all 28 earlier
timeouts under the same one-second limit. The new portfolio and service
searches close 18 more numerical gaps. **26 of 47 models pass all checks**.
Ten unit-commitment gaps remain open. Eleven closed results disagree with
the published objectives, including four service assignments checked
separately with [decimal input arithmetic](misocp-search.md#independent-service-check).

## Earlier comparison with SCIP

On the [paired 47-model run](results/misocp-structured.tsv), jkopt
returned a checked feasible point on every model and closed 19 numerical
gaps. **12 of 47 passed the unchanged reference check**, up from 1 of 47.
SCIP passed 1 of 47. Seven jkopt solutions missed only the COPT objective
check. A separate integer-arithmetic calculation corroborates those seven
objectives. The table keeps them out of the accepted count.

| One second per solve | Accepted | Closed gap and optimal status | Feasible at return | Feasible within one second |
| --- | ---: | ---: | ---: | ---: |
| [Earlier jkopt](results/misocp-auto.tsv) | 1 | 1 | 3 | 1 |
| [Updated jkopt](results/misocp-structured.tsv) | 12 | 19 | 47 | 47 |
| [SCIP](results/misocp-structured.tsv) | 1 | 1 | 35 | 1 |

A late result always fails the time check. Both solvers use cooperative
limits. SCIP often returned just milliseconds late, so compare feasibility
at return as well as within budget. The driver rotates solver order by
model. It used the same M5 Pro, one CPU thread, binary64, tolerance
`1e-6` and 100,000-node cap as the earlier comparison. Other builds ran
on this machine. The new jkopt executable had SHA-256
`fc6c25c9c5b752e1d8c07580a49bace5f4212a3a9d2b140af09473a4dba5478c`.

[Two further jkopt runs](results/misocp-structured-repeats.tsv) each
repeated the 12 accepted results, 19 closed gaps and 47 feasible points.
46 and 43 points arrived on time. All five late calls were portfolio
instances. The longest took 1.149 s. The largest scaled linear violation
across the three runs was below `1.6e-14`, the largest scaled cone violation
was below `8e-17` and every integer coordinate was integral.

| Family | Models | Accepted | What limited the other results |
| --- | ---: | ---: | --- |
| Assortment | 10 | 10 | All closed the gap within 0.123 s in the paired run. |
| Production planning | 1 | 1 | The discrete resource allocation reduction applied. |
| Quadratic shipping | 8 | 1 | All eight closed the gap, seven disagreed with the reference. |
| Shortfall portfolios | 10 | 0 | All timed out. Seven objectives matched the reference within tolerance, with open bounds. |
| Service assignment | 8 | 0 | All timed out. Median relative objective error was 1.25%. |
| Unit commitment | 10 | 0 | All timed out. Median relative objective error was 11.11%. |

All 47 models informed development. These are measurements on this panel,
with different settings from ASU's hour-long runs. This version timed out
28 times. A feasible point alone gives no guarantee of optimality.

### Independent shipping check

All eight returned objectives lie inside the [independent intervals](results/misocp-shipping-bounds.tsv).
Their widths are below `1e-8`. For example, on `uflquad-nopsc-20-100` the
decimal CBF optimum lies between 399.537108159906 and 399.537108165174.
jkopt returned 399.5371081625 and COPT reported 399.530603929. COPT's
[log directory](https://plato.asu.edu/ftp/misocp_logs/COPT/) records solver
tolerances. Published objectives are numerical comparisons.

The [standalone checker](../scripts/check_quadratic_shipping.py) reads the
pinned decimal inputs as fractions and checks all original rows, domains
and objective coefficients before reducing the problem. It takes no solver
output. For a fixed set of open sites and unit demand, the minimum shipping
cost to a customer is the reciprocal of the sum of open sites' reciprocal
quadratic costs. This follows from Cauchy–Schwarz, with equality for flows
proportional to those reciprocals. Both rotated-cone formulations give this
same integer objective. The checker uses a greedy deletion upper bound,
one rational tangent to prune subsets, and integer division rounded
outward to enclose the remaining costs.

### CPU algorithms

* [Quadratic shipping](../src/pdlp/misocp/facility.rs) branches on open sites.
  Box-constrained Newton steps propose tangents. The inequality
  `1/s ≥ 2z − s z²` holds for every positive `s` and any `z`, so the
  bound does not require the Newton steps to converge. Conditional bounds
  eliminate choices that cannot improve the incumbent.
* [Assortment](../src/pdlp/misocp/ratios.rs) groups the epigraph terms by
  shared denominator. It enumerates small local binary choices, transfers
  linear costs between groups and a cardinality constraint, and recomputes
  the resulting lower bound with outward rounding. When needed, a search
  prices each remaining addition optimistically and prunes by the maximum
  number of further additions. The [primal heuristic](../src/pdlp/misocp/seed.rs)
  propagates equality rows and tightens rotated cones.
* [Portfolio](../src/pdlp/misocp/portfolio.rs) tries additions and swaps
  on small supports using their minimum-variance frontiers. It bounds
  unvisited supports with a separating direction.
* [Service assignment](../src/pdlp/misocp/queue.rs) balances jobs by
  delay cost, then searches for disjoint groups covering every job.
* [Unit commitment](../src/pdlp/misocp/dispatch.rs) prices demand and
  ramp limits, compares schedules and balances actual power output.
  The [search details](misocp-search.md#how-the-searches-work) explain
  the model checks, bounds and limits of the three additions.

The solver detects structure from the coefficients and checks reconstructions
against the original problem. For an incumbent already checked, jkopt reserves
up to 10% of the budget, capped at 150 ms, for cooperative stopping and final
checks. These reductions currently run in the default CPU binary64 mode.

## Earlier automatic selection


In the [matched CPU comparison](results/misocp-auto.tsv) both jkopt and
SCIP solved only `pp-n100-d10` within one second. Each had 46 timeouts.
Including late returns, jkopt produced feasible points on 3 of 47 models
and SCIP on 35 of 47. The time limit is cooperative.
The longest jkopt call took 2.59 seconds. This run used the same machine,
budget, tolerance and rotation as the baseline below. The jkopt benchmark
binary had SHA-256 `0ab8c345970d7f766fc5fc7cf7b3cbb79792d65fd35b3e30157a61365bd89377`.

The production-planning instance informed the design of the resource
allocation reduction. It passed [five more trials](results/misocp-allocation.tsv)
in 1.73 to 1.82 ms with a median of 1.81 ms. The objective was
777.2873904459, within `2.8e-9` relative error of the reference. This result
does not estimate performance on unrelated models.

In [five paired rounds on this model](results/misocp-ablation.tsv), the
runner rotated the starting solver each round. Automatic selection solved
5/5 with a median of 2.09 ms. SCIP solved 5/5 with a median of 592 ms.
Both explicit cut strategies timed out in all five rounds. Only automatic
selection uses the resource allocation reduction.

## Baseline with explicit cut strategies

The [first comparison](results/misocp.tsv) ran one trial per model and
configuration on an Apple M5 Pro on 25 December 2026. Each solver used one
CPU thread, binary64, a one-second limit, up to 100,000 nodes, and a
`1e-6` acceptance tolerance. The runner rotated the starting solver with each
model. Other builds and benchmarks shared the machine.

| Configuration | Accepted | Timeouts | Feasible points at return, including late |
| --- | ---: | ---: | ---: |
| jkopt outer approximation (`oa`) | 0/47 | 47 | 1 |
| jkopt with perspective cuts (`separated`) | 0/47 | 47 | 8 |
| SCIP via PySCIPOpt 6.3.0 | 1/47 | 46 | 35 |

SCIP solved `pp-n100-d10` in 0.498 s. Both jkopt configurations returned
feasible points only on shortfall models. The longest jkopt call took 2.48 s
on `100_100_hard_set3_1`. The time limit is cooperative. A late point can
pass the feasibility check but cannot count as an accepted solution.

[Five additional trials](results/misocp-repeats.tsv) on each of
`shortfall_100_0` and `shortfall_100_6` alternated the two jkopt methods.
All 20 solves timed out. At return, `oa` had a feasible point in 9/10
trials and `separated` in 4/10. The extra cuts did not show a consistent
advantage across runs. These short trials cannot establish a ranking
against ASU's hour-long CPU runs.

The baseline executable used the default Cargo features on `12d2b50` with
the initial MISOCP changes. Its SHA-256 was
`cd03dad689f3730b280e66b1a1684e3f17936544818b953c1585c26c468d7f49`.
The baseline compared the two explicit methods.

## Rust solver

Call [`solve_misocp`](../src/pdlp/misocp.rs) with a linear objective,
affine Lorentz cones, zero-based integer indices, settings, a node budget
and a method. For example, maximize an integer `x` subject to
`sqrt(x² + 3²) ≤ 5`.

```rust
use jkopt::{Bounds, Csr, MilpStatus, MisocpMethod, Problem, SecondOrderCone,
            Settings, solve_misocp};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a = Csr::from_triplets(3, 1, [(1, 0, 1.)])?;
    let p = Problem::maximize(vec![1.], a, Bounds::free(3),
        Bounds::new(vec![0.], vec![5.])?)?
        .with_cones(vec![SecondOrderCone::new(0, vec![5., 0., 3.])?])?;
    let r = solve_misocp(&p, &[0], Settings::default(), 100, MisocpMethod::Auto)?;
    assert_eq!(r.status, MilpStatus::Optimal);
    assert_eq!(r.incumbent.unwrap().x, [4.]);
    Ok(())
}
```

The general method repeatedly solves an MILP that contains every feasible
point of the cone problem. Each cone has a head `t` and tail `y`.
The first approximation requires `t ≥ |yᵢ|`. For a violating tail,
a supporting inequality in the direction `y / ‖y‖` excludes that point.
The solver checks the original cone excess, rows, variable bounds, integer
columns and objective before returning an optimal result. The bound is
numerical. An unbounded linear relaxation leaves the integer conic problem
unresolved. No Lean proof of mixed-integer conic optimality is generated.

## What the papers changed

* [Wada et al., section 3](https://arxiv.org/abs/2608.01871v1) describe
  screening by comparing conditional bounds with a feasible objective.
  The shipping search uses this principle with its own reciprocal-cost bound.
* [Sparse minimum-variance selection, section 3](https://arxiv.org/abs/2505.10099v1)
  examines simplex optimization on asset subsets. Our shortfall heuristic
  solves for feasible return endpoints on each support. The different risk
  constraints prevent transferring the paper's guarantees.

* [Coey, Lubin and Vielma, sections 4 and 5](https://arxiv.org/abs/1808.05290v1)
  motivated the fixed initial inequalities and separation loop in `oa`.
  This implementation uses geometry for cuts. It lacks Pajarito's continuous
  subproblem certificates and finite-convergence guarantees.
* [Vielma et al., section 3](https://arxiv.org/abs/1505.07857v2) give the
  separable formulation behind `separated`. With nonnegative weights
  summing to at most `t`, each inequality `2γyᵢ − γ²t ≤ wᵢ` supports
  `yᵢ² ≤ wᵢt`. The trials above did not justify enabling this by default.
* [Hunkenschröder et al., section 6](https://arxiv.org/abs/2505.22212v1)
  describe combining separable costs by resource use. The
  [CPU reduction](../src/pdlp/misocp/allocation.rs) uses a small dynamic
  program for a single capacity. It recognizes rotated cones that imply
  `xᵢ yᵢ ≥ kᵢ > 0` with integer `xᵢ`. Positive linear costs then give a
  lower bound `aᵢ xᵢ + bᵢ kᵢ / xᵢ`. Beyond its minimum, increasing
  `xᵢ` costs more and uses no less capacity. The solver rounds the capacity
  grid outward and accepts only when a reconstructed feasible point closes
  the gap. It falls back to general separation otherwise.
* [Lin et al., section 5](https://arxiv.org/abs/2505.00311v4) compare GPU
  projection strategies by cone size and count. We kept the existing
  continuous GPU engine for optional proposals. The Metal smoke tests
  provide too little evidence to change kernel scheduling. CUDA execution
  requires an NVIDIA host.

## Run the comparison

Run these commands from the repository root. The first command checks the
Rust and SCIP adapters on a small maximization model. The second downloads
missing inputs and verifies the archive hashes, dimensions, and aliases.

```sh
mise exec -- uv run scripts/test_misocp.py
mise exec -- uv run scripts/compare_misocp.py --fetch-only
mise exec -- uv run scripts/compare_misocp.py --method auto > /tmp/misocp-structured.tsv
mise exec -- uv run scripts/compare_misocp.py --solver jkopt --method auto --rounds 2 > /tmp/misocp-structured-repeats.tsv
mise exec -- python scripts/check_quadratic_shipping.py > /tmp/misocp-shipping-bounds.tsv
mise exec -- python scripts/check_service_assignment.py > /tmp/misocp-service-bounds.tsv
mise exec -- uv run scripts/compare_misocp.py --solver jkopt --method auto --case pp-n100-d10 --rounds 5 > /tmp/misocp-allocation.tsv
mise exec -- uv run scripts/compare_misocp.py --method auto --method oa --method separated --case pp-n100-d10 --rounds 5 > /tmp/misocp-ablation.tsv
mise exec -- uv run scripts/compare_misocp.py --method oa --method separated --time-limit 1 > /tmp/misocp.tsv
mise exec -- uv run scripts/compare_misocp.py --solver jkopt --method oa --method separated \
  --case shortfall_100_0 --case shortfall_100_6 --rounds 5 --time-limit 1 > /tmp/misocp-repeats.tsv
```

Use `--binary PATH` for a prebuilt Rust benchmark. For a GPU trial, choose
`--device wgpu --precision f32` or `--device cuda --precision f32`. The
device runs a continuous relaxation to propose cuts and a rounded point.
The integer search runs on the CPU in binary64.

The [binary32 smoke test](results/misocp-f32.tsv) compared CPU and Metal
proposals on the same Mac with a one-second limit and `1e-4` tolerance.
Both returned a feasible point on `shortfall_100_0` with an open gap.
Neither returned a point on `pp-n100-d10`. All four trials timed out.
The resource allocation reduction currently requires CPU and binary64.

```sh
for device in cpu wgpu
do
  mise exec -- uv run scripts/compare_misocp.py --solver jkopt --device "$device" \
    --precision f32 --method auto --case pp-n100-d10 --case shortfall_100_0 --tolerance 1e-4
done
```

## Inputs and checks

Thirty-seven ASU names match the CBLIB archive names directly. The ten
[Berkeley assortment models](https://www.ieor.berkeley.edu/~atamturk/data/assortment.optimization/)
omit the capacity in their ASU names. The manifest uses `as_conic_` models
with capacity 10 for sets 1, 4, and 5, and 100 for sets 2 and 3.
The `--fetch-only` check solves their continuous relaxations with Clarabel
0.11.1 and compares the objectives to the first relaxation in the
[ASU MOSEK logs](https://plato.asu.edu/ftp/misocp_logs/MOSEK/) within
`1e-6` relative error. All ten match. The agreement supports the mapping
but does not prove that the ASU and CBF formulations are identical.

The Berkeley data comes from A. Şen, A. Atamtürk, and P. Kaminsky,
*A Conic Integer Programming Approach to Constrained Assortment Optimization
under the Mixed Multinomial Logit Model*, UC Berkeley IEOR Research Report
BCOL.15.06, October 2015. See the [data citation](https://www.ieor.berkeley.edu/~atamturk/data/assortment.optimization/readme.txt).

The runner excludes file parsing, model translation, point export, and
checking. It times the Rust solve call or SCIP optimization, including
presolve. SCIP receives quadratic constraints with explicit nonnegative
cone heads. Both solvers receive the original integer restrictions.

The `feasible` column requires a finite point and three checks within
tolerance. The checker uses the [continuous suite's](conic.md#the-check)
scaled linear and cone distances and the maximum absolute distance to an
integer over the designated columns. The `accepted` column also requires
an on-time optimal status, agreement with the reported objective, a closed
reported bound gap, and agreement with the
[ASU COPT objectives](https://plato.asu.edu/ftp/misocp_logs/COPT/).
The objective and gap checks divide absolute differences by the larger of
one and the magnitude of the checked objective. The reference check uses
the magnitude of the reference instead. COPT's published numbers are
numerical references. This check provides no independent proof of optimality.
