# Checking mixed SOCP witnesses

The [Rust checker](../src/pdlp/socp_certificate.rs) recovered a certificate
within 500 ms on 23 of 26 generated models for jkopt, 22 for Clarabel
and 21 for SCS. All five repetitions agreed for each solver and model.
The three generic paths failed both public models. A separate [exact replay](#exact-replay) certified both. A passing solver residual
can still leave too much uncertainty to certify a point on a cone boundary.

## Reproduce

```sh
mise exec -- cargo build --locked --release --example audit_socp
mise exec -- uv run --python 3.14 scripts/fetch_cblib.py --only sambal sched_50_50_scaled
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 mise exec -- uv run scripts/compare_socp_certificates.py --public > /tmp/socp.jsonl
```

Skip the fetch and omit `--public` for the generated cases alone.
The [driver](../scripts/compare_socp_certificates.py) rotates solver order
over five rounds. Each fresh solve uses f64, one CPU thread and native
tolerances of 1e-8. The [420 records](results/socp-certificates.jsonl)
include failures. Times include solver construction, solve, recovery and
verification. They exclude input conversion, process startup and transfer
of peer results. The solver limit is 500 ms. A late check earns no credit.
The timing column takes the median of the five round medians across all
26 generated attempts, including failures. Different setup costs and
stopping tests limit speed comparisons.

| Solver | Feasible certified | Infeasible certified | Development | Extra cases | Median µs |
| --- | ---: | ---: | ---: | ---: | ---: |
| jkopt | 60/65 | 55/65 | 90/90 | 25/40 | 472 |
| Clarabel 0.11.1 | 65/65 | 45/65 | 80/90 | 30/40 | 384 |
| SCS 3.3.2 | 55/65 | 50/65 | 85/90 | 20/40 | 727 |

## What counts as a certificate

All three solvers pass through the [same verifier](../examples/audit_socp.rs).
Recovery may change coordinates and prices. Replay checks the recovered
point against the original f64 boxes and affine Lorentz cones with outward
rounding. The primal and dual objective bounds must differ by at most
1e-5 in absolute terms. For infeasibility the dual ray must give a
strictly positive lower bound with the objective set to zero. A timeout
or rejected witness leaves the claim unverified.

Each independent block minimizes t + v/4 subject to u + v ≥ d, 0 ≤ v ≤ 1,
t ≤ 10 and t + 1 ≥ ‖(u, su)‖₂. Demand d cycles through 3 to 6.
Increasing v by one saves at least one unit of t, so the optimum has
v = 1, u = d − 1 and t = hypot(1, s)u − 1. The driver checks certified
intervals against this formula with 1e-10 allowance for evaluating it.
Capping the first t at zero is impossible because u ≥ 2.

We developed recovery on 1, 16 and 128 blocks with slopes 0, 0.75 and 1.
After fixing the recovery rules we added 5 and 47 blocks with slopes
0.5 and 1.5. These exercise new parameters in the same family. jkopt
timed out on both blocked cases at slope 1.5 and failed to certify the
47-block feasible case at slope 0.5.

The two [CBLIB inputs](cblib.tsv) test different structures. We express
variable cones as explicit rows so all solvers share price coordinates.
All solvers reported success on `sambal`. On `sched_50_50_scaled` jkopt
timed out and both peers reported success. None of those results yielded
a strict certificate. The exact path below handles equalities that are difficult to recover by rounding.


## Exact replay

After fetching the same inputs, run

```sh
OPENBLAS_NUM_THREADS=1 mise exec -- uv run scripts/exact_socp.py > /tmp/exact.jsonl
```

[Five fresh solves per case](results/socp-exact.jsonl) include reconstruction
and exact verification, excluding file parsing and imports.

| Model | Objective | Absolute gap | Median time | Within 500 ms |
| --- | ---: | ---: | ---: | ---: |
| sambal | 3.968220361763 | 0 | 8.41 ms | 5/5 |
| sched_50_50_scaled | 7.852038439858 | 1.55e-13 | 212.09 ms | 5/5 |

The [offline solver](../scripts/exact_socp.py) uses the pinned layouts.
For sambal it eliminates squared residuals and solves the balance equations
and stationarity together over rationals. For scheduling it eliminates the
cone, exposing the maximum of a linear cost and a convex quadratic on a
product of simplices. An active set finds a support and multiplier.
Rounding each assignment to a dyadic grid and repairing its sum gives
a feasible assignment. A tangent to the squared norm supplies cone prices.

The independent checker interprets each input binary64 coefficient as an
exact fraction. It checks every original row, variable cone, dual cone,
reduced cost and absolute objective gap. It rejects a coordinate perturbed
by 2⁻¹⁰⁰ and a zero price vector on each model. Rerunning regenerates the
witnesses. The JSON stores the exact bounds. These two specialized reductions
do not change the generic Rust solver or certify other CBLIB inputs.
