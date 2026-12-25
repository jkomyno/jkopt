# Cone projection and displacement witnesses

On an Apple M5 Pro, projecting a mix of short cones and large norms took
39.30 µs per pass, down from 141.68 µs. A complete four-solve session with
835 mixed cones fell from 124.95 to 61.66 ms. The CPU solver found a
verified certificate within nine steps on all 40 infeasible or unbounded
QP and cone cases that allowed 32 steps. The previous solver found none
under that cap.

The comparison uses Rust 1.100.0 in release mode on macOS, with
`b611264` as the parent. The problems are deterministic. Each result file
pairs the parent (`before`) with the change introducing this report
(`after`). Timings measure this host. The GPU measurements use f32 on
native wgpu with Metal, a fixed plane of 32 lanes and no CPU refinement.

## GPU projection

[PDCS](https://optimization-online.org/wp-content/uploads/2025/05/PDCS_arxiv.pdf#page=14)
assigns work at different granularities according to cone size.
[The dispatcher](../src/pdlp/gpu/cones.rs) groups Lorentz blocks at
setup. Widths include the head. One thread handles widths through 8 in
the box pass. One native subgroup handles widths 9 through 512. A
workgroup handles wider cones. Its size is the largest power of two up
to 128 that fits the device's thread and shared memory limits.
If an existing scalar pass
could absorb every medium block at width 16 or less, it does so to avoid
an extra launch. Each uniform workload uses one projection launch unless
it exceeds the grid limit. Beyond the smaller of the device limit and
65,535 blocks per parallel group, the scalar pass covers the overflow.
Devices without fixed subgroup reductions use the original two levels with a cutoff at 1,024.

The session keeps device storage for the group indices, shifts, iterates
and problem vectors. Recentring writes new data into those buffers.
Projection itself reads no device scalars back to the host. A subgroup
uses its own lane ID for the head and the broadcast, following the
[WGSL subgroup rules](https://gpuweb.github.io/gpuweb/wgsl/#subgroups).

The [31 workloads](harnesses/cone_projection.rs) use contiguous device
buffers with triples of row data and one shift per row. The harness warms
up four times, synchronizes, times 128 projections, synchronizes again
and reads the final vector. The input is a fixed point of the repeated
update. A separate test perturbs every row and checks five changes of
shift, including tails near the largest finite float. The f64 reference
uses a running hypotenuse. The largest absolute error divided by
`1 + |reference|` fell from 1.32e-6 to 1.43e-7 against a 2e-5 limit.

Ten pairs of processes alternate which build runs first. Each process
runs the shapes in both orders. These are medians over 20 trials from
the [projection rows](results/cone-projection.tsv).

| Shape | Before, µs | After, µs | Faster trials |
| --- | ---: | ---: | ---: |
| 32 cones of width 3 or 4 | 4.59 | 4.52 | 17/20 |
| Same plus one of width 9 | 5.55 | 5.43 | 17/20 |
| 57,344 cones of width 3 or 4 | 24.86 | 23.74 | 19/20 |
| Mixed boxes, cones and norms | 141.68 | 39.30 | 20/20 |
| Ragged widths 8 through 8,193 with boxes | 306.92 | 58.15 | 20/20 |
| Epigraph widths 4, 513 and 2,049 | 159.01 | 33.53 | 20/20 |
| 48 cones of width 4,097 | 23.66 | 23.70 | 7/20 |

The long-only case still uses one workgroup per cone and was 0.2% slower.
An additional correctness run used CubeCL's CPU runtime with eight
workers per reduction and no subgroup operations. All 31 shapes and the
recentring tests passed in both precisions. The largest normalized errors
were 1.31e-6 for f32 and 3.68e-15 for f64.

### Repeated solves

The [session test](../tests/conic/gpu_projection.rs) has one variable
per cone with a separate upper row. For a cone `(x + a, b)`, the lower
endpoint is `‖b‖ − a`. The cost sign selects the analytic answer.
Each trial makes four calls on one solver, changing costs and upper
bounds between calls. The [session rows](results/cone-sessions.tsv)
include setup and both trials in each process. The table gives the
median of the four solve times summed in the second trial of each
process, excluding setup.

| Cones | Rows | Before, ms | After, ms | Faster pairs |
| --- | ---: | ---: | ---: | ---: |
| 3 short | 13 | 13.19 | 13.57 | 5/10 |
| 835 of width 4 | 4,175 | 18.28 | 18.62 | 2/10 |
| 321 of width 65 | 21,186 | 30.73 | 27.78 | 10/10 |
| 835 mixed | 72,455 | 124.95 | 61.66 | 10/10 |

All 640 solves reached `Optimal` in 2,048 steps and three seconds or less
per call. The maximum of primal residual, dual residual and gap was
6.01e-7 before and 5.46e-7 after at a 1e-6 tolerance. A separate check
of the point, feasibility, stationarity, complementarity and objective
found errors below 1.66e-6 on both builds against a 1e-4 limit. The two
short workloads used the same single projection launch and took 2.9%
and 1.9% longer overall. Session times include the early certificate
checks described below.

## Displacement checks

The [range analysis of PDHG](https://arxiv.org/pdf/2309.15009#page=15)
motivates using both components of the displacement. A finite iteration
only suggests a witness. On CPU the solver records `T(z) − z` on measured
steps before reflection and anchoring. It checks the first available
candidate and doubles the step threshold after each probe. From step 64
it can also check movement since the center at restarts. GPU solves
start that second check at the first restart, using data already read
back. On opposing cones the price difference can disappear by step 64.

The solver reverses scaling and cone transformations, then checks the
original model. A separator must have a strict gap and admissible prices.
For an improving half-line, the base must be feasible, the direction
must satisfy the homogeneous constraints, and the objective must improve.
A convex quadratic also needs exact `Qd = 0`. Roundoff that prevents a
proof leaves the solver free to continue. Only accepted witnesses can
change the status.

The [CPU panel](results/displacement.tsv) crosses ten ray fixtures with
f32 and f64, check intervals 1 and 64, and three budgets at tolerance
1e-8. Two feasible controls use the same settings.

| Step cap | Before, verified rays | After, verified rays | After, feasible controls solved |
| ---: | ---: | ---: | ---: |
| 2 | 0/40 | 36/40 | 6/8 |
| 32 | 0/40 | 40/40 | 8/8 |
| 4,096 | 22/40 | 40/40 | 8/8 |

The four remaining two-step misses were the offset QP. Both versions
reached the two-step limit on two bounded controls. Neither returned
a ray on a feasible control. The [GPU regression](../tests/conic/displacement.rs)
checks the same models with f32, a 32-step cap and a 1e-6 tolerance.
Both check intervals found valid prices or directions in all ten ray
cases and solved both controls on Metal.

## Ellipsoid separation

For the intersection of two convex hulls of ellipsoids, the automatic
single-threaded f64 solver can try a projected FISTA step with a weighted
average of extrapolated residuals. This follows
[Hough and Vavasis, section 6](https://optimization-online.org/wp-content/uploads/2026/10/esp-1.pdf#page=13).
Recognition requires a constant objective, two simplex rows, equalities
matching the coordinates and identity Lorentz blocks. The trial uses up
to half the iteration and time budgets, capped at 4,096 steps. Near
contact it can hand off to PDHG earlier. A small residual alone cannot
establish intersection.

[Six paired trials](results/ellipsoid-separation.tsv) per case alternate
the method order with checks every step, a 4,096-step limit, two seconds
and tolerance 1e-8. Each cell gives iterations for axial and rotated
coordinates. All trials agreed. The old automatic path and both forced
PDHG runs gave the same counts.

| Half-gap | PDHG | New automatic | Result on automatic |
| ---: | ---: | ---: | --- |
| 1/4 | 72 / 72 | 16 / 16 | Separated |
| 1/16 | Limit / limit | 59 / 53 | Separated |
| 1/64 | Limit / limit | 235 / 229 | Separated |
| 1/256 | Limit / limit | 969 / 931 | Separated |
| 0 | 123 / 157 | 436 / 733 | Touching |
| −1/8 | 77 / 58 | 215 / 229 | Overlapping |

The trial costs extra iterations when the hulls meet. The
[exact replay](../scripts/verify_conic_rays.py) reconstructs the binary64
values as rational numbers independently of Rust. It verified all 138
rays from the displacement panel and all 84 ellipsoid separators across
both builds. [Lean replay](../verification/README.md) additionally checks
live coupled QP and opposing-cone witnesses.

## Regression panel

The [paired CPU runs](results/cone-cblib.tsv) use the 41 models from
[conic assignments](results/conic-assignments.tsv) with automatic
selection, `direct,threads`, 0.5 seconds and tolerance 1e-6. Both builds
verified 30 of 41 with identical reported objectives and residuals on
those 30. Four `db` and five `joint_FC` cases plus `nql180` and `qssp180`
timed out. The [strict minimax pair](minimax.md) also passed at 1e-8 and
1e-9 and timed out at 1e-10 on both builds.

## Reproduce

Run the following from the repository root. The GPU commands require a
compatible adapter. The Python check reads the committed paired results.

```sh
JKOPT_PANEL_DEVICE=wgpu JKOPT_PANEL_TRIALS=2 JKOPT_PANEL_REPEATS=128 \
  mise exec -- cargo test --release --locked --features wgpu,hooks -p jkopt \
  --lib projection_panel -- --ignored --nocapture --test-threads=1
JKOPT_CONE_TRIALS=2 mise exec -- cargo test --release --locked -p jkopt \
  --features wgpu --test conic wgpu_projection_sessions -- --ignored --nocapture --test-threads=1
JKOPT_PANEL_DEVICE=cpu JKOPT_PANEL_TRIALS=1 JKOPT_PANEL_REPEATS=2 \
  mise exec -- cargo test --release --locked --features wgpu,hooks,cubecl/cpu -p jkopt \
  --lib cone_projection -- --ignored --nocapture --test-threads=1
mise exec -- cargo test --release --locked -p jkopt --test conic displacement_panel -- --ignored --nocapture
mise exec -- cargo test --release --locked -p jkopt --test conic compare_ellipsoid_separation -- --ignored --nocapture
python3 scripts/verify_conic_rays.py
mise run check-lean
```

For the parent comparison, copy the three files under
[`tests/conic/`](../tests/conic/) into the parent's `tests/` as standalone
targets and select the corresponding file stem for `--test`. The isolated
timer also needs [the harness](harnesses/cone_projection.rs) included as
a test module in `src/pdlp/gpu/cones.rs`. Extract the two projection
launches after `row_products` into `Cones::project` with the same argument
list as the new dispatcher. Pass the original row data, dual, candidate
and dual step. Use `grid(client, y.len)` for the scalar pass. Keep the
parent kernels and thresholds. Build the full solver timings separately
on the uninstrumented parent.

For CBLIB, follow the [input setup](minimax.md) and build each revision
with `mise exec -- cargo bench --locked --features direct,threads -p jkopt --bench cblib --no-run`.
Save each executable separately and supply the paths as follows.

```sh
mise exec -- uv run scripts/compare_cblib.py --method auto \
  --jkopt-pair "$before" "$after" --time-limit 0.5 --tolerance 1e-6
```

Repeat with `--only strictmin_2D_43_primal strictmin_2D_43_dual` and the
three tighter tolerances.
