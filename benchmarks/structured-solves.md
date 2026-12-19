# Structured solves and local feasibility

The largest gains on an Apple M1 Pro came from solving independent quotas
directly and projecting compact control QPs onto their active constraints.
The standard suites below had unchanged solved counts.

## Solver selection

Keep the problem class in the model. A linear objective needs no Hessian.
Use `with_quadratic` for convex QPs and `with_cones` for Lorentz blocks.
For a single CPU thread in f64, `Solver::new_auto` can exploit LP structure
and, with the `direct` feature, compact dense QPs. Use `Solver::new` for
conic problems and GPU iteration. Pass integer columns to `solve_milp`.
Update costs and bounds on the same session for repeated solves.

## CPU measurements

Values are median microseconds with minimum and maximum across seven
alternating release runs per build. The baseline was `86b2f1a`. Each
pair used the same method and settings. The machine also ran builds.
[Per-run measurements](results/structured-solves.tsv) include the noisy
small cases. No timing below includes parsing or model generation.

| Workload | Before, µs | After, µs | Speedup |
| --- | ---: | ---: | ---: |
| LIPMWALK warm update | 165.56 (152.25 to 169.52) | 9.46 (8.92 to 9.81) | 17.5× |
| LIPMWALK cold solve | 202.29 (186.08 to 206.46) | 9.73 (9.10 to 10.08) | 20.8× |
| 8,192 continuous choices | 995 (909 to 1,633) | 274 (229 to 506) | 3.6× |
| 8,192 binary choices | 23,850 (22,215 to 28,362) | 131 (129 to 176) | 182× |
| Lorentz cone with 100,000 tail entries | 54,535 (52,700 to 64,653) | 35,379 (33,607 to 42,450) | 1.54× |

**Control QPs.** Each run measures 36 updates and 36 fresh solves. The
table uses each run's median. Warm time includes changing costs and row
bounds. Cold time includes setup. Both builds used automatic selection
with default tolerance and one second per solve. For the baseline, the
LIPMWALK example called `new_auto` in place of `new_direct`.
The original path took 70 or 71 iterations. The projection trial took
four to six. An empty row in step 4 has an upper bound near −7e−18.
It cannot supply a projection direction. The final check still includes it.

Across the six updates the worst reported residual or gap fell from
8.18e−7 to 9.13e−16 or less. The largest absolute difference from
single-threaded HiGHS 1.16.1 fell from 3.64e−7 to 3.33e−11 or less
using the printed objective values. HiGHS read the same bytes with an
MPS extension and `qp_regularization_value=1e-12`. These are numerical
comparisons. The tiny negative upper bound precludes exact feasibility.

**Quotas.** Each run times one solve including solver setup per size and
method. The largest example selects 64 of 128 members in each of 64
independent groups. Both builds returned the unique selection and bound
133,120. Each signed unit flip changes the row load by one. Partitioning
the costs at the required count gives the marginal price in one pass.
It replaces 4,096 LP moves. The binary path finishes in presolve and
avoids the search whose profile was dominated by `Walk::repair`.
Shared columns or fractional adjustments fall back to the existing methods.
The speedup applies to independent quotas. Assignment with shared resources
requires a different algorithm.

**Cones.** One solve per run includes setup. Both builds took 45 CPU
iterations in f32 and checked the result in f64 against the analytic
optimum of √100000 at tolerance 1e−4. Ordinary tail norms now use a
single square root. Exceptional scales retain the scaled hypot reduction.

## Accuracy controls

Both builds solved 42 of 42 Netlib LPs through tier 1 at 0.5 seconds
each with automatic selection. Both solved the same 35 of 58 Maros
QPs with fewer than 5,000 nonzeros at 0.25 seconds each using CPU PDHG.
At a fixed 30,000 iterations with a five-second cap, both solved the
same 34 and stopped at the iteration limit on 24. These single passes
measure coverage. They do not establish a general speedup.

Only two solved QPs changed iteration counts in the fixed run. On
`qgfrdxpn`, the old point violated 24 local row tests with a maximum
relative violation of 0.122. After 256 repair sweeps the primal residual
was 1.90e−5. Relative objective error against the published value rose
from 2.89e−6 to 6.95e−6. On `qship04s`, 128 sweeps reduced objective
error from 1.52e−4 to 7.11e−6. Both builds passed the independent CBLIB
check on `chainsing-1000-1`, `chainsing-1000-2`, `chainsing-1000-3`
and `sambal` at 1e−6 with a one-second limit.

## Reproduction

Use the [benchmark setup](README.md) to populate the cached suites.
Build each revision with the same examples and save its CBLIB executable
before the next build. Pass the two executable paths to the comparison.

```sh
mise exec -- cargo run --locked --release --example quotas
mise exec -- cargo run --locked --release --features direct --example lipmwalk -- --auto
mise exec -- cargo bench --locked --bench netlib -- --method auto --tier 1 --time-limit 0.5
mise exec -- cargo bench --locked --bench maros -- --max-nnz 5000 --time-limit 0.25
mise exec -- cargo build --locked --release --bench cblib
python3 scripts/compare_cone_projection.py "$BEFORE" "$AFTER" --device cpu --tails 1000 100000 --rounds 7
```

For the iteration control, set `iteration_limit: 30000` in the Maros
benchmark settings and use `--time-limit 5`.
