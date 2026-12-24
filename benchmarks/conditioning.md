# Ill-conditioned nonlinear, linear and quadratic problems

[Benchmarks](README.md) · [Rust harness](harnesses/conditioning.rs) · [Paired runs](results/conditioning.tsv)

```sh
mise exec -- cargo bench --locked --bench conditioning
```

The harness prints TSV and needs no downloads. It solves 14 models at
1,024, 32,768 and 131,072 variables. The largest coordinate error is
measured against a known solution. This matters when small changes in the
equations produce large changes in the answer.

## Results

The new solver passed **42 of 42** cases in each of three rounds. The
baseline passed **6 of 42** each time. Across all 126 new solves, the worst
reported residual was below 6.73 × 10⁻⁹ and the maximum coordinate error
was below 4.77 × 10⁻⁹.

| Variables | Baseline passes | New passes | Slowest new median |
| ---: | ---: | ---: | ---: |
| 1,024 | 5/14 | 14/14 | 2.45 ms |
| 32,768 | 1/14 | 14/14 | 79.8 ms |
| 131,072 | 0/14 | 14/14 | 372 ms |

Each baseline round had 17 timeouts, 12 iteration limits, six small-step
stops and one inaccurate solution. On the 1,024-variable Poisson QP the
baseline reported `Optimal` with residual 6.84 × 10⁻⁹ and coordinate error
8.00 × 10⁻⁵. The new solve recovered the target exactly in binary64.

The [varied Rosenbrock test](../tests/nlp.rs) illustrates why the two
criteria matter. All 16 starts converged at a requested tolerance of 10⁻⁸,
but one missed the coordinate target with error 1.77 × 10⁻⁸. Requesting
10⁻⁹ brought all 16 below 2.26 × 10⁻⁹ coordinate error.

## What counts as a pass

Each solve must finish within two seconds, return `Converged` or `Optimal`,
and have a finite objective, reported residuals and maximum coordinate
error. Each residual and the coordinate error must be at most 10⁻⁸.
For NLPs, `primal` is the maximum row violation and `kkt` includes the
projected Lagrangian gradient and row complementarity. For LPs and QPs,
`primal` is relative feasibility error and `kkt` is the largest of the
relative primal residual, dual residual and gap. These quantities have
different scales. Compare them within a family.

The baseline is `9392fa7` with this benchmark added. Both builds used
the same Rust harness, default features, binary64 and one CPU thread on
an Apple M5 Pro. Three rounds alternate which build runs first. Timers
include setup, callbacks and solving. Model generation and error checks
are outside the timer. The solver's time limit is cooperative. A run
that exceeds two seconds including setup fails the benchmark even if
the solver returns a successful status. Nonlinear runs also have a
100-step limit. Some runs overlapped repository checks.

## Independent check on published QPs

The [Maros–Mészáros archive](maros.md) uses the automatic method with the
`direct` feature. The [independent verifier](../scripts/verify_maros.py)
reads the pinned inputs with HiGHS and recomputes residuals from exported
points. The QP gap sums absolute complementarity errors and divides by
one plus the absolute primal and dual objective values.

| Tolerance | Seconds per solve | Verified | Median relative gap | Largest relative gap |
| ---: | ---: | ---: | ---: | ---: |
| 10⁻⁴ | 10 | 138/138 | 4.14 × 10⁻¹¹ | 3.75 × 10⁻⁶ |
| 10⁻⁸ | 2 | 138/138 | 1.36 × 10⁻¹⁴ | 2.67 × 10⁻⁹ |

The [per-model results](results/conditioning-maros.tsv) include timings
from the Rust harness and residuals from the verifier. Both runs matched
137 published objectives within 1%. The exception was `liswet8`. Its
computed objective 714.47005903 lies inside the [independently checked
interval](maros.md#full-automatic-qp-sweep) for the pinned file.

```sh
points=$(mktemp -d)
mise exec -- cargo bench --locked --bench maros --features direct -- --method auto --max-nnz 2300000 --time-limit 2 --tolerance 1e-8 --points "$points"
mise exec -- uv run --python 3.15 scripts/verify_maros.py "$points" --max-nnz 2300000 --tolerance 1e-8
```

## Where the difficulty comes from

* `spectrum` uses diagonal quadratic weights from 1 to 2²⁶. The quartic,
  box and paired variants add fourth powers and use weights up to 2²⁰.
  The paired models require adjacent coordinates to sum to zero. The
  uneven variant varies curvature within each pair and starts infeasible.
  The coupled model penalizes squared differences between neighbors.
  All minimize at zero.
* `near` and `dependent` pair two equations with the same cubic term.
  Subtracting the unscaled equations leaves 2⁻¹⁶ or 2⁻²⁴ times the second
  variable. This makes zero the unique feasible point. The paired and
  nearly dependent rows use scales from 2⁻¹⁵ to 2¹⁵.
* The Poisson models use a tridiagonal second difference with diagonal 2
  and neighbors −1. Its condition number grows quadratically with size.
  The LPs scale individual rows and use either equalities or active lower
  bounds. The unconstrained QP uses this operator as its Hessian. The
  linked QP uses varying diagonal curvature and scaled pair sums.
* The shuffled LP and QP permute the rows of an upper triangular matrix
  with irregular row lengths. Their targets use sine values. For all
  LPs and QPs the harness constructs the right-hand side from a target
  point and the linear cost from that point and known row prices.

## How the solver handles these models

Large nonlinear solves estimate curvature from consecutive gradient
changes. A diagonal step requires consistent signs and scales on at
least half the coordinates and a spread of at least 10,000. The line
search can expand short steps and interpolate between derivative values.

For sparse systems, breadth-first ordering can bring coupled rows and
columns close together. The solver equilibrates the rows and columns,
uses pivoted band LU, then corrects the solution using compensated
residuals on the original equations. Square equality systems can solve
for the primal point before recovering prices. The trial declines wide
graphs, singular factors and candidates that fail the original checks.
The [nonlinear solver](nlp.md) and automatic LP and QP methods retain
their fallback paths.

These are deliberately structured stress tests. They do not measure
global nonlinear optimality, dense factorization or performance against
other solvers.
