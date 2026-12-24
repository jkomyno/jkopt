# Sparse minimax norms

[Benchmarks](README.md) · [Paired CBLIB results](results/minimax.tsv) · [Independent check](conic.md#the-check)

The automatic CPU solver verified **30 of 41** CBLIB models at 10⁻⁶
within 0.5 seconds per model, up from 28 on `c62a627`. All 28 earlier
passes retained the same independently measured residuals and objectives.
The new passes were two representations of one problem.

The median relative gap on the same 28 models stayed at 1.28 × 10⁻¹⁰.
Including the two new passes raised the median to 1.92 × 10⁻¹⁰ across
all 30 verified models at the requested tolerance of 10⁻⁶.

| Tolerance | `strictmin_2D_43_primal` gap | `strictmin_2D_43_dual` gap |
| --- | ---: | ---: |
| 10⁻⁶ | 2.94e-08 | 4.42e-07 |
| 10⁻⁸ | 2.49e-09 | 2.49e-09 |
| 10⁻⁹ | 4.11e-10 | 1.49e-10 |
| 10⁻¹⁰ | TimeLimit | TimeLimit |

The 10⁻⁶ run covers all 41 models. Tighter runs cover just the two
`strictmin` models. The baseline timed out on both at every tolerance.
The other 11 timeouts at 10⁻⁶ were four `db` models, five `joint_FC`
models and the two 180 grids. Timings are local single runs. During
development one run overlapping compilation missed the dual deadline.

## How the solver handles these models

Both forms reduce to minimizing a common upper bound on the norms of
10,080 affine vectors, with 10,957 variables and 876 linear equalities.
The [reduction](../src/pdlp/direct/minimax/model.rs) also handles direct
affine cones. It checks the coefficient pattern and supports short cones
of two to five coordinates with at most 16 distinct columns per block.

The [Newton solver](../src/pdlp/direct/minimax.rs) reuses the sparse
factorization for the predictor and corrector. Near the optimum it
weights price corrections by the cone head multipliers and can correct
equality drift. It reconstructs the original variables and multipliers
before checking feasibility and the gap. Unsupported models continue
through the existing solver. A timed-out candidate counts as a failure.

## Reproduce

Build the CBLIB harness on each revision and save the executable path
printed by Cargo as a separate binary before switching revisions. Use
`before` and `after` for the two saved paths.

```sh
mise exec -- cargo bench --locked --features direct,threads --bench cblib --no-run
mise exec -- uv run scripts/fetch_cblib.py
mise exec -- uv run scripts/compare_cblib.py --method auto --jkopt-pair "$before" "$after" --time-limit 0.5 --tolerance 1e-6
for tolerance in 1e-8 1e-9 1e-10; do
  mise exec -- uv run scripts/compare_cblib.py --method auto --jkopt-pair "$before" "$after" --time-limit 0.5 --tolerance "$tolerance" --only strictmin_2D_43_primal strictmin_2D_43_dual
done
```
