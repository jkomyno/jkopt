# HSD witnesses and archive agreement

The [replay](results/hsd-exact/panel.tsv) covers the same 60 LP
relaxations as the [previous study](packing-and-plates.md#hsd). HSD
returned 42 infeasibility and 18 unboundedness certificates. All 60
passed Rust replay on the original binary64 LP, up from 56. **58 agree
with the archive**. The benchmark adapter still requires agreement to
credit a case. The four newly recovered witnesses also passed a separate
[Python fraction check](../scripts/verify_hsd.py) after HiGHS reread the
MPS files. The existing Lean suite covers other examples.

| Previous timeout | Certificate | Work | Time | Archive |
| --- | --- | ---: | ---: | --- |
| [30n20b8_ub](results/hsd-exact/30n20b8_ub.tsv) | Rational start and integer improving direction | 239 pivots | 5.0 ms | Agrees |
| [eva1aprime6x6opt_if](results/hsd-exact/eva1aprime6x6opt_if.tsv) | Separating multipliers after implied bounds | 9,243 pivots | 461 ms | Agrees |
| [dws012-02_ub](results/hsd-exact/dws012-02_ub.tsv) | Inconsistent unit balances | 0 pivots | 14.6 ms | Disagrees |
| [atlanta-ip_ub](results/hsd-exact/atlanta-ip_ub.tsv) | Inconsistent capacity | 0 pivots | 12.8 ms | Disagrees |

The three-second control `atlanta-ip_if` passed in 1.85 s. The
[154 feasible controls](results/hsd-exact/feasible.tsv) all passed at
1e-4 and 1e-8. Iterations, residuals and objectives matched the
[previous controls](results/packing-and-plates/feasible.tsv). The
controls overlapped builds, so use them for correctness only.

## Why two labels disagree

An improving direction does not establish a feasible starting point.
The two MPS files labelled unbounded contain decimal coefficients whose
rounding changes exact feasibility. Row indices here start at zero.

* On `dws012-02_ub`, adding rows 2046 through 2057 cancels every
  column. The binary64 right sides sum to 2⁻⁴⁹. Reading the original
  decimal tokens exactly gives 18.37 − 11 × 1.67 = 0.
* On `atlanta-ip_ub`, four sets of 13 flow equations each force one
  outlet to one. In row 12472 their coefficients are 0.534, 1.823,
  0.515 and 0.718. Row 1924 gives z ≤ 2x, so the extra term 3.59x − z
  is nonnegative for x ≥ 0. Those four input decimals sum to the
  capacity 3.59 exactly. Their stored values sum to 2⁻⁵³ more than
  the stored capacity.

Direct fraction arithmetic on the raw decimal tokens gave zero
separation in both cases. This leaves the decimal models unresolved
by these witnesses. Keep the two interpretations separate when
comparing solvers or changing input precision.

## Recovery

For integral LPs the solver uses simplex to select active rows, then
reconstructs small bases with fraction-free elimination. The verifier
checks the entire half-line on the original matrix with checked integer
products and sums. A nonpositive denominator, nonintegral coefficient
or overflow rejects the witness. The common denominator for
`30n20b8_ub` is 456189073074373301520.

For `eva1aprime6x6opt_if`, ordinary propagation left open columns.
Averaging pairs of homogeneous upper rows with matching coefficient
magnitudes cancels opposite signs exactly. Outward rounding and another
propagation pass give a finite box. Searching 5,473 homogeneous upper
rows and equalities supplied multipliers. Replay derives bounds anew
from the original rows. The independent check sums pairs as fractions
and obtains a strictly positive margin after one propagation pass.

## Reproduction

Use the solver changes in `eda2705` and the default-feature release `trace` harness, one solver thread and
two workers on the Apple M5 Pro. The panel lists the three- and
30-second limits. Use fresh output paths. The optional final argument
exports nonzeros after timing. Row prices use `y`, a feasible point and
direction use `x` and `d`, and `q` denotes a shared denominator for x.
The following example assumes the MPS file has been decompressed.

```sh
mise exec -- cargo build --locked --release --bench trace --message-format=json
JKOPT_METHOD=hsd "$trace" relaxation "$mps" 3 1e-4 0 "$marker" "$witness"
mise exec -- uv run scripts/verify_hsd.py "$mps" "$witness"
```

Append `--paired` to the last command for `eva1aprime6x6opt_if`.
For infeasibility the check prints the strict separation and number
of ordinary propagation passes. For unboundedness it reports the
objective improvement along the direction. Each linked TSV can be
used as the witness without rerunning the solver.
