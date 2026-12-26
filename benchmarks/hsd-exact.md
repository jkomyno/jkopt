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

The benchmark adapter records `lp_proof` only after a matching solver
marker. A verified discrepancy is marked `input_rounding` only after
a second, exact decimal replay. The report counts binary64 proofs,
reference agreement and these rounding cases separately across
complete trials. A late proof still counts as evidence. Only on-time
matches earn solved credit. Legacy rows supply no new proof evidence.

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

## Decimal unboundedness

Both archive labels are correct for the decimal LPs. The binary64
separators have zero margin on those inputs. The following independent
witnesses establish strictly improving half-lines for the decimals.

| Decimal LP | Nonzero starting coordinates | Nonzero direction coordinates | Objective slope |
| --- | ---: | ---: | ---: |
| [dws012-02_ub](results/hsd-exact/dws012-02_ub.decimal.tsv) | 848 | 6 | −71210241744249082819028428667223 / 947039719181870000000000000 |
| [atlanta-ip_ub](results/hsd-exact/atlanta-ip_ub.decimal.tsv) | 2,172 | 2 | −2011 / 78125000 |

For each model we recorded the basic columns and nonbasic rows of
a numerical feasibility solve, fixed the other columns at bounds or
zero, and solved the resulting systems of order 782 and 5,624 by
sparse elimination over rational numbers. The two directions use the
support of the numerical rays. On the first model two components
were reconstructed by solving tight homogeneous equations.

The [replay](../scripts/verify_decimal_hsd.py) pins both decompressed
MPS files by SHA-256. It reads decimal tokens as fractions, accumulates
the activities and slopes directly from the column records and checks
every row and variable bound for all nonnegative distances along the
ray. Removing the point, dropping the direction, zeroing its last
coordinate, duplicating a coordinate or inserting an unknown column
failed replay on both models. The decimal files use MPS column names.
This offline check leaves the solver and its binary64 score unchanged.

### A third discrepancy on an additional archive

The [additional panel](miplib-infeas-next.tsv) is separate from the
original 60. On `dws008-03_ub`, adding equations `c5925` through `c5932`
eliminates every column. In decimal arithmetic 7.7 − 7 × 1.1 = 0.
The binary64 right sides sum to −2⁻⁵¹. The [eight negative multipliers](results/hsd-exact/dws008-03_ub.tsv)
give a strictly positive separation of 2⁻⁵¹ on the parsed LP.

The [decimal witness](results/hsd-exact/dws008-03_ub.decimal.tsv)
uses 342 nonzero starting coordinates and nine direction entries.
We took a 338-column basis of a zero-objective HiGHS simplex solve
with presolve off, then solved the active equations over fractions.
We fixed seven ray coordinates to integers and solved the tight
equations `c10671` and `c10674` for `VAR14004` and `VAR248`.
Replaying the original input tokens gives objective slope
−26284201096791138024325904679821 / 1149239951985350000000000000.
Removing the point, dropping the direction, deleting its final entry,
duplicating that entry and adding an unknown column each failed replay.
This establishes the decimal archive label. The binary64 proof counts
as a disagreement in the scorecard.

## Recovery

The solver uses simplex to select active rows, then reconstructs small
bases with fraction-free elimination. It clears powers of two separately
for the fixed variables, each active row and the recession direction.
The verifier checks both halves against the original binary64 matrix
using integer significands and powers of two. Elimination stops if its
integer operations overflow. Replay splits each signed integer into up
to four exact 32-bit terms and accumulates the products before comparing
with a bound. It rejects a nonpositive denominator. The common denominator for
`30n20b8_ub` is 456189073074373301520.

For `eva1aprime6x6opt_if`, ordinary propagation left open columns.
Averaging pairs of homogeneous upper rows with matching coefficient
magnitudes cancels opposite signs exactly. Outward rounding and another
propagation pass give a finite box. Searching 5,473 homogeneous upper
rows and equalities supplied multipliers. Replay derives bounds anew
from the original rows. The independent check sums pairs as fractions
and obtains a strictly positive margin after one propagation pass.

### Exact anchors on the new models

The first `leo1_ub` point missed the first balance equation by about
1.47 × 10⁻²³. A compensated sum lost the residual. LP half-lines with
floating coordinates now compare each row to its endpoints by the exact
sign of the sum of products. This rejected the point and left both
models unsolved at 30 seconds. The following rational points pass the
independent [fraction replay](../scripts/verify_hsd.py).

| Model | Basis order | Point denominator | Iterations |
| --- | ---: | ---: | ---: |
| [leo1_ub](results/hsd-exact/leo1_ub.tsv) | 48 | 372787402737815912448 | 213 |
| [leo2_ub](results/hsd-exact/leo2_ub.tsv) | 43 | 654896826968702976 | 63 |

On the [22 additional dual archives](results/climb/hsd-anchors.tsv),
build 0 includes strict row checks (`380d339`). Build 1 adds rational
replay and reconstruction (`dd89186`). Verified half-lines rose from
10 to 12 in one three-second trial per model, alternating order. Both
also returned the binary64 contradiction for `dws008-03_ub`. Each
remaining case timed out, eleven before and nine after. Removing or
zeroing the denominator, dropping the final direction entry and removing
the first point coordinate each failed replay on both new witnesses.

Use the default-feature release `trace` binaries as the first two
arguments below. For both builds the timer includes solver construction
and solving. Model parsing, file I/O and independent replay are outside
the timer. The [runner](../scripts/replay_infeas.py) checks the compressed
hash and expected matrix dimensions. It restores small coefficients
that HiGHS omits before replaying the witnesses. It records a decimal
slope only after separate verification of a pinned decimal witness.

```sh
mise exec -- python3 scripts/fetch_infeas.py --additional
mise exec -- uv run --no-project scripts/replay_infeas.py "$before" "$after" \
  --additional --seconds 3 --only $(awk '$2 == "dual" {print $1}' benchmarks/miplib-infeas-next.tsv)
mise exec -- uv run --no-project scripts/test_replay_infeas.py
```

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

To check the three decimal witnesses, point `models` at the directory
of decompressed archive inputs and run

```sh
for name in dws012-02_ub atlanta-ip_ub dws008-03_ub
do
  mise exec -- python3 scripts/verify_decimal_hsd.py "$models/$name.mps" \
    "benchmarks/results/hsd-exact/$name.decimal.tsv"
done
```
