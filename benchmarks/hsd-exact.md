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

## Additional archive replays

We froze [67 more LPs](miplib-infeas-next.tsv) from the
[archive](https://github.com/MIT-Lu-Lab/MIPLIB2017-Infeas). The
collection labels 45 infeasible and 22 unbounded. It adds 52 distinct
model names. These became development cases once we inspected the
misses. The original 60 remain regression controls.

**All 127 binary64 witnesses passed independent fraction replay** at
`10d851f`. Of these, 124 matched the archive and three disagreed.
All three disagreements have separate exact decimal proofs above.
The final run contains 88 infeasibility and 39 unboundedness proofs.

| Panel | Verified at 3 s, start | Verified at 3 s, final | Verified after retries, start | Verified after retries, final | Final strict matches |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Original 60](results/climb/hsd-orig-replay.tsv) | 51 | 53 | 59 | 60 | 58 |
| [Additional 67](results/climb/hsd-extra-replay.tsv) | 38 | 55 | 49 | 67 | 66 |

We used fresh CPU f64 `trace` processes, one solver thread and 1e-4.
Each LP started with three seconds. Only an absent Rust proof triggered
a new solve with a 30-second limit. Each table cell counts models once.
The exports include every attempt. Nineteen final calls reached their
first limit, seven original and twelve additional. Every retry returned
a proof within the new limit. The strict score requires an on-time
matching label and successful replay. Times exclude file I/O and replay.

Build 0 of the [original](results/climb/hsd-orig-pair.tsv) and
[additional](results/climb/hsd-extra-pair.tsv) pairs is `1c9a633`.
Build 1 is the intermediate `bb864ad`. We alternated their order by
model. The final replay above used a separate run after fixing a
regression, so use the counts for coverage only. At the start we saw
17 final timeouts, an incorrect optimum on `satellites2-25_if` and an
invalid half-line on `leo1_ub`. The latter raised an error during
independent replay. The runner preserved the rejected result.

### Checking the witnesses

At 1e-4 the starting worker reported an optimum on `satellites2-25_if`
in both attempts. HSD now checks for an unusually small aggregate
dual residual together with a material primal mismatch before
accepting such a point. It gives the auxiliary feasibility search a
chance to find a separator. If the budget ends during that check,
the worker reports the limit. The 30-second replay proved infeasibility
in 37,302 steps.

The exact product signs and integer recovery above fixed the invalid
`leo1_ub` point. For a separating price vector the verifier also has
a wider fallback after an overflowing sum. A large finite row bound
remains finite even when the external reader would usually interpret
it as infinity.

### Recovering missing proofs

- When the embedding repeatedly sees a large primal mismatch, a
  zero-cost phase I problem can supply prices on an open variable box.
  Sparse groups of heavily priced rows can expose a smaller contradiction.
  Every proposed price vector goes back through the original rows.
- If propagation fixes enough additional variables, minimize a common
  slack on all finite row sides. Subtract the upper-side price from
  the lower-side price before trying the original separation test.
  This recovered `neos-4409277-trave_if` in 4,096 iterations.
- An improving ray also needs a feasible anchor. Unit-sum constraints
  can admit a short exact correction around an interior point. For
  tall systems with many free columns, the [projection](../src/pdlp/certificate/integer/projection.rs)
  substitutes unit equalities before combining pairs of opposite
  inequalities. It caps fill, solves the reduced system and lifts
  the result with checked integer arithmetic. On `stockholm_ub`
  the replayed direction improves the objective by exactly one.

On `eva1aprime6x6opt_if`, an early search for an improving ray
prevented a much smaller feasibility problem from running. The
[four-worker comparison](results/climb/hsd-paired-bounds.tsv)
isolates the regression. Builds 0 and 1 (`8c9abfe` and `6b31a46`)
needed 9,243 iterations. Build 2 (`bb864ad`) timed out at three seconds
and also missed 30 seconds in the paired run. Build 3 (`10d851f`) checks
for finite implied bounds first and again used 9,243 iterations.
A new test reproduces this failure with four free variables and a
400-iteration limit.

On the [77 feasible LPs](results/climb/hsd-feasible.tsv) at 1e-4 and
1e-8, builds 0 and 1 of the archive pair each passed 154/154 independent
checks at 60 seconds. The intermediate build spent 36,342 more iterations
at the loose tolerance and 34,201 more at the tight tolerance. The
auxiliary searches still have a cost on feasible problems.

Use the release `trace` binary from `10d851f` for the final replay.
The runner hashes the inputs before solving. Both witness directories
must be new. The first call uses the original panel.

```sh
mise exec -- cargo build --locked --release --features direct,threads --bench trace --message-format=json
mise exec -- python3 scripts/fetch_infeas.py
mise exec -- python3 scripts/fetch_infeas.py --additional
mise exec -- uv run --no-project scripts/replay_infeas.py "$trace" \
  --seconds 3 30 --witnesses original
mise exec -- uv run --no-project scripts/replay_infeas.py "$trace" \
  --additional --seconds 3 30 --witnesses additional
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

## Choosing a starting bound in phase one

When every variable has finite bounds and there are more rows
than columns, phase one can start each nonbasic variable at the
endpoint nearest the current HSD point. This changes the pivot
sequence. Any proposed certificate still has to separate the
original rows.

On the [paired archive replay](results/climb/hsd-bounded.tsv),
106 of 127 proofs passed the fraction check at three seconds,
up from 104. Label agreement rose from 101 to 103. The two
gains were `piperout-d27_if` and `tbfp-network_ub`. No case lost
a proof. The 101 common matches took 491,404 and 479,844 steps.
Each of the 21 new timeouts produced a checked proof in a single
30-second retry. Overall, 124 proofs agree with the archive.
The same three decimal discrepancies remain.

The full pair includes the [wide basis and zero-cost changes](hillclimb.md#starting-a-feasible-basis-and-proving-conflicts).
Three further pairs isolate the starting bound. All three new
`piperout-d27_if` proofs finished in 0.604–0.648 s. All three old
calls timed out. On `piperout-d20_if` the iteration count fell
from 16,940 to 6,501 and median instructions fell 44.4%. On
`neos-950242_if` the count rose from 5,062 to 5,730 and median
instructions rose 27.1%. A separate pair on `genus-sym-g62-2_if`
took 29.707 and 30.093 s. Both proofs verified. The second missed
its deadline. The 25.579 s retry in the full replay is a separate
observation.

All 58 Netlib conflicts and 144 generated conflicts passed the
three-second check. The [feasible controls](results/climb/hsd-bounded-controls.tsv)
retained every objective and residual on 52 Netlib and 240 generated
solves. Across 60 generated pairs, steps fell from 31,458 to 30,892
at 1e-4 and from 35,052 to 34,159 at 1e-8. One case needed more
steps at each tolerance.

Use release `trace` binaries with `direct,threads`. For `quiet`,
build 0 uses the phase-one code at `e8c176f`. Build 1 adds
`90a24fb`, `40a42b6` and `2229f02` in sequence. The `retry` rows
use that final binary alone, indexed 0. For the other pairs use
the same HSD code before and after `2229f02`. Run the original
and additional archives separately. Pass `--seconds 3 30` to
include an independent retry of each unresolved case. The hardware
counter option requires macOS.

```sh
mise exec -- uv run --no-project scripts/replay_infeas.py \
  "$before" "$after" --seconds 3 --only piperout-d20_if neos-950242_if --rounds 3 --instructions
mise exec -- uv run --no-project scripts/replay_infeas.py \
  "$before" "$after" --additional --seconds 3 --only piperout-d27_if --rounds 3 --instructions
for panel in boxed over large; do
  mise exec -- uv run --no-project scripts/replay_infeas.py \
    "$before" "$after" --generated "$panel" --seconds 3
  mise exec -- uv run --no-project scripts/replay_hsd_controls.py \
    "$before" "$after" --panel "$panel" --seconds 3 --tolerance 1e-4 1e-8
done
```
