# LP certificate repair experiment

## Frozen protocol

Use the CPU release example without optional features. Fit prices using
only the parsed minimization LP and its PDHG iterate. Do not feed solutions,
fold output or reference values into either repair. Relax integrality and
skip indicators and nonlinear models. Restrict exact replay to integral
finite data of absolute value below 1e9, including the offset. Infinity
is represented separately. An unsupported LP goes to the ordinary automatic
solver and is excluded from the integral cohort.

The calibration set consists of decomp2, neos-3004026-krka and the
development inputs listed in the reproduction section. Reserve every
cached model from the unseen, transfer and difficult manifests for the
first held-out measurement (64 files). These were outside the three
original signed-repair sweeps. Other solver experiments have used them.

Give each arm one second of wall time from parsing in-memory MPS text to
original-coordinate replay. Exclude file I/O and decompression. Rotate the
starting arm between inputs. Stop launching speculative work halfway
through the budget. Deadlines are cooperative. Count any result after
one second as a miss, including a late exact replay.

* Normal runs the automatic solver directly.
* Raw uses at most 256 CPU PDHG iterations, 250 ms and tolerance 1e-8.
  Try direct rational reconstruction, then verify the 1/30 primal and
  integer dual guess without edits.
* Fold groups at most eight classes of identical cost and bounds and
  32 row signatures, solves the small LP, lifts it and projects equality
  prices. The grouped solution is only a guess.
* Full and priority start with the same PDHG and direct reconstruction
  as raw. Freeze the primal guess at round(30x). For each price denominator
  in 1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 30, 48, 60 try rounded prices,
  up to four sweeps of equality correction, and an independent projection
  of equality prices with the other prices held fixed. Skip corrections
  identical to the rounded vector. Reject missing supported endpoints
  before moving. Full uses four unrestricted passes. Priority ranks the
  signed mask first and retries unrestricted moves on failure.
* Every failed arm can use the remaining time for a fresh automatic solve.
  A floating solver status alone never earns an exact solve. Direct
  reconstruction proposes common denominators up to one million per vector.
  Only checked integer replay of feasibility, endpoint support and equal
  primal and dual costs on the original parsed model accepts a result.

Compare priority with the union of raw, fold and full, both before fallback
and end to end. Also compare both repairs with the raw and fold union.
Record losses against normal and against the other arms. Union coverage is
a diagnostic upper envelope across independent runs.

## Reproduction

Development inputs include chromaticindex1024-7, chromaticindex512-7,
cod105, neos-1171737, neos-950242, neos859080, fhnw-binpack4-4 and
enlight_hard alongside the two calibration targets.

Use the cached MPS archives from this project, one CPU thread and a
release build without optional features. From the project root run

```sh
mise exec -- cargo test --locked --example cert_repair
mise exec -- cargo build --locked --release --example cert_repair
python3 scripts/run_certificate_repair.py anchors > /tmp/anchors.tsv
python3 scripts/run_certificate_repair.py held > /tmp/held.tsv
python3 scripts/run_certificate_repair.py reverse > /tmp/reverse.tsv
python3 scripts/compare_certificate_repair.py /tmp/{anchors,held,reverse}.tsv
mise run check
mise run check-lean
```

The example also takes ordinary uncompressed MPS paths. The Python runner
verifies the input hashes in the benchmark manifests before decompressing.
The comparison script checks the logged arithmetic, paired costs, deadlines
and edit claims. The Rust example performs the exact LP replay. The project
Lean check exercises its existing suite. It does not formally verify this
example or the translation from MPS to the parsed f64 coefficients.

## What qualifies as a certificate

Stack the original rows with the identity rows for the variable bounds.
Row and box prices are y and c − Aᵀy. Positive prices force the lower
endpoint and negative prices force the upper one. A missing required
endpoint rejects this price vector. A failed search or an empty supported
face cannot establish infeasibility of the LP.

A failed row requires some coordinate to move in a helpful direction.
Two packed rows with disjoint helpful direction sets require different
edits, because a single coordinate cannot both increase and decrease.
The code reconstructs the directions for the selected rows, checks
disjointness, and takes the larger of the signed and unsigned counts.
It compares the final point with the original rounded guess, including
changes made when clamping to the supported box. Only equality with that
bound proves the fewest edits among all optima, including off-grid ones.
The packing is independent of optimality. Replay checks every original row,
box, supported endpoint and the objective identity with checked i128
arithmetic. Unsafe arithmetic causes the affected attempt to abstain.

## Reading the data

Each row describes a separate run. Divide `objective_num` by `dx` for the
original objective including offset. `dy` is the dual denominator.
`attempts` counts price vectors tried, `rejected` counts unsupported faces
before moves and `searches` counts move searches, including retries.
`iterations` counts initial PDHG iterations, with zero for other routes.
`minimum` applies only to repair results.

The four additive nanosecond fields are setup (parsing, input checks and
solver construction), search (including failed attempts, reconstruction
and remaining overhead), exact replay (all calls), and fallback (the
automatic solve itself). A rejected fold's grouping time is in search.
`first_end_ns` marks the end of the primary attempt. `total_ns` includes
everything through the final result. `verified_ns` is populated only for
in-budget exact optima. An ordinary floating-point Optimal status can still
lead to abstention. Medians use only verified runs, with losses reported
separately.

## Results at 8f724ac

On Apple M1 Pro, both [initial](results/repair-frozen.tsv) and
[repeat](results/repair-anchor.tsv) calibrations reproduced the exact
optima and minimum edit counts. Both packings tied. PDHG stopped on
its own at 99 iterations on the second case. The first calibration
overlapped verification work and the automatic solver exceeded the
deadline on decomp2 once. The table shows the repeat, in milliseconds
through verification.

| LP | Objective | Edits | Normal | Raw with fallback | Fold | Full | Priority |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| decomp2 | −160 | 691 | 537.85 | 598.99 | 21.51 | 99.45 | 100.05 |
| neos-3004026-krka | 0 | 2,145 | 159.67 | 196.68 | 14.75 | 56.22 | 55.53 |

In the [forward](results/repair-held.tsv) and [reverse](results/repair-reverse.tsv)
sweeps, two inputs had indicators (stoch-vrpvrp-s5v2c8vrp-v2c8i and
supportcase27i). Of the 62 remaining LPs, 34 were outside the integral
replay domain. The other 28 produced identical coverage in both orders.
The forward run shared the machine with project checks. Each arm had
five late results on those 28 LPs in each order.

| Arm | Exact before fallback | Exact total | Median verified ms forward | Median verified ms reverse |
| --- | ---: | ---: | ---: | ---: |
| Normal | — | 10 | 11.24 | 10.10 |
| Raw | 2 | 10 | 59.36 | 58.69 |
| Fold | 1 | 10 | 7.68 | 7.08 |
| Full | 3 | 10 | 61.56 | 59.35 |
| Priority | 3 | 10 | 62.35 | 60.80 |

Before fallback both repairs added supportcase4 beyond the two raw or
fold successes. Its cost was zero, and two edits matched both bounds.
In the reverse run it took 104.34 ms with priority and 9.16 ms with
normal solving. The other primary successes were an already exact raw
point on enlight8 and zero edits on no-ip-65059. Priority added zero
beyond the union of raw, fold and full. With fallback every arm solved
the same ten LPs, so none added or lost coverage.

Priority rejected 215 of 665 and 215 of 669 price guesses before moves.
It made 897 and 904 search calls against 459 and 463 unrestricted calls.
Neither corrected nor projected prices supplied a new held-out certificate.
Both repair arms were slower than normal on every shared success in both
orders. The median paired priority slowdown was 47.06 and 41.41 ms.
Priority was slower than full on seven and eight shared successes.

Keep repair opt-in for minimum-edit diagnostics. Prefer normal solving for
general LPs and test folding first on highly repetitive inputs. The
calibration speedups over normal solving did not generalize here.

## Paired rational reconstruction after normal solving

The opt-in `cert_repair --fractions` example solves each LP once with
`Solver::new_auto`. It keeps the original reconstruction first and invokes
the retry only after an in-budget miss. It passes both proposals through the
same checked integer `exact::replay`. No production setting changes. The
existing Lean suite does not prove the new candidate generator.

Given a current denominator d, take successive continued-fraction convergents
of |dv| for the next coordinate v. For a convergent denominator q, let D = dq.
Accept the first D with distance from Dv to the nearest integer below the
tolerance, then replace d by D. This heuristic depends on coordinate order.
It can lose earlier matches. Exact replay alone accepts the final vectors.

The original scan uses an absolute numerator tolerance of 1e-8 and a scale
cap of one million. The retry uses min(1e-12 D, 0.49) and a cap of 10^15.
Both retain the 2^52 limit on scaled floating-point magnitudes. Three
diagnostic variants use the same returned vectors. `cf_strict` changes only
the generation rule, `cf_scaled` also changes tolerance, and `cf_wide`
instead changes the cap. Each added zero exact certificates on both suites.

The `blocks` diagnostic snaps values within 1e-8 of a box endpoint and joins
the remaining columns incident to rows within 1e-7 of an endpoint. It proposes
local primal denominators, recombines by checked LCM and uses the retry dual.
The original rows, including those omitted from the graph, and the original
objective identity must pass replay. The LCM may overflow. Each of the ten
unresolved development cases after retry, excluding timeouts, reported one
primal component. No block-only success occurred.

### Reproduce

Run from the root using the local CPU benchmark cache.

```bash
mise exec -- cargo test --locked --example cert_repair
mise exec -- cargo build --locked --release --example cert_repair
for suite in development stress; do
  python3 scripts/run_fraction_replay.py "$suite" > "/tmp/$suite.tsv"
  python3 scripts/run_fraction_replay.py "$suite" --reverse > "/tmp/$suite-reverse.tsv"
  python3 scripts/compare_fraction_replay.py "/tmp/$suite.tsv" "/tmp/$suite-reverse.tsv"
done
```

The development cohort is the 28 integral models from the original held run,
used to tune this retry. For a separate test, take stress manifest names
outside unseen, transfer, difficult, Netlib, MIPLIB and holdout, capped at
32 MiB decompressed. Of 17 inputs, four were outside integral replay
(eilC76-2, flugpl, gr4x6 and neos-913984). The runner verifies manifest hashes.
Both orders had identical classifications, scales and objectives.

| Cohort | Eligible | Original exact | With retry | Late | Rejected by replay | No candidate |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Development | 28 | 10 | 13 | 5 | 7 | 3 |
| Stress | 13 | 10 | 10 | 1 | 1 | 1 |

The three gains were bppc8-02, mik-250-20-75-5 and nsa. Across the two
orders their retry proposal plus replay took 44–108 microseconds rounded
to whole microseconds. Across all 26 development retries including misses,
the range was 8–568 microseconds. These are additional costs after solving.
The separate sample showed no coverage gain. Keep the retry experimental.

Saved rows are in `results/fractions-{development,stress}{,-reverse}.tsv`.
The shared time starts at parsing in-memory text and ends at solver return.
The retry total includes the original attempt. Other diagnostics charge
shared time plus their own attempt. Times exclude printing, file reads and
decompression. Results exceeding one second are late. The x and y fields
contain denominators or generation failure reasons. Original generation
reports unresolved without a finer reason. Rejected includes checked
arithmetic failure in replay. Divide objective_num by x to recover cost.
The comparison script checks timings, shared runs and consistent exact
objectives. It does not independently verify the LP.

## Dual recovery before primal repair

Run the CPU example with `--dual`. Unlike the earlier grid repair, this experiment
optimizes and ranks dual lower bounds before attempting a full-dimensional
primal repair. No reference objective, reference primal or automatic solver
result enters the four early-price arms.

For integral input, use checked i128 arithmetic to score y = Y/d with d > 0.
Write h(v,l,u) for v times the lower endpoint if positive, v times the upper
if negative and zero otherwise. For R = dc − AᵀY, the lower bound numerator is

    d offset + sum_i h(Y_i, l_i, u_i) + sum_j h(R_j, L_j, U_j).

Missing endpoints or unsafe arithmetic invalidate the proposal. Retain the best
comparable bound. For feasible x the difference from d times its objective
is a sum of nonnegative support gaps. The bound is attained exactly when each
nonzero price selects an attained endpoint. Tighten those rows and boxes,
then seek any feasible point there. A failed search says nothing about
infeasibility of the original LP. Zero scale in a log means unavailable.

### Methods

* Zero uses y = 0. Rounded takes the best bound from the 14 original denominators.
* Cold partitions rows by bound type. Warm also bins the signed early price,
  rounded after scaling its maximum absolute value to 32. Rounded and warm share
  the same run of up to 64 PDHG steps with a cooperative 100 ms limit.
* For each partition, add the rows and their bounds within each group. Solve
  this relaxation by simplex. Lift each reconstructed multiplier unchanged to
  each row of its group and score it on the original LP. Split each group by
  whether the relaxed primal is below, inside or above the individual intervals
  with 1e-8 tolerance. Preserve the parent group when splitting. Stop after
  eight rounds, before exceeding 512 groups, on no split, on solver failure
  or at the cooperative price-search limit of 250 ms. Intermediate simplex
  solutions guide refinement. Only a final unsplit point is tried directly.
* Each split preserves every previous common price assignment. Hence the best
  attainable lower bound cannot decrease. An exact feasible aggregate cannot
  hide a strict violation without another member compensating on that side.
  Refinement need not strictly improve cost. Early termination and rational
  reconstruction may leave the best restricted bound undiscovered.
* Reuse starts independently with normal solving, original reconstruction and
  the wide fraction retry. It keeps reconstructed prices even if primal replay
  fails, compares them against rounded prices, and charges all attempts.
  The original and wide successes within this arm form the paired baseline.
* If the proposed lift fails or is absent, solve the supported face with zero
  objective. After failure, try one deterministic linear objective on bounded
  coordinates to select another point. Accept only if the existing
  `exact::replay` passes with the original objective, rows, bounds and prices.
  A secondary objective supplies a candidate and has no certification authority.

### Results

One second per arm from parsing through acceptance, excluding file reads,
decompression and printing. Each arm includes its share of setup and the full
cost of any shared solve it uses. Forward and reverse orders gave the same
sets of exact successes. These are counts of LP relaxations.

| Cohort | Eligible | Zero | Rounded | Cold | Warm | Normal + fractions | Reuse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Development | 28 | 4 | 3 | 7 | 10 | 13 | 15 |
| Stress | 13 | 2 | 2 | 2 | 6 | 10 | 10 |
| Holdout | 24 | 3 | 1 | 4 | 5 | 9 | 9 |
| Total | 65 | 9 | 6 | 13 | 21 | 32 | 34 |

Development and stress follow the fractions protocol above. Earlier experiments
used both. The holdout manifest supplied 60 models, with six unsupported and
30 outside integral replay. The rules were fixed for the holdout runs. This
manifest has also been used for earlier grid experiments.

On 48 models with both bounds available within the deadline, warm beat
rounded on 40, tied seven and lost one. Seventeen were unpaired. Against
objectives independently checked by replay in any arm, the initial warm
bound matched on 10 and the refined bound matched on 21. Every observed
final warm match had a verified primal. This cannot diagnose dual quality
on the remaining models without a known optimum. Warm was faster than the
normal plus fractions baseline on two of 19 common successes in both orders
(manna81 and neos-3045796-mogo). It missed 13 baseline successes.

Both gains came on development models. On 10teams the rounded bound was
13702/16, the first warm bound 53157/60 and the final bound 3668/4.
Warm replayed an optimum of 917 in about 282–283 ms. Reuse recovered
prices with denominator one and certified another point at 917 in 126–128 ms.
On neos-5182409-nasivi the zero price already sufficed. The secondary objective
enabled replay at zero, even in the zero arm. Neither gain requires grouping
when normal prices are available. Keep all methods opt-in.

### Reproduce the dual runs

```bash
mise exec -- cargo test --locked --example cert_repair
mise exec -- cargo build --locked --release --example cert_repair
for suite in development stress holdout; do
  python3 scripts/run_fraction_replay.py "$suite" --dual > "/tmp/dual-$suite-forward.tsv"
  python3 scripts/run_fraction_replay.py "$suite" --dual --reverse > "/tmp/dual-$suite-reverse.tsv"
  python3 scripts/compare_dual_replay.py "/tmp/dual-$suite-forward.tsv" "/tmp/dual-$suite-reverse.tsv"
done
```

See `results/dual-{development,stress,holdout}-{forward,reverse}.tsv`.
Bound, objective and initial bound are bound_num/dy, objective_num/dx and
first_num/first_dy. Shared time covers parsing and the applicable initial solve.
Price time includes grouped solves or attempts at direct reconstruction for
reuse. Total includes subsequent recovery and replay. Late answers are misses.
A bound alone is never counted as an optimum. The audit checks reported
arithmetic and paired coverage. The Rust tests compare support scores with
exhaustive enumeration and exercise splits. The general Lean suite covers
existing solver claims only.

## Minimum primal denominator on the optimal face

Exploratory example on working tree based on 0bf1c7f. Use the existing benchmark
cache from the reconstruction study. Run from the jkopt root with Python 3.10+
and the repository Rust toolchain. These commands keep new runs in a temporary
directory so the archived measurements survive timing variation.

```sh
cargo build --locked --release --example cert_repair
cargo test --locked --example cert_repair
out=$(mktemp -d)
for suite in development stress holdout; do
  JKOPT_DUMP_GRID=1 python3 -B scripts/run_fraction_replay.py "$suite" --denominator > "$out/denominator-$suite-forward.tsv" 2>> "$out/grid.log"
  python3 -B scripts/run_fraction_replay.py "$suite" --denominator --reverse > "$out/denominator-$suite-reverse.tsv"
done
python3 -B scripts/make_grid_proofs.py < "$out/grid.log" > "$out/grid-proofs.jsonl"
```

Audit the archived results and witnesses independently of the optimizer.

```sh
python3 -B scripts/compare_denominator.py
python3 -B scripts/grid_certificate.py
python3 -B scripts/test_grid_certificate.py
python3 -B scripts/check_10teams_grid.py
```

The two orders reuse the same 65 integral-data LP relaxations. Each starts with
a one-second budget for a checked pair, allowing zero and hash objective
fallbacks on the price-supported face. Exact replay succeeds on 15/28 development,
10/13 stress and 9/24 holdout models. These sets were examined previously.
The TSV objective is a numerator over dx. The objective denominator divides
every admissible scale. For each forced equation, the gcd of its coefficients
divided by its gcd with the RHS also divides every admissible scale. Combine
these divisors by lcm during sparse elimination. The forward column records
the first sweep, face_divisor includes the second. Elimination has a 500 ms
cooperative budget and a width cap of 2048. Partial elimination can miss factors.

Of 34 seeds, 4 met the objective bound, 9 met the forward bound and 10 met
the final bound. On the other 24 each search has 150 ms after shared work.
Zero, hash and guided secondary LP objectives hit the bound on 1, 3 and 1.
The two integer searches have a 128-node cap. Plain targets the objective
denominator and hits on 2. Grid targets face_divisor and hits on 8, including
4 on holdout. Zero in a search result means no accepted answer. A miss cannot
exclude a scale. All accepted points undergo exact replay. The model order
changed, arm order stayed fixed. Both runs gave the same counts. Median
elimination time was 2.70–2.73 ms across 34 seeds, median grid search time
30.62–31.72 ms versus 20.30–20.53 ms plain across 24. These exclude seed
recovery and offline proof generation. No end-to-end speed claim follows.

On the eight hits, estimated primal payload (denominator and zigzag numerators
in base 128) fell from 31,804 to 30,586 bytes. Only four shrank. The count
excludes dual, proof and framing. For 10teams the denominator went from 21,816
to 2 at cost 917. For opt1217 it went from 2,244 to 561 despite an objective
denominator of 187. For mik-250-20-75-5 even 1,225,224,000 is minimal.

Each line of results/grid-proofs.jsonl gives name, x/dx, y/dy, modulus and
sparse [index, weight] pairs. The checker hashes the cached MPS, parses only
the supported benchmark dialect, recomputes reduced costs and checks primal
feasibility, dual support and equality of costs with integers. Forced equations
are numbered from zero in input row then box order, retaining fixed or nonzero
price entries, followed by the cleared objective equation. If the weighted
coefficients vanish modulo m and the weighted RHS is B, every optimal z/d
satisfies m | Bd. The checker requires m/gcd(m,B) = dx. Thus the same file
proves attainment and minimality. The generator expands elimination steps and
combines fractions by Bezout. Verification needs neither step. The parity
script finds a separate 190-equation proof for 10teams with RHS sum 65.
The tests remove nontrivial weights and double both numerator and scale while
preserving the optimum. The checker rejects both corruptions where applicable.

## Coordinate projections on the 16 remaining faces

Exploratory follow-up on the same working tree. This is postprocessing of
jkopt seeds with HiGHS 1.16.1 via Python. It changes no production solver
path. The Rust example exports the starting pair when JKOPT_DUMP_SEED=1.
Use that flag in place of JKOPT_DUMP_GRID above and retain the 16 models
with status ok and face_divisor distinct from both dx and grid. The archive
slab-seeds.txt freezes the inputs. All methods share exact seed validation,
face construction and objective gcd reduction outside the timed region.

Run from the jkopt root. The independent checks need Python 3.10+ and the
pinned MPS cache. Only generation requires highspy.

```sh
python3 -B scripts/compare_slabs.py
python3 -B scripts/slab_certificate.py
python3 -B scripts/test_slabs.py
out=$(mktemp -d)
seeds=benchmarks/results/slab-seeds.txt
for order in forward reverse; do
  flag=
  if [ "$order" = reverse ]; then flag=--reverse; fi
  uv run --no-project --with highspy==1.16.1 python -B scripts/run_slabs.py "$out/$order.jsonl" $flag < "$seeds" > "$out/$order.tsv"
  uv run --no-project --with highspy==1.16.1 python -B scripts/slab_direct.py $flag < "$seeds" > "$out/direct-$order.tsv" 2> "$out/direct-$order.jsonl"
done
uv run --no-project --with highspy==1.16.1 python -B scripts/slab_block.py > "$out/block.jsonl"
```

The block generator uses archived minima. The direct script exports exact
hits at the objective divisor on stderr. The archive slab-proofs.jsonl
contains the six distinct paired hits plus bppc8-02 from direct recovery.
Its projection entry gives a zero-based column and two lists of triples
(row index, numerator, denominator). Append nonsingleton forced equations
and nonintegral singleton equations to the original rows in checker order.
Integral singleton equations tighten boxes. Signed multipliers select
endpoints, and exact residual costs use the variable bounds. An unsupported
residual rejects that direction. There is no trust in numerical LP status.

The objective equation after clearing fractions is a*x=b. Use
g=gcd(a)/gcd(gcd(a),b), or 1 for the zero objective. Base tries the grid g.
Project ranks coordinates by distance of the seed times the previous face
divisor to the nearest integer. This previously computed divisor guides
ranking only. For example, nu120-pr9 ranks with 48 but both arms start at
g=2. Up to 32 warm-started pairs of objectives give coordinate intervals.
Use at most one second for projections. Choose the largest individual lower
bound, then search that grid. Direct minimizes k with integer z,k, 1 ≤ k ≤
seed scale/g, and scaled constraints for z/(gk). It can return upper bounds
without a checkable proof of minimality. HiGHS uses one thread, default seed
and a cap of 128 MIP nodes. The two-second deadline per arm is cooperative.
Late results count as misses, and totals include overruns. Candidate replay
is timed, separate offline certificate checking and file I/O are excluded.
Reverse swaps paired method order and reverses the model sequence. The
direct controls ran separately. These are exploratory order checks, with
no independent sampling or statistical speed claim.

Across 16 models, base returned 2 certified minima in 11.00–11.28 seconds,
project 6 in 15.99–16.08 seconds. Direct returned 10 checked feasible scales
in 19.60–19.84 seconds, including all six projection-arm scales and one
additional objective-divisor hit. Its numerical solver reported optimality
on seven. A numerical lower bound alone is insufficient. The archive proves
seven minima across methods. Both orders matched on all returned scales.

| Model | Seed | Minimum | Evidence beyond checked attainment |
| --- | ---: | ---: | --- |
| air03 | 8 | 8 | Objective gcd |
| bppc8-02 | 42644304 | 2 | Objective gcd, direct control |
| nursesched-sprint-late03 | 209736 | 11652 | Objective gcd |
| neos-820879 | 4200 | 4200 | g=56 and x[21]=286/525 |
| nu120-pr9 | 480 | 96 | g=2 and x[7320]=41/96 |
| supportcase14 | 6 | 3 | 1/6 ≤ x[299] ≤ 1/3 |
| supportcase16 | 16 | 3 | 1/6 ≤ x[314] ≤ 1/3 |

On the last two models, slab-block.jsonl adds checked scales 4 and 5,
obtained in separate searches outside the timing comparison. The selected
numerator is one at all three scales. Closure under addition proves all
scales ≥3 feasible. In particular these projections vary across optima.
The direct control found thirds in 14–19 ms compared with 63–87 ms for
projection. The contribution here is independently checkable exclusion.
No end-to-end speed improvement is established.

## Local arithmetic and recovery from floating-point solutions

This exploratory CPU example uses working tree 0bf1c7f plus the example
changes. It leaves the production solver unchanged. The archive freezes the
65 inputs used by the earlier denominator experiment after an automatic
floating-point solve. Each record contains model name, proposed dual scale
(zero for no proposal), primal floats, proposed row numerators and row
floats. No saved primal certificate enters recovery.

### Reproduce

Run from the jkopt root with the pinned MPS cache and Python 3.10+.
The example uses a one-second cooperative solve budget. To regenerate
floating inputs, set JKOPT_DUMP_FLOAT=1 on the three forward commands
from the denominator study and collect stderr lines containing a space
followed by an opening square bracket. The following uses archived inputs.

```sh
mise exec -- cargo build --locked --release --example cert_repair
mise exec -- cargo test --locked --example cert_repair
out=$(mktemp -d)
gzip -dc benchmarks/results/bits-input.txt.gz > "$out/raw"
python3 -B scripts/bit_recovery.py "$out/pairs" < "$out/raw" > "$out/recovery.tsv"
python3 -B scripts/run_bit_cost.py "$out/selected" < "$out/pairs" > "$out/cost.tsv"
python3 -B scripts/bit_value.py < "$out/pairs" > "$out/value.tsv"
python3 -B scripts/run_local.py < "$out/selected" > "$out/forward.tsv"
python3 -B scripts/run_local.py --reverse < "$out/selected" > "$out/reverse.tsv"
python3 -B scripts/bit_cascade.py "$out/cascade" < "$out/raw" > "$out/cascade.tsv"
python3 -B scripts/test_bits.py
python3 -B scripts/compare_bits.py
python3 -B scripts/check_cascade.py > "$out/narrow"
python3 -B scripts/run_local.py < "$out/narrow" > "$out/cascade-local.tsv"
```

The last three commands audit archived results and retest the representable
subset. The cache reader follows jkopt's first N row convention, accepts
explicit MIN and PL, and checks manifest hashes. Its scope is this pinned
linear MPS cohort. All times exclude loading the MPS and floating-point
discovery. Solver time, new proposal time and replay must be measured
together before claiming overall acceleration.

### Discovery and verification are separate measurements

The initial experiment runs three one-second postprocessing arms, taking
the first success in the specified order. Per-coordinate rational
approximation succeeded on 35 models, guessed active equations with sparse
elimination on 29, and the variant allowing fitted prices on 30. The
overlap left 40 distinct accepted pairs. Errors or budget exhaustion
produce no proof. Every accepted pair is checked for feasibility and exact
support on the original rows and boxes. The combined three-arm Python
search spent 13.54 seconds across 65 inputs.

The subsequent cascade tries independent coordinate reconstruction first.
It then removes singleton equations in bulk, propagates substitutions,
eliminates remaining active rows, and uses the dual-supported face alone
if necessary. It also tries fitted prices from the non-bound columns.
All stages share one second per input after parsing. There were 44 exact
pairs in 7.57 seconds across all 65 inputs, including all 34 models from
the prior denominator study. Those earlier results used a different time
boundary. All 44 passed arbitrary-precision Python replay. Of these, 42 fit
the local Rust input types and all 42 passed. The primal of
neos-5182409-nasivi and the dual of neos-1445743 exceeded signed 64-bit
input range. The remaining 21 recovery misses are unresolved.

### Cost study on the initial 40

For each checked pair, try uniform powers of two, a simultaneous slack
budget, adaptive correlated moves on odd factors 1,3,5,7 times powers of
two, a size-reduced basis and a four-iteration spectral ordering. Directions
come from up to 48 fractional free columns. Fill and width guards can stop
elimination. Every accepted move preserves the forced equations, and
the checker repeats feasibility on the changed point. The cumulative
two-second generation limit includes prior candidate scoring. These
heuristics share work and are not independent equal-time solvers.

For every emitted point compare common and local primal denominators.
Choose the lexicographically least vector of encoded bytes, maximum
conservative signed row width, number of nonzero products, number of rows
above 64 bits and primal nonzeros. The archive records all undominated ties.
This is Pareto optimal only among generated options for these five metrics.
Measured preparation and replay times are reported separately. The binary
codec chooses dense or delta-indexed sparse varints and uses zigzag signed
values. Local denominators use a dictionary. Dual prices use a common scale.
The paired payload excludes external model order, dimensions and MPS files.
The audit encodes and decodes each selected pair and checks exact equality.

| Choice | Payload bytes | Primal rows and boxes with conservative width above 64 |
| --- | ---: | ---: |
| Original point, global scales | 121052 | 23992 |
| Original point, better encoding per model | 99206 | 0 |
| Full candidate pool | 99057 | 0 |

The selected points came from 26 original, eight adaptive, four reduced and
two spectral candidates. The uniform and simultaneous arms won no selection.
The width estimate bounds absolute term sums and scaled endpoints on the
tightened primal system, excluding dual arithmetic and preparation. The
Rust checker validates actual checked arithmetic independently.

The Rust example compares the original checked i128 replay with checked
i64 row-local replay on the same 40 selected points. Each kernel runs once
to warm up and 11 times for its median. Reversing both model and kernel
order gives a second measurement. Input conversion, I/O, LP parsing and
discovery are excluded. Both runs accepted 40 local pairs. The global
format could represent 39. In rococoC12-010001 the common primal scale has
120 bits and a numerator needs 135 bits. A global time of zero means the
input could not be represented. Across the 39 matched cases the sums of
medians were 10.64 vs 8.50 ms and 10.65 vs 8.37 ms, local faster on 31
in each run. These figures compare two whole replay kernels, including
the switch to complementarity, and do not isolate the effect of integer
width. They give no estimate of speedup for complete LP solves.

### Additional controls

The widest raw dot on each of the 40 points was reconstructed by modular
arithmetic and checked against direct evaluation. The CRT controller and
bounds use arbitrary precision. The dyadic residual enclosure uses signed
integer endpoints and abstains if a needed bound is infinite. At 8 through
256 fractional bits, 34 models gave a finite bound and 24 gave equality.
The isolate_k column is a retrospective diagnostic using the known optimal
primal denominator as a cap. Its 33 hits cannot be used for independent
discovery. The matrix-only Hadamard cap in bits-value.tsv certified 24,
all by equality. Neither diagnostic guarantees a 64-bit accumulator.
