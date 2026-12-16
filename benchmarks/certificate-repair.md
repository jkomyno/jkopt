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
