# Scaled LP accuracy and Lean replay

On December 15, 2026, the release CPU simplex solver at `bfdc04e` returned
`Optimal` within the objective tolerance on all 1,000,000 seeded polygons.
The [oracle](../scripts/check_small_lp.py) enumerates pairs of edges, tests
feasibility by integer cross multiplication and minimizes the objective
over those intersections using exact fractions. It compares the actual
binary64 objective to that rational minimum.

| Seeds 0–999,999 | Before (`98644c4`) | After (`bfdc04e`) |
| --- | ---: | ---: |
| Optimal within tolerance | 999,963 | 1,000,000 |
| Optimal outside tolerance | 18 | 0 |
| Numerical stops | 19 | 0 |
| Worst normalized error among optimal claims | 9.027e-8 | 5.545e-9 |

Both builds used 4,096 iterations and tolerance 1e-8. Normalization divides
absolute objective error by max(1, |exact optimum|). The largest remaining
error was on seed 777889 with exact cost 86/3. Ten errors exceeded 1e-9.
This is one family of bounded two-variable LPs. The generator plants a
feasible integer point, draws signed power-of-two multiples for the five
rows and bounds both columns between 0 and 10. The audit checks status
and objective.

## Checking the exported point

At `fb00dd3` the same one million simplex runs also passed the
`--point` check. It converts both binary64 coordinates to integers on a
common dyadic grid. It then checks the objective of the point against the
rational optimum and each of the five inequalities and four variable
bounds against the original coefficients. The scaled row error is the
positive part of (a·x − b) / (1 + |b| + Σ |aᵢ xᵢ|).

| Measure | Worst value | Seed |
| --- | ---: | ---: |
| Scaled cost error of the point | 5.545e-9 | 777889 |
| Scaled row error | 7.408e-10 | 801767 |
| Absolute row error | 0.362255 | 329673 |

Of these points, 684,228 were exactly feasible. The other 315,772 had at
least one positive violation. On 96,226 the largest absolute violation
exceeded 1e-8. The scaled error exceeded 2⁻⁵³ on 541. Only the scaled
errors and costs determine the 1e-8 pass criterion.

## Development samples

The first 500,000 seeds exposed seven wrong objectives and five numerical
stops. A further 500,000 exposed four wrong objectives and three stops at
`7961a41`. We used both halves to develop the final changes, so neither
half remains an independent test set. The table compares the same two
builds across all seeds. The earlier build already contains the repairs
for the [original four cases](conflict-cuts.md#open-lp-accuracy-failures).

## Why the answers changed

A basis can round a basic value to an endpoint even when the residual
implies a material violation. Simplex now solves for a correction using
compensated dot products, compares it to the remaining distance to the
bound and rechecks suspect bases after refactoring. On large rows it
tightens the internal pricing test by a factor of 32. Tiny pivots get a
fresh solve before the next ratio test. The original acceptance tolerance
stays unchanged.

On the dual side, a price correction may be smaller than the last bit
of the stored multiplier. Multiplication by a large bound can make it
significant again. Simplex keeps the remainder through the box minimum
and compares both candidate gaps before discarding a correction. Reported
dual objectives remain numerical estimates.

For non-simplex LP answers on models with at most 256 variables and 256
rows, any finite matrix coefficient or row endpoint larger in magnitude
than tolerance / (8 × binary64 epsilon) triggers a scan. A compensated
violation above tolerance / 32 in **any** row then requires a CPU
simplex check within the remaining solve budget.

## First-order LP answers

On the [37 exceptions](results/lean-lp-exceptions.tsv), checking coupled
rows removed two PDHG objective misses per precision (103985 and 795810).
Of 37 LPs, f64 solved 26 and f32 solved 23. The rest hit the 100,000
iteration cap. Automatic selection solved all 37 in both builds.

PDHG can satisfy the symmetric gap test and still miss the tolerance
relative to the true optimum alone. On small LPs with finite box bounds,
after a nonzero number of iterations, jkopt may also try simplex when
the absolute gap plus the sum of price magnitudes times compensated row
violations exceeds tolerance × max(1, min(|primal|, |dual|)). It skips
the sum if the measured primal residual is zero or the gap alone exceeds
the threshold. This estimate guides refinement and provides no rigorous
error bound. If optional refinement runs out of time or pivots or stops
on a numerical error, the solver keeps the previous KKT point and charges
the work. A mandatory check on a suspect row still requires success.

The [paired CPU runs](results/lean-lp-first-order.tsv) compare this optional
check at `fb00dd3` with `33f7dde`, which already checks coupled rows.
Each seed runs once in each iteration precision. A pivot and a PDHG step
both increment the public iteration count and can have different costs.

| Seeds | Optimal in both | Objective misses before → after | Iteration limits in both | Extra pivots on optimal runs |
| --- | ---: | ---: | ---: | ---: |
| 0–999, development | 1,867 | 46 → 0 | 133 | 755 |
| 1000–1999, confirmation | 1,867 | 38 → 0 | 133 | 799 |

The runs used default release features and tolerance 1e-8. No status
changed. With the new point check, the largest scaled violation among
the 3,734 optimal answers was 8.846e-10. The largest absolute violation
was 0.001626 on seed 186. These measurements say nothing about GPU
time or performance on large instances.

```sh
for precision in f64 f32; do
  python3 -B scripts/check_small_lp.py target/release/jkopt --method pdhg \
    --precision "$precision" --iteration-limit 100000 --iterations --point \
    --seeds 2000 > "/tmp/jkopt-pdhg-$precision.tsv"
done
```

## What Lean checks

The [37 exceptions](results/lean-lp-exceptions.tsv) all reproduced through
the standalone CLI in both builds. The [replay](../verification/replay.py)
proves that all 18 archived optimal claims miss the objective tolerance.
It also checks the new answers. In 28 cases Lean proves exact feasibility
and zero objective gap on the returned words. For the remaining nine it
proves a rational optimizer and bounds each coordinate error, the objective
error of the point and the reported objective error by 1e-12. That second
check includes an exact classification of the exported point. Eight
violate at least one row and one is feasible. Lean proves that the worst
scaled violation of each is at most 2⁻⁵³. The [guide](../verification/README.md)
explains the trust boundary and the additional LP, QP, cone and integer cases.

## Reproduce locally

```sh
mise exec -- cargo build --locked --release --bin jkopt --example audit_simplex
python3 -B scripts/check_small_lp.py target/release/examples/audit_simplex --batch --point --seeds 1000000 > /tmp/jkopt-audit.tsv
awk 'NR > 1 {n[$6]++} END {for (key in n) print key, n[key]}' /tmp/jkopt-audit.tsv
mise run check-lean
```

The script exits nonzero on a wrong claim. Count unresolved rows separately.
To check a range with a fresh CLI process per case, use
`python3 -B scripts/check_small_lp.py target/release/jkopt --start 96590 --seeds 1`.
The [batch example](../examples/audit_simplex.rs) parses the same text,
constructs a fresh simplex solver for every model and processes at most
512 models per invocation. Its TSV matched separate CLI runs byte for byte
over the first 90,000 seeds before the last two solver changes. One paired
1,000-case run took 4.799 s through the CLI and 0.115 s in batches. This
measures audit throughput including process startup. The original million
cases took 84 s on an M1 Pro while other local checks were running.
The later run including the point checks took 92.47 s.

## Netlib comparison

The [paired measurements](results/lean-lp-netlib.tsv) compare the build
before all these solver changes (`950ecb5`) to `bfdc04e`. For each of the
91 local Netlib MPS files in sorted order, alternate which binary runs
first. Use release builds with default features and
`solve FILE --method simplex --tolerance 1e-8 --iteration-limit 50000 --time-limit 1`.

Both solved 85 cases and timed out on d2q06c, dfl001, fit2p, maros-r7,
pilot and pilot87. All 85 reported objectives and pivot counts matched
exactly, with 109,638 pivots per build. Solver time summed to 3.028 s
before and 3.034 s after on the common solves. With a one-second shift,
geometric means were 32.16 and 32.19 ms. This single run provides no
evidence of a solver speedup.
