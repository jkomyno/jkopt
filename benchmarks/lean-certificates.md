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
and objective. It cannot establish feasibility of every returned point.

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
rows, a large row endpoint and an excessive compensated violation trigger
a CPU simplex check within the remaining solve budget. The million-case
audit measures simplex only.

## What Lean checks

The [37 exceptions](results/lean-lp-exceptions.tsv) all reproduced through
the standalone CLI in both builds. The [replay](../verification/replay.py)
proves that all 18 archived optimal claims miss the objective tolerance.
It also checks the new answers. In 28 cases Lean proves exact feasibility
and zero objective gap on the returned words. For the remaining nine it
proves a rational optimizer and bounds each coordinate error, the objective
error of the point and the reported objective error by 1e-12. That second
check allows an infeasible rounded vertex. The [guide](../verification/README.md)
explains the trust boundary and the additional LP, QP, cone and integer cases.

## Reproduce locally

```sh
mise exec -- cargo build --locked --release --bin jkopt --example audit_simplex
python3 -B scripts/check_small_lp.py target/release/examples/audit_simplex --batch --seeds 1000000 > /tmp/jkopt-audit.tsv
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
measures audit throughput including process startup. The final million
cases took 84 s on an M1 Pro while other local checks were running.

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
