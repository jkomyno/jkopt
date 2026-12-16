# Feasibility outside the MIPLIB easy list

We [froze 20 models](difficult.tsv) before running any of the three
solvers on them. At two seconds, the new search found **8 points**
and the previous build found **7**. The gain came on
`rococoC12-010001`, a relative of three development models. This
sample gives little evidence of a gain on unrelated families.

| Solver | Inputs read | Feasible points | Proofs | Median peak MiB |
| --- | ---: | ---: | ---: | ---: |
| jkopt `478f02d` | 20 | 7 | 0 | 27.9 |
| jkopt `71a1ac7` | 20 | 8 | 0 | 28.4 |
| HiGHS 1.16.1 | 18 | 8 | 0 | 112.6 |

In the [two-second run](results/difficult-2s.tsv) HiGHS rejected
`stoch-vrpvrp-s5v2c8vrp-v2c8i` because its reader could not parse
INDICATORS. It rejected 1,333 coefficients of magnitude 1e20 on
`bley_xs1noM` at its default matrix size threshold. Median memory
includes both failed processes. On the 18 inputs all solvers could
read, both jkopt builds found one fewer point overall than the table
shows. HiGHS alone found a point on `t1722`.

All seven shared jkopt costs tied. One bound weakened and 19 tied.
On the seven points shared by the new build and HiGHS, jkopt had
four better costs, two worse costs and one tie. No jkopt point
failed the independent checks. HiGHS feasibility comes from its
own status.

## Selection and limits

We took the optimal and best-known references in the pinned
[MIPLIB v38 list](https://miplib.zib.de/downloads/miplib2017-v38.solu)
outside the [v20 easy list](https://miplib.zib.de/downloads/easy-v20.test).
We excluded names in tracked files and local benchmark archives.
That left 287 names. We sorted by SHA-256 of
`jkopt-difficult-2026-12-16:<name>` and kept the first 20 archives
with compressed sizes at most 1 MiB. Seven have known optima.
Thirteen have only best-known costs. The selection favors compact
models and leaves out infeasible ones.

We used the [comparison harness](../scripts/compare_miplib.py) on
an M1 Pro, with one thread, tolerance 1e-8, direct release builds
and a 32-second process deadline. Each solve had two seconds after
parsing. We passed both the baseline and HiGHS as comparison solvers
to `compare`, rotating the three programs in manifest order. Other
benchmarks and verification tasks ran on the machine. The results
are a single sample at a short deadline.

## Five seconds with SCIP

We repeated all 20 models at five seconds per solver with the same
jkopt build (`71a1ac7`), HiGHS and SCIP. The process deadline was
35 seconds. [All 60 results](results/difficult-5s.tsv) include
timeouts and input failures. No solver proved a result.

| Solver | Feasible points on all 20 | On the 18 common inputs | Median peak MiB |
| --- | ---: | ---: | ---: |
| jkopt | 9 | 8 | 35.7 |
| HiGHS 1.16.1 | 10 | 10 | 134.4 |
| SCIP 10.0 | 11 | 10 | 213.2 |

HiGHS rejected the same two inputs. SCIP rejected `bley_xs1noM`
because it treated a coefficient as infinite. Among the 18 common
inputs, only jkopt found a point on `nag`. Both other solvers found
points on `t1722` and `neos-4358725-tagus` where jkopt timed out
without one. All exported jkopt points passed the independent audit.

```sh
uv run scripts/select_holdout.py --restore benchmarks/difficult.tsv
uv run scripts/compare_miplib.py ./jkopt --manifest benchmarks/difficult.tsv --solvers highs scip --seconds 5
```

## Replay after continuous endpoint repair

In the [two-second replay](results/repair-difficult-2s.tsv) against
`478f02d`, `2060611` raised coverage from seven to nine. The additional
models were `rococoC12-010001` and `stoch-vrpvrp-s5v2c8vrp-v2c8i`.
Seven shared costs tied. Two bounds improved and 18 tied.
In the [five-second jkopt replay](results/repair-difficult-5s.tsv)
coverage reached ten with no proofs. Eight of those ten were on the
18 common inputs. We did not rerun the other solvers in this replay.
