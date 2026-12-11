# Benchmarks

Programs here use only the public interface of the crate. Inputs are downloaded
into `.cache/`, which is not tracked.

## Netlib

[`netlib.tsv`](netlib.tsv) lists the 91 feasible Netlib linear programs with
their size, a tier, a reference objective from HiGHS, and the SHA-256 of the
compressed file. Tier 0 holds 10 tiny instances, tier 1 adds 32 small ones,
tier 2 adds the remaining 49.

```sh
python3 -I scripts/fetch_benchmarks.py --tier 2
mise exec -- cargo bench --bench netlib -- --tier 2 --precision f32 --tolerance 1e-8 --time-limit 10
```

The harness prints one TSV row per instance to standard output and a summary
to standard error. Options: `--tier`, `--precision`, `--tolerance`,
`--time-limit`, `--check-every`, `--only <name>`.

What the summary reports:

- **Solved.** The solver returned `Optimal`, which means the relative primal
  residual, dual residual and objective gap, measured in `f64` on the original
  problem, are all at or below the tolerance.
- **SGM10 time.** Shifted geometric mean of wall-clock seconds with a shift of
  10 s. An unsolved instance counts as the time limit.
- **SGM10 iterations.** The same mean over iteration counts.
- **Worst objective error.** The largest relative difference from the HiGHS
  objective among solved instances. It can exceed the tolerance, because the
  tolerance bounds residuals and not the distance to the optimum.

### Recorded results

Apple M1 Pro, one thread, 10 s limit per instance, one run each, commit
`353a1d7`. Solved counts and iteration counts are deterministic. Times were
taken on a machine with other load and are indicative only.

| Tolerance | Precision | Solved | SGM10 time | SGM10 iterations | Worst objective error |
| --- | --- | --- | --- | --- | --- |
| `1e-4` | `f64` | 87 / 91 | 0.86 s | 9467 | 2.0e-3 |
| `1e-4` | `f32` | 86 / 91 | 0.88 s | 9533 | 2.0e-3 |
| `1e-8` | `f64` | 82 / 91 | 1.50 s | 21030 | 1.1e-7 |
| `1e-8` | `f32` | 82 / 91 | 1.50 s | 20986 | 8.5e-8 |

Unsolved at `1e-4` in `f64`: `fit2d`, `pilot`, `greenbea`, `greenbeb`. The
`f32` run also misses `tuff`. With a 60 s limit `fit2d` and `pilot` solve, in
11 s and 28 s, and the two `greenbe` instances do not: 89 of 91.

Of the 86 instances that both precisions solve at `1e-4`, 83 take iteration
counts within 10 percent of each other.

Geometric-mean scaling, added in `353a1d7`, moved single instances a long way
in both directions. `perold` went from unsolved to 45 thousand iterations.
`ganges` went from 1.3 thousand to 63 thousand, and `tuff` from 130 thousand
to 1.03 million. Before it the counts were 85 and 85 at `1e-4` and 79 and 80
at `1e-8`.

For orientation, OR-Tools PDLP on the same files solved 87 at `1e-4` and 80 at
`1e-8`, with one thread and a 30 s limit. The limits differ, so the counts are
not a like-for-like comparison.

## Receding-horizon control

[`harnesses/mpc.rs`](harnesses/mpc.rs) controls a 3D double integrator with an
ℓ1 tracking objective. Each closed-loop step solves a linear program over a
horizon of `N` stages, applies the first input with a small seeded
disturbance, and moves on. Only the initial-state bounds change between steps.

```sh
mise exec -- cargo bench --bench mpc -- --horizons 10,20,50 --steps 40
```

Three modes are compared:

- `cold` builds a new solver at every step.
- `warm` keeps one session and continues from the previous solution.
- `shifted` also advances the previous solution by one stage first.

### Recorded results

Same machine, `f64`, tolerance `1e-4`, 40 steps, one run, commit `353a1d7`.

| Horizon | Variables | Mode | Iterations p50 | Solve p50 | Solve p95 |
| --- | --- | --- | --- | --- | --- |
| 10 | 186 | cold | 2334 | 4.2 ms | 7.7 ms |
| 10 | 186 | warm | 2060 | 3.7 ms | 7.8 ms |
| 10 | 186 | shifted | 1747 | 3.1 ms | 6.5 ms |
| 20 | 366 | cold | 1733 | 6.2 ms | 18.6 ms |
| 20 | 366 | warm | 1392 | 5.1 ms | 14.2 ms |
| 20 | 366 | shifted | 1043 | 3.8 ms | 10.0 ms |
| 50 | 906 | cold | 1694 | 15.3 ms | 40.4 ms |
| 50 | 906 | warm | 1363 | 12.4 ms | 32.4 ms |
| 50 | 906 | shifted | 1057 | 9.6 ms | 17.4 ms |

In `f32` the median iteration counts are within 15 percent of these.

Two things to read from this table. A shifted warm start cuts the median
iteration count by 25 to 40 percent, and a plain warm start by 12 to 20
percent. And each solve still takes one to two thousand iterations. On this
machine the median stays under 10 ms at all three horizons, but the 95th
percentile does not beyond the shortest one, and a small ARM core is several
times slower. A direct method remains the likely engine for this tier.

## Conventions

- Compare solved counts and iteration counts before timing anything. They do
  not depend on machine load.
- Record the commit, the machine, the limit, and the number of runs next to
  every number.
- Keep raw outputs under `.cache/runs/`.
