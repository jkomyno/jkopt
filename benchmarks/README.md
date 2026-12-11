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
`e62db7f`. Solved counts and iteration counts are deterministic. Times were
taken on a machine with other load and are indicative only.

| Tolerance | Precision | Solved | SGM10 time | SGM10 iterations |
| --- | --- | --- | --- | --- |
| `1e-4` | `f64` | 85 / 91 | 0.95 s | 9579 |
| `1e-4` | `f32` | 85 / 91 | 0.94 s | 9601 |
| `1e-8` | `f64` | 79 / 91 | 1.64 s | 23665 |
| `1e-8` | `f32` | 80 / 91 | 1.60 s | 23526 |

Unsolved at `1e-4` in both precisions: `fit2d`, `perold`, `bnl1`, `pilot`,
`greenbea`, `greenbeb`.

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

Same machine, `f64`, tolerance `1e-4`, 40 steps, one run, commit `e62db7f`.

| Horizon | Variables | Mode | Iterations p50 | Solve p50 | Solve p95 |
| --- | --- | --- | --- | --- | --- |
| 10 | 186 | cold | 4606 | 8.2 ms | 17.4 ms |
| 10 | 186 | warm | 4798 | 8.5 ms | 22.4 ms |
| 10 | 186 | shifted | 3895 | 6.9 ms | 20.5 ms |
| 20 | 366 | cold | 6782 | 23.6 ms | 47.0 ms |
| 20 | 366 | warm | 6967 | 25.0 ms | 47.5 ms |
| 20 | 366 | shifted | 4094 | 14.4 ms | 47.6 ms |
| 50 | 906 | cold | 7682 | 67.4 ms | 113.4 ms |
| 50 | 906 | warm | 6953 | 60.9 ms | 124.9 ms |
| 50 | 906 | shifted | 4350 | 38.3 ms | 123.0 ms |

Two things to read from this table. A shifted warm start cuts the median
iteration count by 15 to 45 percent, and a plain warm start does not help. And
a first-order method needs thousands of iterations on problems this small, so
it does not meet a 10 ms control loop beyond the shortest horizon. A direct
method is the right engine for this tier.

## Conventions

- Compare solved counts and iteration counts before timing anything. They do
  not depend on machine load.
- Record the commit, the machine, the limit, and the number of runs next to
  every number.
- Keep raw outputs under `.cache/runs/`.
