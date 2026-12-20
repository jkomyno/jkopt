# MIPLIB 2017 Infeas: certificates from PDHG and the self-dual embedding

This benchmark asks whether jkopt proves that an LP has no optimum, and how
fast. It compares the PDHG engine, automatic method selection and
`Solver::new_hsd`, a CPU `f64` version of the homogeneous self-dual
embedding of H-PDLP (Lu and Tang, arXiv 2610.17695). A result counts only
when `Certificate::verify` accepts the returned Farkas ray or unbounded
certificate in exact `f64` arithmetic, or, for feasible LPs, when the worst
relative KKT residual is at most the tolerance.

## Run on this machine

`mise run bench -- --profile hsd` fetches the 60 pinned relaxations and runs
the current CPU auto, HSD and PDHG methods twice each. It records checked
statuses and timings in `benchmarks/runs/<run>/report/`. The runner measures
construction and solve together, excluding parsing and proof verification.
The historical comparisons below use the standalone harness and its solve timer.

## Inputs

[`miplib-infeas.tsv`](miplib-infeas.tsv) lists a seeded sample of the LP
relaxations in the MIPLIB 2017 Infeas collection: 40 of the 93 primal
infeasible (`_if`) and 20 of the 54 dual infeasible (`_ub`) instances with at
most 300,000 nonzeros. Seed 2610 and the nonzero cap keep a 30 second limit
meaningful on one thread and the download near 128 MB. The manifest pins each
file by SHA-256.

```sh
python3 scripts/fetch_infeas.py --cache .cache/benchmarks/miplib2017-infeas
python3 scripts/fetch_benchmarks.py --suite infeasible   # 29 Netlib infeasible LPs
```

`python3 scripts/fetch_infeas.py --select` rebuilds the manifest from the live
catalogue with the same seed. Two Netlib suites check the other side: the 29
infeasible Netlib LPs in [`infeasible.tsv`](infeasible.tsv), and 20 feasible
Netlib LPs (the 10 tier 0 instances and a seeded sample of 10 from tier 1).

## Protocol

- Release build of the `infeas` bench harness with features `direct`, one
  thread, `f64`, a 30 second limit, tolerance 1e-4.
- `base` is the harness at commit 6b55039 (main plus the harness). `hsd` is
  the branch build named in each table.
- Two repeats. Jobs interleave builds, methods and repeats, and later repeats
  reverse the order, so machine load (8 to 12 on 10 cores) hits both builds
  alike. At most 4 solver processes run at once.
- An instance is solved when every repeat returns the expected status with a
  verified result: `Infeasible` for `_if` and Netlib infeasible, `Unbounded`
  for `_ub`, `Optimal` for feasible Netlib. "False Optimal" counts
  `Optimal` reports on an LP with no optimum, which the tolerance allows.
- SGM10 is the shifted geometric mean (shift 10 s) of the median time per
  instance, charging the time limit to unsolved instances.

```sh
mise exec -- cargo bench --locked --features direct --bench infeas --no-run
python3 scripts/run_infeas.py --suite infeas \
    --build base=BASE_HARNESS --build hsd=HSD_HARNESS \
    --method base:pdhg --method base:auto --method hsd:hsd \
    --time-limit 30 --repeats 2 --jobs 4 \
    --cache .cache/benchmarks --work WORKDIR --out infeas.tsv
python3 scripts/summarize_infeas.py infeas.tsv netinf.tsv netfeas.tsv
```

The same command with `--suite netlib-infeasible` and `--suite
netlib-feasible` gives the Netlib rows.

## Results

Measured. A one-repeat baseline of main alone is in
[`results/miplib-infeas-baseline.tsv`](results/miplib-infeas-baseline.tsv)
and agrees with the tables below. Run 1 compares main with the first self-dual build (commit d1c36d8).
Raw rows: [`results/miplib-infeas-run1.tsv`](results/miplib-infeas-run1.tsv).

| suite | class | build | method | instances | solved | false Optimal | TimeLimit | NumericalError | SGM10 s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Infeas | dual (`_ub`) | base | pdhg | 20 | 0 | 0 | 20 | 0 | 30.00 |
| Infeas | dual (`_ub`) | base | auto | 20 | 0 | 0 | 4 | 16 | 30.00 |
| Infeas | dual (`_ub`) | hsd | hsd | 20 | 2 | 0 | 18 | 0 | 25.21 |
| Infeas | primal (`_if`) | base | pdhg | 40 | 27 | 2 | 11 | 0 | 9.15 |
| Infeas | primal (`_if`) | base | auto | 40 | 37 | 0 | 3 | 0 | 4.76 |
| Infeas | primal (`_if`) | hsd | hsd | 40 | 29 | 2 | 9 | 0 | 10.77 |
| Netlib infeasible | | base | pdhg | 29 | 29 | 0 | 0 | 0 | 0.12 |
| Netlib infeasible | | base | auto | 29 | 29 | 0 | 0 | 0 | 0.08 |
| Netlib infeasible | | hsd | hsd | 29 | 21 | 1 | 7 | 0 | 5.29 |
| Netlib feasible | | base | pdhg | 20 | 20 | 0 | 0 | 0 | 0.01 |
| Netlib feasible | | base | auto | 20 | 20 | 0 | 0 | 0 | 0.00 |
| Netlib feasible | | hsd | hsd | 20 | 20 | 0 | 0 | 0 | 0.29 |

The self-dual build missed 7 Netlib infeasible LPs that PDHG proves at
iteration 0. PDHG runs bound propagation before its first step; the paper runs
the PSLP presolve. Commit 3491721 adds the same propagation check to the
self-dual path. Run 2 measures that build. Raw rows:
[`results/miplib-infeas-run2.tsv`](results/miplib-infeas-run2.tsv).

| suite | class | build | method | instances | solved | false Optimal | TimeLimit | NumericalError | SGM10 s |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Infeas | dual (`_ub`) | base | auto | 20 | 0 | 0 | 4 | 16 | 30.00 |
| Infeas | dual (`_ub`) | hsd | hsd | 20 | 2 | 0 | 18 | 0 | 25.28 |
| Infeas | primal (`_if`) | base | auto | 40 | 37 | 0 | 3 | 0 | 4.45 |
| Infeas | primal (`_if`) | hsd | hsd | 40 | 30 | 2 | 8 | 0 | 9.80 |
| Netlib infeasible | | base | auto | 29 | 29 | 0 | 0 | 0 | 0.08 |
| Netlib infeasible | | hsd | hsd | 29 | 26 | 1 | 2 | 0 | 2.02 |
| Netlib feasible | | base | auto | 20 | 20 | 0 | 0 | 0 | 0.00 |
| Netlib feasible | | hsd | hsd | 20 | 20 | 0 | 0 | 0 | 0.29 |

Per instance (measured, both runs):

- The self-dual method is the only one to prove the two `_ub` instances it
  solves: neos-1171448_ub in 0.4 to 0.5 s (1,200 iterations) and
  neos-885086_ub in 1.8 to 2.1 s (3,400 iterations). On both, automatic
  selection returns `NumericalError` from simplex after 8.5 s and 28 s.
- On `_if`, it proves ns1631475_if, which no other method proves, and
  cmflsp40-24-10-7_if, gmut-76-40_if and supportcase23_if, which PDHG misses.
  PDHG proves ns1456591_if, which it misses. blp-ar98_if solves in 27 to 29 s
  and times out in other runs.
- Both PDHG and the self-dual method report false `Optimal` on
  neos-1354092_if and satellites2-25_if, and the self-dual method on
  cplex2 (Netlib). These pass the 1e-4 KKT test without an optimum.
- Self-dual Netlib infeasible misses after the propagation check: gosh and
  pang time out (150,000 and 4.3 million iterations), cplex2 is the false
  `Optimal` above.
- Feasible Netlib: no status regression; the method is slower than the
  existing paths on these small LPs (SGM10 0.29 s against 0.01 s for PDHG).
- Throughput: on the 25 instances where PDHG and the self-dual method both
  time out, PDHG runs 1.14 times as many iterations per second (geometric
  mean, range 0.86 to 1.41). The paper reports 1.3 to 1.45 times the cost per
  iteration.

## Tolerance test of the paper compared with exact verification

Measured. To count how often the paper's termination test fires, a
diagnostic build printed the first time a direct ray met `eps = 1e-9` or a
displacement ray met `eps = 1e-10` in the relative residuals of the paper's
eq. 67 (patch:
[`results/miplib-infeas-paper-tolerance.patch`](results/miplib-infeas-paper-tolerance.patch),
one run, rows in
[`results/miplib-infeas-paper.tsv`](results/miplib-infeas-paper.tsv)).

| class | paper test fires | verified by `Certificate::verify` |
| --- | --- | --- |
| primal (`_if`), 40 | 26 (all of them later verify) | 30 |
| dual (`_ub`), 20 | 17 | 2 |

The primal side agrees: every instance that met the paper test was also
proved exactly, and 4 more were proved by the looser screen (1e-6) or by
bound propagation. The dual side does not: 17 of 20 recession directions meet
the paper test, but `Certificate::verify` needs a recession direction whose
row and bound products are exact and an exactly feasible point, and the
first-order points do not supply one. The paper reports dual infeasibility at
its tolerance; jkopt reports it only with an exact certificate.
The same holds for PDHG and simplex on this sample (0 of 20).

## Implementation and deviations

`src/pdlp/hsd.rs` follows section 4 of the paper and the reference code in
`references/H-PDLP`:

- Box-cone embedding `z = (tau, x, alpha, y)`, the dual Moreau step, the
  primal implicit step with a safeguarded Newton root (tolerance 1e-6, at most
  100 iterations, warm started), restarted reflected Halpern iterations with
  homogeneous rescaling of the anchor `(1, 0, 1, 0)`, steps with
  `nu = 0.998`, the PID primal weight gated at `rho > 0.9`, and restart
  constants 0.2, 0.5 and 0.36 checked every 200 iterations.
- Certificates from the direct ray and the displacement ray, each passed to
  the existing `certificate::farkas` or `certificate::unbounded` builders and
  returned only when `Certificate::verify` accepts it.

Deviations, each a choice made for this code base:

- Rays are screened at relative residual 1e-6 and then verified exactly,
  instead of stopping at the paper's 1e-9 and 1e-10. The section above shows
  the effect.
- Optimality is judged by jkopt's KKT check at the settings tolerance, as on
  the other paths.
- The homogeneous step uses `mu = 0.99 nu / sigma` and the anchor gauge in the
  form of the reference code, not the text of the paper.
- No active-set step boost (on by default in the reference code), no PSLP
  presolve; bound propagation stands in for the presolve.
- CPU, one thread, `f64` only. Other settings are rejected with typed errors.

## Integration decision

`Solver::new_hsd` and `jkopt solve --method hsd` are opt-in. Automatic
selection is unchanged.

Measured: a fallback from automatic selection to the self-dual method when
simplex returns `NumericalError` was tried and reverted: it recovered
nothing (0 of 20, identical status counts to main on every suite). It hooked
only the `solve_auto` path; the unchanged times on neos-1171448_ub (8.6 s)
show that the sample's `_ub` instances reach simplex through the backend
chosen at construction instead (inferred). Inferred from the run tables: a fallback on that path would
recover neos-1171448_ub (8.5 s of simplex plus 0.5 s) and perhaps
neos-885086_ub (28 s plus 1.8 s), while 14 `_ub` instances that now fail in
0.1 to 5 s would run to the time limit, and runs without a time limit would
need an iteration cap. Whether that trade is worth a new switch in automatic
selection is left open.

## Local HSD follow-up on Apple M1 Pro

The revised HSD solver verified 36 of 60 MIPLIB instances. The baseline at
`2b8ccb9` verified 32. Across all 60, SGM10 fell from 14.13 s to 12.13 s
(1.17×). The 100× target remains unmet. The 24 timeouts alone contribute
a floor of 7.41 s even if every successful solve takes zero time.

[Full sweep](results/miplib-infeas-m1-sweep.tsv), one run per build, used
the release harness with `direct`, one thread per solve, four workers,
a 30 s limit and tolerance 1e-4. Builds ran separately under varying load,
including concurrent compilation. These times include setup inside
`solve()` and exclude MPS parsing, solver construction and the harness's
independent verification.

| Suite | Verified before | Verified after | False Optimal before / after | SGM10 before / after (s) |
| --- | ---: | ---: | ---: | ---: |
| MIPLIB primal | 30/40 | 32/40 | 2 / 0 | 9.99 / 8.88 |
| MIPLIB dual | 2/20 | 4/20 | 0 / 0 | 25.16 / 20.40 |
| Netlib infeasible | 26/29 | 27/29 | 1 / 0 | 2.03 / 1.50 |
| Netlib feasible | 20/20 | 20/20 | n/a | 0.28 / 0.32 |

HSD skips embedding setup after a presolve proof and tries rounded Farkas
multipliers earlier. When the clamped origin is feasible, HSD can search
a smaller recession cone. It lifts the direction and verifies the entire
half-line on the original LP. This proved `pb-grow22_ub` and
`ns1690781_ub`, both previously unresolved.

A bounded simplex check caught inconsistent rows on `neos-1354092_if`,
`satellites2-25_if` and Netlib `cplex2`. All three now return verified
Farkas certificates. The check runs when a candidate passes KKT with a
primal residual above 1% of tolerance and a dual residual below tolerance
squared. This heuristic can still miss infeasibility. Automatic method
selection and certificate verification are unchanged.

[Five interleaved repeats per build](results/miplib-infeas-m1-repeats.tsv)
covered six selected MIPLIB cases, four infeasible Netlib cases and the
20 feasible controls. The selection tests the changed paths. It does not
estimate the full-suite speedup. Median times include a 30 s charge for
one baseline timeout on `blp-ar98_if`. All other MIPLIB repeats verified.

| MIPLIB | Baseline median (range), s | Revised median (range), s | Ratio |
| --- | ---: | ---: | ---: |
| neos-1122047_if | 0.0511 (0.0498 to 0.0522) | 0.0031 (0.0030 to 0.0034) | 16.5× |
| blp-ar98_if | 27.923 (27.728 to 30) | 2.920 (2.798 to 6.139) | 9.6× |
| neos-1171448_ub | 0.449 (0.439 to 0.884) | 0.073 (0.069 to 0.095) | 6.2× |
| neos-885086_ub | 1.668 (1.635 to 2.915) | 0.402 (0.353 to 0.575) | 4.2× |
| neos-578379_if | 1.605 (1.557 to 1.911) | 0.550 (0.529 to 0.607) | 2.9× |
| shipsched_if | 5.984 (5.881 to 6.985) | 2.756 (2.698 to 3.084) | 2.2× |

The feasible Netlib repeats cost more. SGM10 rose from 0.291 to 0.305 s.
The worst KKT residual fell on `fit1d`, `grow7`, `grow22` and `recipe`.
The other 16 were unchanged at harness precision. The median across
instances stayed at 5.73e-5. On Netlib `pilot4i`, presolve already proved
infeasibility at iteration zero. Skipping setup reduced its median from
10.9 ms to 0.1 ms, at the harness's 0.1 ms reporting resolution.

To compare saved rows or repeat the MIPLIB subset with the two release
harnesses from the protocol above, run

```sh
python3 scripts/summarize_infeas.py benchmarks/results/miplib-infeas-m1-sweep.tsv
python3 scripts/run_infeas.py --suite infeas --method hsd \
    --build 2b8ccb9=BASE_HARNESS --build revised=REVISED_HARNESS \
    --time-limit 30 --repeats 5 --jobs 2 --work WORKDIR --out repeats.tsv \
    --only neos-1122047_if --only blp-ar98_if --only neos-1171448_ub \
    --only neos-885086_ub --only neos-578379_if --only shipsched_if
```
