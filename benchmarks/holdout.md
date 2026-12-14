# Held-out MIPLIB evaluation

The MIPLIB benchmark set has guided development since milestone 9, so
it now measures regressions, not generalization. This set does.

## Selection

[`select_holdout.py`](../scripts/select_holdout.py) starts from the
756 models of the pinned MIPLIB 2017 [easy list](https://miplib.zib.de/downloads/easy-v20.test).
"Easy" means a solver in MIPLIB's study proved optimality within an hour.
It drops every model named in any tracked file of this repository,
which covers the benchmark manifest, the stress manifest and every
report. 489 models remain with a reference in the
[version 38 solu file](https://miplib.zib.de/downloads/miplib2017-v38.solu).
They are ordered by a salted SHA-256 of their names and taken in that
order while the compressed file is at most 1 MiB. The first 60 form
[`holdout.tsv`](holdout.tsv): 56 with known optima and 4 infeasible.
No solver result influenced the choice.

## Rules

- Do not tune on these models. Report sweeps, never per-model fixes.
  Diagnosing a crash or a wrong answer is fine. The fix must be general
  and its evidence must come from other models.
- Every sweep runs jkopt, HiGHS and SCIP in rotating order, one thread
  each, with the same tolerance of 1e-8.
- Report all solvers, all models and both 10 s and 60 s budgets.

## Reproduction

```sh
SSL_CERT_FILE=/opt/homebrew/etc/openssl@3/cert.pem uv run scripts/select_holdout.py
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/compare_miplib.py target/release/jkopt --manifest benchmarks/holdout.tsv \
  --solvers highs scip --seconds 10 --wall 40 > .cache/runs/holdout-10s.tsv
python3 scripts/report_miplib.py .cache/runs/holdout-10s.tsv --manifest benchmarks/holdout.tsv
```

## Results at 10 seconds

The [baseline sweep](results/holdout-10s-m1-pro.tsv) ran jkopt at
`d5e849b` (`threads,direct,wgpu`), HiGHS 1.16.1 and SCIP 10.0
(PySCIPOpt 6.3.0) once per model on an M1 Pro. Background builds
limited to two jobs ran during part of the sweep.

| Metric | jkopt | HiGHS | SCIP |
| --- | ---: | ---: | ---: |
| Accepted proofs | 7 | 10 | 11 |
| Checked feasible points | 28 | 36 | 33 |
| Shifted time (1 s shift) | 7.73 s | 6.89 s | 6.86 s |
| Median peak RSS | 22.5 MiB | 153.3 MiB | 179.7 MiB |
| Numerical stops | 7 | 0 | 0 |
| Inputs it could not run | 7 | 7 | 0 |

Where both returned a checked point, HiGHS had the better objective
on 17 models and tied on 8. jkopt won none. Against SCIP, jkopt won
7, SCIP won 11 and 7 tied. Six of jkopt's unrunnable inputs use MPS
`INDICATORS` sections, which HiGHS cannot read either. The seventh,
`ta1-UUM`, has a free integer column.

## Results at 60 seconds

The [baseline sweep](results/holdout-60s-m1-pro.tsv) used the same
builds once per model. Agent builds and tests shared the machine for the
whole run, so the times carry that load.

| Metric | jkopt | HiGHS | SCIP |
| --- | ---: | ---: | ---: |
| Accepted proofs | 10 | 23 | 16 |
| Checked feasible points | 29 | 41 | 41 |
| Shifted time (1 s shift) | 37.0 s | 25.2 s | 28.2 s |
| Median peak RSS | 22.2 MiB | 200.2 MiB | 233.6 MiB |

From 10 to 60 seconds HiGHS gained 13 proofs, SCIP 5 and jkopt 3.
Where both returned a point, HiGHS had the better objective 19 times
and jkopt never. SCIP won 17 and jkopt 2. At 60 s SCIP's bound on
`neos-3083784-nive` also excluded the reference, and HiGHS's proof on
`noswot` hit the same reference rounding as SCIP's.

## Audit flags

Three audit flags at 10 s concern the references or the checker:

- SCIP proved −41 on `noswot`. The published optimum is −41.00000885,
  which comes from a point with a small violation. The strict audit
  rejects the proof.
- On `australia-abs-cta`, HiGHS and SCIP independently report a
  bound of 106.9047, above the published 106.0589. The reference is
  probably wrong for this file.
- The point checker reads models through HiGHS. It cannot read
  `neos-3734794-moppy`, so the jkopt point there is unchecked. That
  run ended in a numerical stop and was not accepted anyway.
