# Milestone 9 on Apple M1 Pro

The experiments use the CPU search at `a8ba1ea`, one f64 thread and a
tolerance of 1e-8. The machine has 32 GiB of RAM. The [search design](../docs/architecture.md#root-cuts-and-primal-heuristics)
describes the cuts, bounded auxiliary LPs and validity checks.

## MIPLIB 2017 coverage

The [manifest](miplib.tsv) pins the compressed bytes of every model in the
[official benchmark archive](https://miplib.zib.de/downloads/benchmark.zip).
Its names match [benchmark-v2.test](https://miplib.zib.de/downloads/benchmark-v2.test).
The [version 38 references](https://miplib.zib.de/downloads/miplib2017-v38.solu)
give 232 optima, seven infeasible models and one best-known cost. A
best-known cost provides a feasible reference, never a proof of optimality.

The [paired runner](../scripts/compare_miplib.py) alternates which solver
goes first in manifest order. It launches one process at a time and gives
each solver 0.25 seconds after parsing, with a separate eight-second
deadline for process startup, parsing, solve and output. HiGHS 1.16.1
runs through highspy. Setting its solve limit before loading the model
also timed out its parser during a preliminary sweep. The recorded
comparison sets that option after reading the MPS. Both solvers can
overrun their internal limit. We retain those times. A process killed at
the wall deadline has no RSS observation. The 1,500 MiB limit applies
to the size of the expanded MPS file.

A proof counts only within the solver budget, with a matching reference
and closed gap for an optimum. Both solvers' reported objective values
and bounds are checked against the references, allowing for published
rounding. The [point checker](../scripts/check_milp.py) uses a second MPS
reader to check jkopt exports by column name, integer coordinates,
absolute violations at most 1e-8 and recomputed costs. HiGHS points rely
on its own feasibility status. The shifted geometric mean uses a one-second
shift and charges the full budget for every unaccepted run.

The 13 development flags indicate overlap with the existing
[stress manifest](stress.tsv). Of the other 227 models, seven showed
numerical failures in a preliminary run and informed diagnosis. This
makes the larger group a regression suite. It can no longer serve as
a blind evaluation. Builds and tests ran during parts of the short
sweep. Use it for coverage and failure analysis. The longer comparisons
ran separately.

### Results at 250 ms

[All 480 runs](results/miplib-240-m1-pro.tsv) contain zero failed
reference or solution checks. No case had two accepted proofs, so there
is no paired time-to-proof speedup to report.

| Cases | jkopt proofs | HiGHS proofs | jkopt feasible | HiGHS feasible |
|---|---:|---:|---:|---:|
| 13 previously used | 8 | 0 | 10 | 2 |
| 227 others | 0 | 1 | 26 | 60 |
| All 240 | 8 | 1 | 36 | 62 |

The only HiGHS proof was on `sp150x300d`. jkopt reached 222 time
limits, rejected nine models whose integer domains remained unbounded
or exceeded its supported range, and stopped numerically on `glass4`.
HiGHS reached 233 solve limits and six wall limits. On the 220 cases
outside both the original 13 and the seven diagnostic models, jkopt
still had zero proofs and HiGHS had one.

| Solver | Shifted time | Median RSS | Largest recorded RSS | RSS samples |
|---|---:|---:|---:|---:|
| jkopt | 242.35 ms | 42.94 MiB | 2,761.28 MiB | 240 |
| HiGHS | 248.99 ms | 87.64 MiB | 1,208.03 MiB | 234 |

The [diagnostic subset](results/miplib-numerics-m1-pro.tsv) records the
seven initial numerical stops and the corresponding reruns. The solver
now retries a failing warm basis once and checks nearby prices when a
small error can invalidate a dual bound at infinity. Six cases reached
the time limit on the second run. The budget can expire before the
previous failure occurs. These observations do not prove convergence
or a general stability factor.

## Reproduction

From the repository root, with Python 3.12 or newer and uv installed,
download the archive once and keep the compressed models in the cache.

```sh
mkdir -p .cache
curl -fL https://miplib.zib.de/downloads/benchmark.zip -o .cache/benchmark.zip
python3 scripts/fetch_miplib.py .cache/benchmark.zip
mise exec -- cargo build --locked --release --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/compare_miplib.py target/release/jkopt \
  --seconds 0.25 --wall 8 --max-mib 1500 > .cache/sweep.tsv
python3 scripts/report_miplib.py .cache/sweep.tsv
```

For a deterministic longer sample, take the ten lowest compressed file
hashes outside the original development set. This includes two of the
diagnostic cases, `mad` and `mas74`.

```sh
awk -F '\t' '$5=="0" {print $4,$1}' benchmarks/miplib.tsv | LC_ALL=C sort | \
  head -10 | cut -d ' ' -f2 | xargs uv run scripts/compare_miplib.py \
  target/release/jkopt --seconds 5 --wall 35 --max-mib 1500 --names
```

The earlier ten-model comparison uses the same [runner](../scripts/compare_roster.py)
and the same pinned [stress inputs](stress-sources.md) as the
[previous experiment](milp-conflict.md). Eight of those ten models are
outside the 240-instance benchmark. Solver times exclude MPS parsing.
HiGHS runs in an existing Python process for this comparison. Each jkopt
wall time includes CLI startup, MPS loading and solution export.

```sh
uv run scripts/compare_roster.py target/release/jkopt --limit 5 --trials 1 \
  --names supportcase16 supportcase14 mod010 neos-2328163-agri qap10 \
  supportcase18 disctom neos-820879 neos-913984 eilC76-2
mise exec -- cargo run --locked --release --features threads,direct,wgpu --example node_batch
```
