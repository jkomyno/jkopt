# Milestone 9 on Apple M1 Pro

The experiments use the CPU search at `a8ba1ea`, one f64 thread and a
tolerance of 1e-8. The machine has 32 GiB of RAM. The [search design](../docs/architecture.md#root-cuts-and-primal-heuristics)
describes the cuts, bounded auxiliary LPs and validity checks.

The [follow-up on finite domains and switched quantities](activation.md)
retests all nine rejected models and checks a new proof for `neos-1171448`.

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

### Five seconds on a hash-selected sample

Neither solver proved any of the ten [sampled problems](results/miplib-sample-m1-pro.tsv).
HiGHS reported five feasible points. The two jkopt points both passed
independent verification. On those two cases HiGHS obtained lower costs
(`mad` 0.2366 vs 0.43 and `mas74` 12,015.09 vs 12,555.80).
`neos-3046615-murg` has an unsupported integer domain in jkopt.
All remaining runs reached their internal time limit. HiGHS took 11.09 s
inside the solver on `neos-4647030-tutaki`, the largest overrun. Both
shifted scores are 5 s because the metric caps unsuccessful runs.

This identifies a concrete next test for primal heuristics. On
`neos-1171448` the solvers reached almost identical lower bounds near
−309. HiGHS found a feasible cost of −308 while jkopt found no point.

## Five seconds on the ten development models

The [single paired trial](results/milp-9-highs-m1-pro.tsv) produced
**seven proofs for jkopt and five for HiGHS**. The shifted geometric
means were 0.764 s and 2.056 s (2.69×). Every exported jkopt point,
including the two from unfinished solves, had zero measured violation.
All ten models have informed solver design.

| Model | jkopt solve | HiGHS solve | HiGHS time / jkopt time |
|---|---:|---:|---:|
| supportcase16 | 46.55 ms | 49.73 ms | 1.07× |
| supportcase14 | 61.39 ms | 46.28 ms | 0.75× |
| mod010 | 207.79 ms | 471.86 ms | 2.27× |
| disctom | 1.56 ms | 2,172.85 ms | 1,393× |
| neos-913984 | 1.75 ms | 782.84 ms | 446× |
| qap10 | 2.44 ms | limit | >2,048× |
| supportcase18 | 0.48 ms | limit | >10,349× |

The last two ratios divide five seconds by the unrounded jkopt proof
time. They are lower bounds for this trial. The four largest gains
come from [existing structural methods](milp-assignment.md). These
observations do not establish a 100× general improvement from the new
cuts or branching rules.

| Unfinished model | jkopt incumbent | jkopt bound | HiGHS incumbent | HiGHS bound |
|---|---:|---:|---:|---:|
| neos-2328163-agri | none | 27,254.625 | none | 27,095 |
| neos-820879 | 25,468 | 25,267.56 | 25,609 | 25,207 |
| eilC76-2 | 852.783085 | 743.95 | none | none |

A [separate before and after trial](results/milp-9-before-m1-pro.tsv)
compared the preceding release binary (`direct,wgpu`) with the new
one (`threads,direct,wgpu`), both on a single CPU thread. On `eilC76-2`
the incumbent fell from 3,630.856792 to 852.783085. The relative gap fell
from 79.70% to 12.75%. The lower bound on `neos-2328163-agri` increased
from 26,069 to 27,254.625. Neither version found a feasible point there.

## Packed node relaxations on Metal

The [example](../examples/node_batch.rs) changes upper bounds for
17 or 129 copies of a 16-variable LP with 16 rows and 32 nonzeros.
Each copy consists of eight independent two-variable blocks. Their
analytic solutions let the runner check every coordinate in every
lane, even though the packed solver reports one aggregate status.

All methods reuse one session. There is one untimed warm-up followed
by five trials in rotating order. The timer includes changing bounds,
packing the sparse matrix in the batched path and waiting for the
result. It excludes constructing the initial session and checking the
returned coordinates. All runs require an optimal status at tolerance
1e-6 and maximum coordinate error below 1e-3. The CPU reference uses
f64 simplex. Metal uses f32 PDHG with host-side residual evaluation.

[With optional CPU refinement](results/milp-9-metal-direct-m1-pro.tsv),
all 30 timed batches passed with maximum coordinate error below 7e-16.
The table shows median milliseconds and the range over five runs.
The speedup column compares two ways to run the Wgpu solver.

| Nodes | CPU simplex | Serial Metal | Packed Metal | Serial / packed |
|---|---:|---:|---:|---:|
| 17 | 0.081 (0.078–0.084) | 19.42 (17.32–22.70) | 2.03 (1.91–2.22) | 9.56× |
| 129 | 0.289 (0.283–0.304) | 140.58 (126.33–142.03) | 6.18 (5.88–7.77) | 22.73× |

[With only the wgpu feature](results/milp-9-metal-m1-pro.tsv), the
solver runs without optional active-set refinement. All 30 timed
batches passed with maximum coordinate error 0.000121. On 129 lanes
the serial path slowed more than the packed path. This explains why
the larger batching factor coincided with a longer packed solve.

| Nodes | CPU simplex | Serial Metal | Packed Metal | Serial / packed |
|---|---:|---:|---:|---:|
| 17 | 0.086 (0.080–0.097) | 132.76 (131.66–134.78) | 8.91 (8.19–9.29) | 14.90× |
| 129 | 0.281 (0.277–0.302) | 627.40 (595.87–705.93) | 10.33 (9.17–13.05) | 60.76× |

Warm CPU simplex still won on these tiny LPs. The packed result
does not supply a bound for any individual node. A general MILP
speedup would require validated lane bounds, a policy for choosing
batches and a measured advantage over the CPU on representative
nodes. These are end-to-end session measurements, including host
work. No CUDA run was performed.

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
python3 scripts/fetch_stress.py --names supportcase16 supportcase14 mod010 \
  neos-2328163-agri qap10 supportcase18 disctom neos-820879 neos-913984 eilC76-2
uv run scripts/compare_roster.py target/release/jkopt --limit 5 --trials 1 \
  --names supportcase16 supportcase14 mod010 neos-2328163-agri qap10 \
  supportcase18 disctom neos-820879 neos-913984 eilC76-2
mise exec -- cargo run --locked --release --features threads,direct,wgpu --example node_batch
mise exec -- cargo run --locked --release --features wgpu --example node_batch
```
