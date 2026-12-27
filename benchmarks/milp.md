# MILP performance and stability on Apple M1 Pro

On ten [MIPLIB models](stress.tsv) and six [production plans](lots.md),
jkopt went from **8/16 to 11/16** accepted cases. The shifted geometric
mean fell from 473.66 ms to 242.93 ms, a **1.95×** improvement. This
compares jkopt `1c0579e` with `05a9497`. HiGHS supplied an independent
MPS reader for checking solutions. We did not time HiGHS here.

## CPU results

The [160 measurements](results/milp-paired-m1-pro.tsv) include solver
time, whole-process time, peak RSS, node and iteration counts, objectives
and gaps. Each model ran five times per release build with alternating
order. Both used one CPU thread, a one-second solver budget, 100,000
nodes, tolerance 1e-8 and a 20-second process timeout. Acceptance requires
a timely optimal result with gap and violation at most 1e-8 and a matching
reference objective where available, or a matching infeasibility result.
For the suite score each failure costs one second. Take the median per
model, then the geometric mean with a one-second shift. All five trials
agreed on acceptance for each model and build.

| Selected model | Before, median solve | After, median solve | Solve speedup | Process speedup |
|---|---:|---:|---:|---:|
| lots-64 | 727.41 ms | 32.33 µs | 22,497× | 70.4× |
| flugpl | 109.82 ms | 117.00 µs | 939× | 12.1× |
| enlight4 | 3.79 ms | 17.37 µs | 218× | 1.3× |
| gr4x6 | 2.13 ms | 2.15 ms | 0.99× | 1.02× |

Only `lots-64` cleared 1,000× in solver time among the cases both builds
solved. Recognizing fixed-charge paths replaces tree search with exact
dynamic programming. The release binary in this study used four-lane
NEON `mla.4s` and `umin.4s` instructions in the inventory update.
The [current CPU path](lots.md#path-solver-limits) uses a moving minimum.
The measured gain includes the algorithm change. On `flugpl`, integer presolve and
branching cut the node count from 36,067 to nine.

Three previously unresolved models now finish. Binary packing solves
`markshare_4_0` at cost 1, parity reduction leaves one LP for
`enlight_hard` at 37 and the path solver closes `lots-128` at 11,748.
A [separate check](results/milp-verified-m1-pro.tsv) verified the ten
returned points using HiGHS to read the original constraints. Maximum
violation was 1.82e-12. The infeasible status for `enlight4` agreed
with the MIPLIB reference.

The [follow-up comparison](root.md) isolates simplex work, standalone LP
relaxations and binary bounds on the four root timeouts.

Five cases still time out in this baseline. `supportcase30`, `supportcase22`,
`nursesched-medium-hint03` and `physiciansched3-3` spend the budget
at the root LP. `markshare2` explores tens of thousands of nodes.

## Stability under a change of units

The [scale sweep](../examples/milp_scale.rs) generates feasible signed
binary models with nine variables, one equality and three inequalities.
It enumerates all 512 assignments to verify the returned point and optimum
in original units. Each model runs at five row scales from 2⁻⁶⁰ through
2⁶⁰, with a 2,048-node and one-second limit per solve. Count a model
as failed if any scale produces a wrong result or no definitive answer.

After development on seeds 0–9,999, we tested seeds 10,000–19,999.
The baseline left [1,126 of 50,000 solves](results/milp-scale-m1-pro.tsv)
unresolved across 1,084 models. The revision resolved all 50,000. Both
builds had zero wrong answers. The new result clears the sample threshold
of at most ten failed models for a 100× reduction. Zero failures gives
no finite observed ratio. This test measures sensitivity to row units
on small binary problems only.

## Parallel paths on Metal

The [batch example](../examples/flow_batch.rs) changes costs between
paired solves. Times are medians of six pairs after one warm-up per
shape. The [raw results](results/milp-flow-m1-pro.tsv) retain warm-ups.
Objectives matched across devices. Timings include path recognition,
transfers, computation, reconstruction and point checks. They exclude
model construction and cost updates.

| Independent paths × periods | CPU | Native wgpu on Metal |
|---|---:|---:|
| 1 × 128 | 39.7 µs | 1,906.7 µs |
| 32 × 128 | 1,182.4 µs | 2,348.7 µs |
| 512 × 8 | 943.0 µs | 1,264.5 µs |

The [CubeCL kernel](../src/pdlp/gpu/flow.rs) runs one workgroup per
path and one lane per inventory level with exact u32 costs. A single
readback transfers all cost tables. The CPU won all three medians, so
GPU execution remains opt-in for recognized paths. These runs give no
CUDA or browser timings. See [dispatch conditions](lots.md) and
[search details](../docs/architecture.md#mixed-integer-search).

## Reproduce

Run from the repository root at the measured revision or a checkout
containing these scripts. The first command fetches only the MILP inputs.

```sh
python3 scripts/fetch_stress.py --names flugpl gr4x6 enlight4 markshare_4_0 \
  markshare2 enlight_hard supportcase30 nursesched-medium-hint03 physiciansched3-3 supportcase22
python3 scripts/generate_lots.py
old=$(mktemp -d)
git archive 1c0579e | tar -xf - -C "$old"
cp examples/milp_scale.rs "$old/examples/"
mise exec -- cargo build --release --locked --manifest-path "$old/Cargo.toml" --features direct,wgpu --bin jkopt
mise exec -- cargo build --release --locked --features direct,wgpu --bin jkopt
python3 scripts/compare_milp.py "$old/target/release/jkopt" target/release/jkopt
uv run scripts/check_milp.py
mise exec -- cargo run --release --locked --manifest-path "$old/Cargo.toml" --example milp_scale -- 10000
mise exec -- cargo run --release --locked --example milp_scale -- 10000
mise exec -- cargo run --release --locked --features direct,wgpu --example flow_batch -- wgpu
```
