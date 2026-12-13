# MILP child relaxations on Apple M1 Pro

[Raw results](results/reoptimization-m1-pro.tsv) compare `7500651` and
`5fdbc7c` on the same four MIPLIB instances used for [LP crossover](crossover.md).
Both release builds enabled `direct,wgpu` and solved on one CPU thread in
f64 at tolerance 1e-8. We ran three fresh processes per configuration,
alternating build order. Times and peak resident memory are medians.
Solver time includes MILP setup. Process time also includes reading and
parsing MPS. Time limits are soft.

## Constant objective

On `supportcase30`, the earlier solver converted a feasible point into a
simplex basis with 1,024 column pushes. The new solver can accept a
verified feasible point directly. All objective coefficients are zero.
Both versions return the same lower bound of zero.

| Nodes allowed | Previous solve | New solve | Previous process | New process |
|---|---:|---:|---:|---:|
| Root only | 64.899 ms | 0.248 ms | 80.635 ms | 16.612 ms |
| Root and first child | timeout | 0.313 ms | 1,037.990 ms | 15.050 ms |

The root speedup is 262× in the solver and 4.9× in the process. The
runner used a one-second limit for each of these runs.

A completed run here returns `NodeLimit`. It has solved the requested
relaxations and has pending children. The first child can differ because
the two root solutions can lead to different branching decisions. The
two-node measurement includes the root. Each row is timed independently.

## Fixed iteration budgets

The other three models still use simplex. [Sparse updates](../docs/architecture.md#simplex-for-repeated-lps)
track which basic rows violate their bounds and which entries in the
work vectors need clearing. The runner capped the solves at three seconds.
Each trial reached the indicated iteration limit. Counts include individual
bound flips. The `supportcase22` measurement includes the root and work at
the first child. Both scheduling models remain at the root.

| Model | Iterations | Previous ms | New ms | Speedup |
|---|---:|---:|---:|---:|
| supportcase22 | 450 | 925.56 | 675.59 | 1.37× |
| physiciansched3-3 | 5,000 | 786.74 | 212.45 | 3.70× |
| nursesched-medium-hint03 | 11,500 | 560.35 | 534.04 | 1.05× |

## One-second search

All four full MILP searches timed out without an incumbent. Nodes count
relaxations started, including the last unfinished one. The lower bound on
`supportcase22` stayed at 1. Neither scheduling run returned a finite
bound. Counts include projection sweeps, so they are not interchangeable
with simplex pivot counts.

| Model | Nodes before → after | Iterations before → after | Peak MiB before → after |
|---|---:|---:|---:|
| supportcase30 | 2 → 63 | 4,550 → 14,011 | 29.8 → 24.7 |
| supportcase22 | 2 → 2 | 474 → 752 | 401.9 → 412.9 |
| physiciansched3-3 | 1 → 1 | 6,310 → 13,119 | 303.4 → 382.8 |
| nursesched-medium-hint03 | 1 → 1 | 13,578 → 13,476 | 164.4 → 164.6 |

On `physiciansched3-3`, peak memory increased during the timed search.
At the same 5,000 iterations both builds used about 296 MiB. The
small difference on `nursesched-medium-hint03` warrants more trials
before drawing conclusions.

The [MILP tests](../tests/milp.rs) compare 256 constant-cost binary
models against exhaustive enumeration. The separate scaling sweep used
10,000 nine-variable models starting at seed 20,000 with five row scales
each. It found no incorrect or unresolved results. The scaling sweep
exercises general search on shorter models.

## Reproduce

Run at a checkout containing the comparison script.

```sh
python3 scripts/fetch_stress.py --names supportcase22 supportcase30 nursesched-medium-hint03 physiciansched3-3
work=$(mktemp -d)
for rev in 7500651 5fdbc7c; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
done
python3 scripts/compare_root.py "$work/7500651/target/release/jkopt" "$work/5fdbc7c/target/release/jkopt" --reopt
mise exec -- cargo run --release --locked --example milp_scale -- 20000
```
