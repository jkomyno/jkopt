# LP crossover on Apple M1 Pro

The [previous experiment](root.md) found optimal continuous points for
two models. Branch-and-bound still spent its full second solving the
root relaxation. With [crossover](../docs/architecture.md#lp-crossover),
both searches now finish the root and start the first child. All four
integer searches still run out of time. See [child relaxations](reoptimization.md)
for the follow-up on constant objectives and sparse updates.

## Matched MILP comparison

[Raw measurements](results/crossover-tree-m1-pro.tsv) compare the solver
at `74ca66f` and `8ed1cab` on one CPU thread in f64. Both builds enabled
`direct,wgpu`. The runner alternated build order across three trials with
a one-second solver limit and tolerance 1e-8. The table gives medians.
Process time includes startup and MPS parsing. Memory is peak resident
size for the whole process in the one-node runs.

| Model | Previous root | New root | New process | Root peak MiB, before → after |
|---|---:|---:|---:|---:|
| supportcase22 | timeout | 83.2 ms | 618.7 ms | 419.5 → 355.1 |
| supportcase30 | timeout | 63.1 ms | 77.6 ms | 24.6 → 15.6 |
| nursesched-medium-hint03 | timeout | timeout | 1206.4 ms | 164.0 → 164.0 |
| physiciansched3-3 | timeout | timeout | 1364.4 ms | 308.9 → 309.8 |

The one-node runs return `NodeLimit` on the two completed roots. Both
have a fractional solution and pending children. With a 100,000-node limit
the same cases visit two nodes, up from one. Both scheduling instances
still spend the entire budget at the root. The integer lower bounds on
`supportcase22` and `supportcase30` remain 1 and 0 respectively.

## Cost of obtaining a basis

The [standalone example](../examples/crossover.rs) relaxes integrality and
uses the default build. [All 72 trials](results/crossover-m1-pro.tsv)
include solver construction and exclude parsing. Modes rotate across
three trials. The table gives median elapsed milliseconds to a verified
simplex solution. A timeout means all three final solves hit their limit.

| LP | Cold simplex | Automatic + crossover | PDHG + crossover |
|---|---:|---:|---:|
| supportcase22 | timeout | 67.150 | timeout |
| supportcase30 | timeout | 59.019 | 65.422 |
| nursesched-medium-hint03 | timeout | timeout | timeout |
| physiciansched3-3 | timeout | timeout | timeout |
| AFIRO | 0.021 | 0.027 | 0.192 |
| BLEND | 0.482 | 0.466 | 5.832 |
| ADLITTLE | 0.309 | 0.285 | 2.917 |
| 25FV47 | 118.226 | 106.361 | 322.427 |

Cold simplex has one second. Each seeded mode first solves at tolerance
1e-6 with a 200 ms limit. Crossover and the final simplex solve each
have their own one-second limit. These are soft deadlines. The final
tolerance is 1e-8 for all modes. Matching optimal results agree on the
reported objective. We report timeouts separately because the
methods have different total budgets.

On `supportcase22` the automatic point leads to 82 structural basis
columns. On `supportcase30`, automatic selection and PDHG both require
1,024 sequential column pushes. All three bases need zero subsequent
repair iterations. The `pushes` column counts only sequential pushes.
Rank selection, short moves along the face and refactorization count
toward elapsed time. Automatic selection can also retain a simplex
basis it already has.

On BLEND, PDHG reduces simplex iterations from 98 to 6, yet the complete
sequence takes longer. PDHG crossover remains opt-in. The MILP search
uses a verified point on the cheapest face of eligible unit boxes.

## Numerical checks

The [crossover tests](../tests/simplex.rs) compare 400 noisy starts on
two-variable LPs against independently enumerated vertices. Every final
objective agreed within 1e-7. A separate regression test covers a
slightly violated constraint whose small pivot could reverse a push.

As a broader MILP regression check, the [scaling sweep](../examples/milp_scale.rs)
solved 10,000 nine-variable binary models at five row scales each, with
zero wrong or unresolved results against enumeration. These small models
have fewer rows than columns and do not exercise automatic root crossover.

## Reproduce

Run in the repository at `8ed1cab`. The baseline solver sources are
unchanged from `6dd283c`.

```sh
python3 scripts/fetch_stress.py --names supportcase22 supportcase30 nursesched-medium-hint03 physiciansched3-3
python3 -I scripts/fetch_benchmarks.py --tier 2
old=$(mktemp -d)
git archive 74ca66f | tar -xf - -C "$old"
mise exec -- cargo build --manifest-path "$old/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
mise exec -- cargo build --locked --release --features direct,wgpu --bin jkopt
python3 scripts/compare_root.py "$old/target/release/jkopt" target/release/jkopt --tree
mise exec -- cargo run --release --locked --example crossover -- \
  .cache/benchmarks/stress/{supportcase22,supportcase30,nursesched-medium-hint03,physiciansched3-3}.mps \
  .cache/benchmarks/netlib/{afiro,blend,adlittle,25fv47}.mps
mise exec -- cargo test --locked --test simplex
mise exec -- cargo run --release --locked --example milp_scale -- 10000
```
