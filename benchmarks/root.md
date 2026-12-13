# Root LP experiments on Apple M1 Pro

For the follow-up with reusable simplex bases, see [LP crossover](crossover.md).

The four [previous root timeouts](milp.md) cover two different questions.
Can jkopt certify the continuous relaxation cheaply? Can it also prove
anything about an integer solution? The first two cases now have exact
continuous witnesses. All four integer searches still timed out at one
LP node under a one-second solver budget.

## Continuous results

[Paired measurements](results/root-m1-pro.tsv) compare `3e00efa` and
`6dd283c` with `direct,wgpu` enabled, one CPU thread, f64 and tolerance
1e-8. Each value is the median of three fresh processes with alternating
build order. The automatic LP method previously timed out on all four
instances. It now solves two with zero pivots and zero reported residuals.
Process time includes startup and reading MPS input.

| Relaxed model | New solve time | New process time | LP objective |
|---|---:|---:|---:|
| supportcase30 | 83.7 µs | 13.77 ms | 0 |
| supportcase22 | 13.81 ms | 597.70 ms | 0 |

The [independent checker](../scripts/check_root.py) uses HiGHS to read
the pinned MPS files and evaluates the returned points with integer
arithmetic. On `supportcase30`, four sum equalities distribute their
right-hand sides across 256 variables each. On `supportcase22`, after
fixing positive-cost variables to zero and propagating bounds, 82 values
of ½ complete the point. All 261,630 original rows across the two models
pass. Nonnegative costs and variables prove optimality at zero.

## Integer search

The MILP solver keeps simplex for reoptimization and separately probes
the objective bound before search. On `supportcase22` it reports a lower
bound of **1** on timeout. An independent check fixes all positive-cost
variables to zero, then branches on `B2470(42)`. Propagation contradicts
`c14381` for zero and `c179021` for one. Hence at least one positive-cost
variable must be set in every integer solution. The smallest cost is 1.
This leaves both integer feasibility and the optimum unresolved.

The `supportcase30` objective is constant, so its new bound of zero says
nothing about feasibility. Neither scheduling instance returned a finite
integer bound. No case returned an incumbent.

## Cost of the same simplex work

These separate runs force simplex on the original relaxations and stop
at a fixed iteration budget including bound flips. Both builds report
the same objective, residuals, bound and gap at each stopping point.
None reached optimality. The ratios compare time for equal work only.

| Model | Iterations | Before (ms) | After (ms) | Before / after |
|---|---:|---:|---:|---:|
| supportcase30 | 7,000 | 161.98 | 166.87 | 0.97× |
| nursesched-medium-hint03 | 9,500 | 331.15 | 262.26 | 1.26× |
| physiciansched3-3 | 3,500 | 365.53 | 199.14 | 1.84× |
| supportcase22 | 400 | 777.28 | 413.31 | 1.88× |

The smaller model stays on the dense path and regressed by 3%.
On `supportcase22` the [pivot trace](results/pivot-trace-m1-pro.tsv)
shows indexed pricing on 400 of 400 pivots and indexed forward updates
on 399. The [architecture notes](../docs/architecture.md) describe
support tracking, fallback and conditional bound propagation.

## Degeneracy experiment

Of 2,994 dual exchanges in the four fixed workloads, 2,993 had zero
price change. These can still improve primal feasibility. We tested
preferring the column with fewer original nonzeros when the dual ratio
is zero and absolute pivot magnitudes tie. The experiment preserved
least-index mode and counted implicit activity columns as one nonzero.

In [one-second trials](results/pivot-tie-m1-pro.tsv) the median primal
residual improved on three models but worsened from 0.000412 to 0.00341
on `supportcase22`. All timed out. We kept the original tie rule. The
exploratory runs used a separate instrumented build with pivot logging
on both variants. They measure neither production throughput nor the
effect of a deficient-basis algorithm.

## Reproduce the production comparison

Run at a checkout containing the scripts. The release builds use
separate directories to preserve the corresponding Cargo manifests.

```sh
python3 scripts/fetch_stress.py --names supportcase22 supportcase30 nursesched-medium-hint03 physiciansched3-3
work=$(mktemp -d)
for rev in 3e00efa 6dd283c; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
done
before="$work/3e00efa/target/release/jkopt"
after="$work/6dd283c/target/release/jkopt"
python3 scripts/compare_root.py "$before" "$after"
uv run scripts/check_root.py --binary "$after"
```
