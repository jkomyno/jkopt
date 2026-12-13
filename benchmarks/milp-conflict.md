# Closing the gap on neos-820879

The [previous comparison](milp-assignment.md) left jkopt behind HiGHS on
this MIPLIB model. Both solvers found feasible solutions within five
seconds. The two questions were how far each cost was from the reference
optimum and how tightly each solver could bound the remaining improvement.

## Five-second results

| Solver | Feasible cost ↓ | Lower bound ↑ | Relative gap ↓ |
|---|---:|---:|---:|
| jkopt before | 25,926 | 24,874.27 | 4.057% |
| HiGHS 1.16.1 | 25,609 | 25,207.00 | 1.570% |
| jkopt after | 25,468 | 25,267.56 | 0.787% |

The [baseline](results/milp-conflict-base-m1-pro.tsv) ran once. The new
build and HiGHS each ran once in the [ten-model comparison](results/milp-conflict-highs-m1-pro.tsv)
and [twice more](results/milp-conflict-repeat-m1-pro.tsv). The table
reports medians. The runs used one CPU thread on an Apple M1 Pro running
macOS 27.2.1, 1e-8 tolerances and a five-second limit. jkopt also capped
LP solves at 100,000. The runners alternated solver order across
models or repeated trials.

**Both solvers timed out.** The [pinned reference](stress.tsv) gives an
optimum of 25,468 to integer precision. The new build matched it in all
three comparisons. A separate MPS reader checked every exported jkopt
point against the original model and measured zero maximum violation.
The difference between the feasible cost and the certified lower bound
is still about 200.44. The solver reports this gap independently of
the reference value.

## Where the improvement comes from

[Conflict probing and clique cuts](../docs/architecture.md#binary-covers-with-balance-constraints)
tighten the root relaxation. Branching near 0.51 slightly favors choosing
a column and eliminating the other choices in its group. This parameter
was tuned on the original model. In the first 128 LP solves,
the solver can continue a dive when the current node bound is more
than 2% below the incumbent. Otherwise it prioritizes the open nodes
with the smallest inherited lower bounds.

In [five runs capped at 20 LP solves](results/milp-conflict-trials-m1-pro.tsv),
jkopt reached 25,468 with a lower bound of 25,146.05 in every run.
Median solve time was 155.0 ms and wall time was 184.6 ms. Three more
runs with the full budget took a median 1,199 LP solves and 47.19 MiB
of peak process memory. These CLI trials omit point export. An
additional 20-LP run exported a point that passed independent
verification with zero violation. The result files record zero accepted proofs because the search reached a node or
time limit.

## Sensitivity to input order

[The permutation check](../scripts/check_conflicts.py) shuffles whole
columns and constraint declarations, leaving all names, coefficients,
bounds and right-hand sides intact. Each build gets one second per
ordering. The first eight seeds informed the dive policy. The next
eight were held back until after the policy was fixed.

| Seeds | Median gap before | Median gap after | Smaller gap | Cheaper feasible point |
|---|---:|---:|---:|---:|
| 1–8 | 4.003% | 2.134% | 8/8 | 6/8 |
| 9–16 | 4.387% | 2.513% | 8/8 | 7/8 |

The new build raised the lower bound in [all 16 comparisons](results/milp-conflict-shuffle-m1-pro.tsv).
None of its reordered runs reached the reference cost within one second.
These runs test sensitivity to representation on a single model. They
provide no estimate of the speedup on unseen MILPs.

## Ten-model comparison

The [same ten development inputs](results/milp-conflict-highs-m1-pro.tsv)
gave seven proofs and nine feasible points for jkopt, versus five proofs
and eight feasible points for HiGHS. These counts were unchanged.
All nine exported jkopt points had zero maximum violation. With a
one-second shift and unfinished proofs charged five seconds, geometric
mean solver times to proof were 0.759 s and 2.035 s respectively, a
2.68× ratio. Neither solver proved `neos-820879`, so improving its gap
has no effect on this metric. The other two outstanding proofs are
`neos-2328163-agri` and `eilC76-2`.

## Reproduction

Build the `995e2e0` and `1c01300` revisions separately with
`mise exec -- cargo build --locked --release --features direct,wgpu --bin jkopt`.
Save the executables as `$before` and `$after`. Run the comparison
scripts from the newer checkout.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
set -- supportcase16 supportcase14 mod010 neos-2328163-agri qap10 supportcase18 disctom neos-820879 neos-913984 eilC76-2
python3 scripts/fetch_stress.py --names "$@"
uv run scripts/compare_roster.py "$before" --limit 5 --trials 1 --names neos-820879
uv run scripts/compare_roster.py "$after" --limit 5 --trials 1 --names "$@"
uv run scripts/compare_roster.py "$after" --limit 5 --trials 2 --names neos-820879
uv run scripts/check_conflicts.py "$before" "$after"
for nodes in 100000 100000 100000 20 20 20 20 20; do
  python3 scripts/run_stress.py stress --names neos-820879 --method milp \
    --seconds 5 --tolerance 1e-8 --nodes "$nodes" --binary "$after"
done
```
