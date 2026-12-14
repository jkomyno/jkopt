# Milestone 19. Mixed-integer block pricing

Two [pricing](../docs/architecture.md#mixed-integer-block-pricing)
runs on MIPLIB reached gaps below 1% before solving the first LP.
A separate [partial-load search](../docs/architecture.md#switched-quantities)
closed the gap on `neos-1171737`. These three development cases
motivated the changes. The broader regression comparison uses the
same 178 cached problems as milestone 18.

## Equal time

The [paired runs](results/milp-19-repeat-m1-pro.tsv) alternate
M18 and M19 five times at 250 ms per solve. All five trials of each
build returned the same objective and bound on each case. The gap
is the difference divided by the larger of one and the absolute
incumbent objective. All three minimize.

| MIPLIB model | M18 gap | M19 gap | M19 incumbent | M19 lower bound | Reference optimum |
| --- | ---: | ---: | ---: | ---: | ---: |
| neos-1171737 | 2.094% | 0% | −195 | −195 | −195 |
| pg | 94.845% | 0.757% | −8,616.13 | −8,681.36 | −8,674.34 |
| pg5_34 | 20.541% | 0.596% | −14,282.77 | −14,367.87 | −14,339.35 |

M19 proved `neos-1171737` in a median 1.79 ms. M18 timed out with
−191. The other four build and model combinations timed out.
A smaller gap at the deadline gives no time-to-proof ratio.

In the [five-second comparison](results/milp-19-highs-m1-pro.tsv)
both solvers used one thread. This is one run per solver and case.

| Model | jkopt gap | HiGHS 1.16.1 gap | Outcome |
| --- | ---: | ---: | --- |
| neos-1171737 | 0% | 3.175% | jkopt proved optimality in 1.87 ms. HiGHS timed out. |
| pg | 0.757% | 5.254% | Both timed out. jkopt had the better incumbent and bound. |
| pg5_34 | 0.596% | 0.343% | Both timed out. HiGHS had the better incumbent and bound. |

jkopt had the same incumbents and bounds on the two open solves
at five seconds as at 250 ms. The initial improvement did not carry
through to further progress in branch and bound.

## Cost of primal recovery

Both `pg` models have 100 switches and 2,500 continuous fractions
coupled by 25 resources. The [iteration-limited runs](results/milp-19-fixed-m1-pro.tsv)
stop at 160 iterations or two seconds. M19 spent all 160 iterations
pricing, with zero LP nodes. M18 entered simplex. The iteration
counts describe different work. M19 took a median 8.18 ms on
`pg` and 7.43 ms on `pg5_34`, including structure discovery and
feasibility checks.

The [separate comparison](results/milp-19-exchange-m1-pro.tsv)
isolates the cost of refilling spare capacity and trading loads
between active blocks. Medians are over five trials. Bounds stayed
identical in each pair.

| Model | Pricing and greedy recovery | With refill and trades | Gap before | Gap after |
| --- | ---: | ---: | ---: | ---: |
| pg | 5.16 ms | 8.28 ms | 1.659% | 0.757% |
| pg5_34 | 5.73 ms | 7.62 ms | 1.164% | 0.596% |

## Independent checks

The [activation checker](../scripts/check_activation.py) sums 39
disjoint unit rows of capacity five covering the full objective
on `neos-1171737`. A feasible schedule reaching 195 units
therefore proves the minimum of −195. The [original and 32 shuffled inputs](results/milp-19-orders-m1-pro.tsv)
all reached that value with zero measured violation in 1.80–2.49 ms.
The [earlier activation case](results/milp-19-old-m1-pro.tsv) also
retained all 33 proofs.

The [pricing checker](../scripts/check_block_prices.py) uses HiGHS to
solve a continuous relaxation with extra inequalities. Each item's
fraction is bounded by the activation fraction of its block. The
private slack in a complemented block is also bounded by its upper
limit times that fraction. For these inputs, dividing an active
fractional block by its activation gives a feasible fully enabled
block. This means any price bound must also hold for the strengthened
LP. The comparison is a numerical cross-check, with a relative
tolerance of 1e-8.

| Model | Pricing bound | Strengthened LP | Gap range over 33 orders |
| --- | ---: | ---: | ---: |
| pg | −8,681.36 | −8,680.48 | 0.740–0.775% |
| pg5_34 | −14,367.87 | −14,367.04 | 0.587–0.599% |

[All 66 runs](results/milp-19-links-m1-pro.tsv) returned the same
bound within each problem after 160 passes. Every exported solution
passed the original MPS check. The independent LP leaves less than
one objective unit of room for better prices on each model. By
comparison the original-order incumbents are 58.21 and 56.58 units
from the known optima. Improving the choice of active blocks and
propagating prices into the search are the next priorities.

## MIPLIB regression comparison

In the [single paired sweep](results/milp-19-paired-m1-pro.tsv)
the time limit was 250 ms with an eight-second process limit.
All 17 previous proofs held and M19 added one. Both builds produced
checked incumbents on the same 90 cases, with four better objectives
for M19 and 86 ties at tolerance 1e-8. No independent check failed.

| Metric | M18 | M19 |
| --- | ---: | ---: |
| Accepted proofs | 17/178 | 18/178 |
| Median gap on 90 common incumbents | 33.43% | 32.72% |
| Median time to first incumbent | 1.73 ms | 1.84 ms |
| Shifted geometric mean time to proof | 226.20 ms | 224.64 ms |
| Median peak RSS | 24.47 MiB | 24.68 MiB |

The shifted mean adds one second before averaging geometrically
and charges timeouts the full limit. Of 174 common bounds, 11
improved and eight weakened at the deadline. Three gaps worsened,
on `mcsched`, `neos-3024952-loue` and `trento1`. Outside the three
targeted cases, 18 inputs showed a different objective or bound.
A [2,000-iteration replay](results/milp-19-replay-m1-pro.tsv)
gave identical statuses, nodes, objectives and bounds on all 18.
That replay ran alongside a build and checks outcomes only. It
cannot rule out runtime regressions at the deadline. The full
sweep does not establish an overall 200× speedup or GPU performance.

## Reproduction

Use the [cached input instructions](milp-11.md#reproduction) including
the list in `.cache/milp-11-names`. Build M18 (`a2fdf57`), initial
pricing (`11ee218`) and M19 (`537b1ad`) with the command below.
Save each executable as `.cache/before`, `.cache/pricing` and
`.cache/after` respectively. Run the following comparisons with
the M19 scripts. All timings used an Apple M1 Pro with 32 GiB RAM,
one CPU thread and solver tolerance 1e-8. Solver times exclude
CLI startup, MPS parsing and the independent solution check.

```sh
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
compare_blocks() {
  uv run scripts/compare_miplib_root.py "$1" .cache/after \
    --nodes 1000000000 --iterations "$2" --seconds "$3" --repeat 5 \
    --names pg pg5_34 neos-1171737
}
compare_blocks .cache/before 160 2
compare_blocks .cache/before 100000000 0.25
compare_blocks .cache/pricing 160 2
uv run scripts/check_activation.py .cache/after --name neos-1171737
uv run scripts/check_activation.py .cache/after
uv run scripts/check_block_prices.py .cache/after
uv run scripts/compare_miplib.py .cache/after --seconds 5 --wall 15 \
  --names pg pg5_34 neos-1171737
uv run scripts/compare_miplib.py .cache/after --baseline .cache/before \
  --seconds 0.25 --wall 8 --names $(cat .cache/milp-11-names) > .cache/paired.tsv
python3 scripts/report_miplib.py .cache/paired.tsv --names $(cat .cache/milp-11-names)
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 2000 --seconds 10 --names \
  cmflsp50-24-8-8 comp07-2idx germanrr mcsched milo-v12-6-r2-40-1 \
  neos-3024952-loue neos-4738912-atrato neos-662469 neos8 opm2-z10-s4 \
  seymour seymour1 sing326 sing44 tbfp-network trento1 uccase9 unitcal_7
```
