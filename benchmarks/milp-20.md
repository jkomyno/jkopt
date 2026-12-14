# Milestone 20. Conditional pricing bounds

jkopt now proves optimality on `pg` and `pg5_34` with one continuous
LP solve each. The two MIPLIB models each have 100 switches and
25 shared resources. We used both models to develop the algorithm.
The [implementation notes](../docs/architecture.md#conditional-bounds-for-binary-switches)
explain how a pricing pass can bound an entire subtree.

## Time to proof

The [matched comparison](results/milp-20-repeat-m1-pro.tsv) alternated
the two builds over five trials per model at 250 ms. Milestone 19
timed out on all ten runs. Milestone 20 proved all ten optima.
Times in the table are medians. Process time includes MPS parsing
and CLI startup. The independent solution check runs separately.

| Model | M19 final gap | M20 solver | M20 process | M20 objective |
| --- | ---: | ---: | ---: | ---: |
| pg | 0.757% | 10.60 ms | 23.61 ms | −8,674.34260712 |
| pg5_34 | 0.596% | 13.89 ms | 26.59 ms | −14,339.35344693 |

In a [second comparison](results/milp-20-highs-m1-pro.tsv) at five
seconds, HiGHS 1.16.1 reached the deadline on both models. The final
HiGHS gaps were 5.254% and 0.343% respectively. jkopt finished in
11.01 ms and 14.10 ms. This was one run per solver per input.
The timeouts leave the HiGHS time to proof unknown.

### What helped

Root fixing and conditional child bounds alone left both gaps
unchanged in exploratory 250 ms runs. Ranking complete assignments
allowed the search to reach better incumbents. A second resource
price vector also rejected assignments with too much spare capacity.
The solver keeps up to 64 candidates and a bound on every omitted
assignment.

The [ablation](results/milp-20-refine-m1-pro.tsv) compares that
version with the one that also reprices leading assignments before
solving their LPs. These are medians over five alternating trials.

| Model | Before | After | LP solves before | LP solves after |
| --- | ---: | ---: | ---: | ---: |
| pg | 10.44 ms | 10.56 ms | 1 | 1 |
| pg5_34 | 69.01 ms | 13.81 ms | 18 | 1 |

On `pg5_34` the extra pricing made the proof about five times faster.
On `pg` it added a small cost.

## Checking the proofs

The [permutation test](results/milp-20-proof-m1-pro.tsv) shuffles
row order and the columns in each MPS section. Both original inputs
and 32 permutations of each reached the reference optimum using one
LP. Solver times ranged from 10.54 to 12.46 ms on `pg` and 13.87
to 16.67 ms on `pg5_34`. All 66 exported solutions passed an
independent MPS check with maximum measured violation below 3e-13.
The [160-iteration replay](results/milp-20-links-m1-pro.tsv) also
checks the initial pricing bounds against the strengthened continuous
LP before any fixed assignment LP can start.

A separate [rational checker](../scripts/check_gate_bound.py) reads
the pinned original MPS files without calling jkopt. It verifies
that disabled blocks must have zero load, then asks HiGHS for LP
multipliers. For each multiplier vector it calculates the row bound
and reduced costs using exact fractions of the parsed binary floats.
It minimizes the reduced cost of each linked box at both switch
values. Any multiplier with the wrong sign for an infinite row
endpoint fails the check.

Three such bounds screen assignments. The checker enumerates subsets
of deviations from the cheapest choices under the first bound,
stopping a subtree when additional deviations cannot lower that bound.
It requests fresh multipliers at remaining assignments with switches
fixed and checks them against the original rows. The
[results](results/milp-20-lower-m1-pro.tsv) establish lower bounds
within 0.00001 of the published reference values.

| Model | Assignments visited | Additional fixed LPs | Verified lower bound |
| --- | ---: | ---: | ---: |
| pg | 176 | 1 | −8,674.34261712 |
| pg5_34 | 105,380 | 17 | −14,339.35346000 |

Changing the lower-bound target to 0.00001 **above** each reference
made both checks fail. The checker verifies the objective threshold
independently. The exported primal points still use floating-point
feasibility tolerances. Checker runtimes are excluded from solver
measurements.

## Regression sweep

The [single paired sweep](results/milp-20-paired-m1-pro.tsv)
used a 250 ms solve budget and an eight-second process limit per
problem. M20 retained every previous proof and added the two above.
The builds found checked solutions on the same 90 problems. All
independent checks passed.

| Metric | M19 | M20 |
| --- | ---: | ---: |
| Accepted proofs | 18/178 | 20/178 |
| Median gap on common incumbents | 32.72% | 32.72% |
| Median first incumbent | 1.79 ms | 1.79 ms |
| Shifted geometric mean time to proof | 224.54 ms | 221.65 ms |
| Median peak RSS | 25.00 MiB | 24.71 MiB |

The shifted mean adds one second before averaging geometrically and
charges each timeout the full limit. At the deadline, three objectives
improved, 85 tied and two worsened (`mad` and `neos-957323`).
Of 174 common bounds, 12 improved and nine weakened. The gap
worsened on six models. Outside the two target cases, 21 inputs
showed a change in objective or bound at tolerance 1e-8. In the
[2,000-iteration replay](results/milp-20-replay-m1-pro.tsv) all 21
returned identical statuses, node counts, objectives and bounds.
The replay ran alongside a build and compares outcomes only.
In [five more alternating trials](results/milp-20-drift-m1-pro.tsv)
at 250 ms, both versions had the same median objective on `mad` and
`neos-957323` and the same median bound on `bppc4-08` and
`neos-950242`. Individual runs still varied. The overall time metric
improved by about 1.3%. The 200× overall target remains open.
These measurements cover the CPU path only.

## Reproduction

Use the [pinned MIPLIB cache and input list](milp-11.md#reproduction).
Build milestone 19 (`dfeb063`), the bounded search (`17b7169`) and
milestone 20 (`f035edd`). Save the executables as `.cache/before`,
`.cache/bounded` and `.cache/after`. Run the comparisons with the
milestone 20 scripts. The measurements used an Apple M1 Pro with
32 GiB RAM, one CPU thread and a solver tolerance of 1e-8.

```sh
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for build in before bounded; do
  uv run scripts/compare_miplib_root.py ".cache/$build" .cache/after \
    --nodes 1000000000 --iterations 100000000 --seconds 0.25 --repeat 5 \
    --names pg pg5_34
done
uv run scripts/check_block_prices.py .cache/after --proof
uv run scripts/check_block_prices.py .cache/after
uv run scripts/check_gate_bound.py
uv run scripts/compare_miplib.py .cache/after --seconds 5 --wall 15 --names pg pg5_34
uv run scripts/compare_miplib.py .cache/after --baseline .cache/before \
  --seconds 0.25 --wall 8 --names $(cat .cache/milp-11-names) > .cache/paired.tsv
python3 scripts/report_miplib.py .cache/paired.tsv --names $(cat .cache/milp-11-names)
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 2000 --seconds 10 --names \
  bppc4-08 cmflsp50-24-8-8 comp07-2idx germanrr mad mcsched milo-v12-6-r2-40-1 \
  neos-4738912-atrato neos-662469 neos-950242 neos-957323 neos8 opm2-z10-s4 \
  seymour seymour1 sing326 sing44 tbfp-network trento1 uccase9 unitcal_7
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 1000000000 --iterations 100000000 --seconds 0.25 --repeat 5 \
  --names mad neos-957323 bppc4-08 neos-950242
```
