# Proving two more MIPLIB optima on Apple M1 Pro

In the [previous comparison](partition.md#five-second-comparison-on-all-ten-models),
HiGHS alone found feasible points on `qap10` and `supportcase18`. Both
models informed development. The new code recognizes structure in the
constraints, variable domains and costs. It uses neither model names nor
reference values.

The [binary cover follow-up](milp-conflict.md) revisits the remaining
gap on `neos-820879`.

## Time to proof against HiGHS

The [ten-model run](results/milp-assignment-highs-m1-pro.tsv) and
[two more trials](results/milp-assignment-repeat-m1-pro.tsv) give three
runs per solver on each target. HiGHS 1.16.1 reached the five-second
limit without a proof on every run. Its best feasible costs were 482
and 51 respectively. jkopt proved both optima every time.

| Model | Optimum | Median jkopt solve | Solve speedup | Median jkopt wall | Wall speedup |
|---|---:|---:|---:|---:|---:|
| qap10 | 340 | 2.188 ms | >2,285× | 19.645 ms | >254× |
| supportcase18 | 48 | 0.482 ms | >10,372× | 23.399 ms | >213× |

These are **lower bounds** on speedups to proof. Each divides five
seconds by the corresponding unrounded median. Even the slowest jkopt
wall time in these trials was below 24 ms. Solver time excludes input
parsing. Wall time includes process startup, parsing and solution export
for jkopt. HiGHS ran through highspy in an existing Python process.
The comparison does not measure time to first feasible point for HiGHS.

## Independent checks

[The checker](../scripts/check_assignment.py) reads the pinned MPS inputs
through highspy and uses integer arithmetic to derive the two bounds.
It also checks every exported value, constraint and objective against
the original model. Both points had zero maximum violation.

- On `qap10`, the [solver](../docs/architecture.md#pair-linked-assignments)
  bounds partial permutations using subset dynamic programming. The
  checker identified the product columns from the linking equalities
  and evaluated **all 3,628,800 permutations**. The minimum was 340.
- On `supportcase18`, the [solver](../docs/architecture.md#unit-cost-bins)
  found a packing using 48 bins. The checker summed the capacity rows
  and compared coefficients with a weighted sum of the item equalities,
  including every bundled placement. This gives $7078 \le 150 z$ for
  any feasible objective $z$. Since $z$ is integral, $z \ge 48$.

## First feasible point against the previous build

In [five CLI runs per build](results/milp-assignment-trials-m1-pro.tsv),
`f6585a7` hit the five-second limit without a feasible point on both
models every time. The table gives medians for `7ae62e5`. First-point
speedup uses the same five-second lower bound. These runs omit solution
export. Both proofs took zero LP solves.

| Model | First point | First-point speedup | Proof | Wall | Peak RSS |
|---|---:|---:|---:|---:|---:|
| qap10 | 0.180 ms | >27,752× | 2.168 ms | 17.117 ms | 12.05 MiB |
| supportcase18 | 0.486 ms | >10,294× | 0.486 ms | 18.437 ms | 13.89 MiB |

## Coverage across the ten models

The single run on the [same ten inputs](partition.md#first-run-on-ten-additional-binary-models)
gave jkopt 7 proofs and 9 feasible points, versus 5 and 8 for HiGHS.
All nine jkopt points passed independent verification with zero maximum
violation. With a one-second shift and unproved cases charged five
seconds, geometric mean solver time to proof was 0.760 s for jkopt and
2.038 s for HiGHS, a **2.68×** ratio. This small development set cannot
establish a speedup across MIPLIB.

Three proofs remain open in this run. Neither solver found a point on
`neos-2328163-agri`. HiGHS finished with a smaller gap on `neos-820879`
(1.57% versus 4.06%). Only jkopt found a point on `eilC76-2`, with a
79.7% gap. HiGHS also proved `supportcase16` faster.

## Reproduction

Use one CPU thread on macOS 27.2.1. At each revision build with
`mise exec -- cargo build --locked --release --features direct,wgpu --bin jkopt`.
Save the binaries as `$before` and `$after`. The MILP paths ran on CPU.
Both solvers used a five-second limit and 1e-8 tolerances. The timed
jkopt runs also capped LP solves at 100,000.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
set -- supportcase16 supportcase14 mod010 neos-2328163-agri qap10 supportcase18 disctom neos-820879 neos-913984 eilC76-2
python3 scripts/fetch_stress.py --names "$@"
uv run scripts/check_assignment.py "$after"
uv run scripts/compare_roster.py "$after" --limit 5 --trials 1 --names "$@"
set -- qap10 supportcase18
uv run scripts/compare_roster.py "$after" --limit 5 --trials 2 --names "$@"
for binary in "$before" "$after"; do
  for trial in 1 2 3 4 5; do
    python3 scripts/run_stress.py stress --names "$@" --method milp \
      --seconds 5 --tolerance 1e-8 --nodes 100000 --binary "$binary"
  done
done
```
