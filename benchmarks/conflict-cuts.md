# Conflict learning, cardinality search and root cuts

The CPU comparison uses two release builds with `direct` on an Apple M1 Pro
on December 15, 2026. The baseline is `afc4907` and the new solver is
`03f96a3`. Both use one solver thread and tolerance `1e-8`. A second
single-threaded benchmark shared the host for most runs. Small differences
in timing or in outcomes near deadlines are inconclusive.

The [search changes](../docs/architecture.md#cardinality-rows-and-infeasible-subtrees)
include learning from infeasible LP relaxations, propagating signed
cardinality rows, and solving small all-cardinality models before the
first LP. The [root separator](../docs/architecture.md#root-cuts-and-primal-heuristics)
now tries flow covers alongside MIR. It tries implied bounds only when
both find nothing. In a preliminary 32-node run on `timtab1`, adding
implied bounds in every round lowered the minimization bound by about
20%. That motivated the more selective order.

## General MIPLIB regression

The [256-node comparison](results/branch-tree.tsv) uses the same 51
models as the [earlier cut experiments](refinement.md#general-milps).
Each call had two seconds and one million simplex iterations. Both
solvers reached the node limit on 48 models. At least one build timed
out on each of `30n20b8`, `csched007` and `rococoC10-001000`.
The following counts exclude those three pairs. A change must exceed
`1e-6 × max(1, |before|)` in absolute value.

- Bounds improved on four models and weakened on one. The remaining
  43 tied. On `n5-3`, the lower bound rose from 6,404.33 to 6,427.27.
  On `ran14x18-disj-8`, it fell from 3,463.82 to 3,462.77.
- Of the 30 pairs with feasible points, the new build improved two
  objectives, worsened four and tied 24. On `gmu-35-40`, the objective
  improved from −1,738,628.80 to −2,303,997.46. On `mad`, it worsened
  from 0.905 to 1.4108.
- Total simplex iterations fell 2.6%, from 293,929 to 286,190.
  The node budget counts LP solves. Propagation can close a child
  without charging an LP. The time budget also limits cut rounds.

At [250 ms on 178 models](results/branch-miplib.tsv), both builds proved
20 optima and had no audit failures. Checked feasible points went from
88 to 89. On 88 shared points, the new solver improved two objectives,
worsened seven and tied 79. Median process peak RSS rose from 19.28
to 20.12 MiB. These results show a tradeoff between proof progress
and finding good solutions early.

## Reproduction

Build each revision with
`mise exec -- cargo build --release --locked --features direct --bin jkopt`.
Save the executables separately and set `before` and `after` to their
paths. With the cached MIPLIB inputs, run the following from the
repository root.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
branch_models() {
    tail -n +2 "benchmarks/results/branch-$1.tsv" | cut -f1 | sort -u
}
uv run scripts/compare_miplib_root.py "$before" "$after" --nodes 256 \
  --iterations 1000000 --seconds 2 --names $(branch_models tree)
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --seconds 0.25 --wall 8 --names $(branch_models miplib)
python3 scripts/milp_stability.py "$after" --seeds 400
python3 scripts/compare_capacity.py "$before" "$after" --restricted --rounds 1
```
