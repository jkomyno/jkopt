Archived from an untracked scratch note, `kfast/notes` (2026-12-18).

## Tall dense QPs at `c9a306e`

Automatic mode tries dual active-set projection on QPs with 1–64 variables,
at least eight rows per variable, at least half the columns present on
average (rounded up), and at most 1,048,576 constraint nonzeros. Five of
138 Maros–Mészáros models qualify. These five informed development.

Factoring the signed Hessian as LLᵀ turns the objective into squared
distance in the coordinates z = Lᵀx. An entering face needs one triangular
solve to transform its normal. A thin QR factorization separates motion
along the existing faces from changes to their prices. If a price reaches
zero first, that face leaves and the trial recomputes the direction.
Only the small working set needs transformed normals.

If the factorization fails, the trial can shift the diagonal by 1e-10
times the largest absolute Hessian entry. The solver checks every candidate
against the **original** problem. A rejected trial leaves the remaining
budget to the direct solver, including construction of its factor.
The QR and triangular factors use O(n²) space and the row scales use O(m).
This describes the trial workspace. Peak process memory was not measured.

### Seven rounds with a two-second limit

The [first run](../../../../benchmarks/results/pareto/maros-projection-focus.tsv) overlapped
the end of the Rust checks. The [repeat](../../../../benchmarks/results/pareto/maros-projection-repeat.tsv)
ran after the full sweep with those checks finished. The table gives
median milliseconds including setup. The first two columns are jkopt
on each run. All other columns use the repeat. Baseline is `47a6aab`.

| Model | First | Repeat | Baseline | Speedup over baseline | PIQP | Clarabel | OSQP | Gurobi |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| dualc1 | 0.0808 | 0.0820 | 1.7570 | 21.4× | 0.6479 | 1.3992 | 10.0622 | 1.3927 |
| dualc2 | 0.0629 | 0.0597 | 0.5932 | 9.9× | 0.5175 | 1.1204 | 2.4934 | 1.4116 |
| dualc5 | 0.0497 | 0.0505 | 0.4507 | 8.9× | 0.6716 | 1.3492 | 1.2398 | 1.2636 |
| dualc8 | 0.0621 | 0.0620 | 1.2772 | 20.6× | 1.3375 | 2.6551 | 1.9673 | 1.5815 |
| ksip | 0.3408 | 0.3300 | 447.6259 | 1356.3× | 5.4056 | 15.2108 | failed | 15.7940 |

Both runs gave jkopt the fastest verified median on all five.
OSQP reached its iteration limit on `ksip`. Each check requires a successful
status, time within budget and primal residual, dual residual and gap at
most 1e-6 from the independent checker. Reference objective error is
reported separately. On `ksip` it fell from 2.81e-6 to 1.24e-9.
In the repeat, jkopt beat PIQP on time and all three residual measures on
one model, `ksip`. The other four had tradeoffs.

### All 138 QPs, two rounds with a 0.5-second limit

The [full sweep](../../../../benchmarks/results/pareto/maros-projection-full.tsv) verified the
same 127 models on both jkopt builds in both rounds. On 122 of those,
the reported objectives and all three residual measures matched exactly.
The other five are the models above. A time win requires a lower median
where both solvers passed twice. Small differences can be noise.

| Peer | Verified | Both verified | jkopt faster | Peer faster |
| --- | ---: | ---: | ---: | ---: |
| Baseline | 127 | 127 | 83 | 44 |
| PIQP | 121 | 119 | 39 | 80 |
| Clarabel | 111 | 109 | 71 | 38 |
| OSQP | 51 | 51 | 39 | 12 |
| Gurobi | 30 | 30 | 27 | 3 |

Gurobi was faster on `qpcboei2`, `qrecipe` and `qshare2b`.
Its license excluded 102 models. The remaining six failed verification.
The runs used Python 3.14.6, PIQP 0.8.1, Clarabel 0.11.1, OSQP 1.1.3
and Gurobi 14.0.0 with one thread per solver. See the
[audit](../../../../benchmarks/cross-solver-audit.md) for timer boundaries.

### Reproduce the comparison

Use the [audit setup](../../../../benchmarks/cross-solver-audit.md) and a checkout of `c9a306e`
with the same benchmark cache. Build the baseline in a separate worktree.
Use the report commands from a checkout containing the archived runs.

```sh
saved=$(mktemp -d)
git worktree add --detach "$saved/base" 47a6aab
(cd "$saved/base" && PYTHONPATH=scripts python3 -B -c 'from pathlib import Path
import bench_binary
bench_binary.build(Path(".."), "maros", ["direct"])')
git worktree remove "$saved/base"
compare_maros_qp() {
  uv run --with gurobipy==14.0.0 scripts/compare_maros.py --baseline "$saved/maros" \
    --solvers jkopt piqp clarabel osqp gurobi "$@"
}
compare_maros_qp --rounds 7 --time-limit 2 --only ksip dualc1 dualc2 dualc5 dualc8
compare_maros_qp --rounds 2 --time-limit 0.5
compare_maros_qp --rounds 7 --time-limit 2 --only ksip dualc1 dualc2 dualc5 dualc8
python3 -B scripts/pareto_report.py --suite maros-projection-full --suite maros-projection-repeat
python3 -B scripts/pareto_report.py --quality --suite maros-projection-full --suite maros-projection-repeat
```
