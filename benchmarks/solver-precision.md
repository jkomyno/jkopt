# Solver accuracy and performance review

The baseline is `1c711f9`. This review prioritizes false answers, then
missed certificates and unnecessary search. All ten findings have code
changes and regression checks. None establishes a general 100× speedup.

## Ten findings

| Rank | Weakness | Change and evidence |
| --- | --- | --- |
| 1 | A feasible starting point could hide a profitable direction. | [Recheck initial LP prices](../src/pdlp/mod.rs#L378) and [reprice the slack basis](../src/pdlp/simplex.rs#L2234). The tests cover unbounded rays before and after a translation, and a tiny row side that forces a nonzero cost. |
| 2 | Duplicate entries could cancel a constraint or overflow silently. | [Accumulate sparse entries with compensation](../src/sparse.rs#L99) and reject nonfinite merged values. The sum of `1e16, 1, -1e16` retains the unit coefficient. |
| 3 | Repeated MPS costs could change the objective. | [Accumulate by column](../src/mps.rs#L595). A binary model with a lost cost now returns −1 instead of zero. |
| 4 | Rounding in matrix products could hide infeasibility or change a quadratic cost. | [Compensate activities, transpose prices and Hessian products](../src/pdlp/kkt.rs#L75), including points projected into their boxes. For a fixed vector with cancelling coordinates the row miss is 1 and the quadratic cost is 0.5. |
| 5 | A large unrelated cost diluted a violation on an open variable. Squared norms could overflow. | [Check prices per column](../src/pdlp/kkt.rs#L265), [rescale overflowing norms](../src/pdlp/scaling.rs#L321) and [repair LP prices](../src/pdlp/boost.rs#L241) only when the full residuals and absolute gap terms pass. The large fixed cost regression preserves a local dual miss of 0.5. |
| 6 | A tiny limiting coefficient could be mistaken for an open direction. | [Keep small pivots when no finite box step exists](../src/pdlp/simplex.rs#L1718). The bounded LP reaches −100000. |
| 7 | Small gradients could hide large diagonal QP improvements or flat rays. | [Solve the box directly](../src/pdlp/auto.rs#L687) and [verify improving directions](../src/pdlp/certificate.rs#L79) against original rows, bounds and zero curvature. Tests reject a curved direction and a blocked ray. |
| 8 | Independent weighted rows used a general iterative solver. | [Price each row separately](../src/pdlp/auto/separable.rs#L116) using jump and slope changes. Recover a fractional coordinate from the active side. The tests cover edits, mixed linear and quadratic costs, and cancellation near a large bound. |
| 9 | Fractional costs and a component count cutoff forced branch and bound. | [Scale costs and offset together](../src/pdlp/milp/blocks.rs#L119) by an exact power of two within the integer limits. Keep the variable and enumeration budgets. The 256-block case closes without a search tree. |
| 10 | Indicators with implicit finite bounds could be rejected. | [Infer missing endpoints from unconditional constraints](../src/pdlp/milp/indicator.rs#L141). Both switch states remain valid. Unresolved bounds still fail explicitly. |

The [CLI](../src/main.rs#L158) prints 17 significant digits for dual estimates,
residuals, gaps and violations. These digits preserve binary64 values through
decimal conversion. They do not measure the mathematical accuracy of a solution.

## Matched release runs

Both builds used `direct,threads` on an Apple M5 Pro, one CPU solver thread,
binary64 and tolerance `1e-8`. Each table reports medians of five rounds with
alternating order. The host was shared. Small timing differences fall within
run-to-run variation.

### Independent blocks

The [runner](../scripts/check_independent_blocks.py) validates every exported
coordinate and recomputes the objective. It uses sorted linear allocation,
bisection for quadratic prices and enumeration of all 64 choices per binary
block. Each solve has a one-second limit. Process time includes startup,
parsing and point export. Model generation and verification are untimed.

| Model | Verified before → after | Solve ms before → after | Process ms before → after |
| --- | --- | --- | --- |
| Weighted LP, 1,000 rows, 8,000 variables | 5 → 5 | 6.496 → 0.239 | 13.18 → 6.86 |
| Diagonal QP, same dimensions | 0 → 5 | 16.459 → 0.379 | 25.46 → 8.07 |
| 256 binary blocks, 1,536 variables | 5 → 5 | 85.659 → 0.343 | 90.41 → 5.06 |
| 512 binary blocks, 3,072 variables | 0 → 5 | Time limit → 0.670 | 1007.4 → 7.22 |

The LP took one iteration instead of 5,096, a 27× solve-time gain.
Process time had one 69.5 ms outlier. The QP relative objective error fell
from `1.27e-8` to `2.04e-16`. The old QP reported optimality under its own
stopping rule. It missed the independent objective threshold on every run.

The 256-block MILP improved **249.5× in solve time and 17.9× end to end**.
Solve times ranged from 80.75 to 86.88 ms before and 0.322 to 0.558 ms after.
A separate search trace attributed 73 ms to 45 cut rounds and 20 ms to 46
tree LPs. The revised solver enumerates small components in presolve and
needs neither. The 512-block baseline timed out in every round. Neither
the QP nor the 512-block MILP contributes a speedup ratio.

### Netlib

The [comparison](../scripts/compare_netlib.py) checks primal and dual
feasibility, gap and relative reference objective error at `1e-8`. On the
40 tier 1 LPs with at most 2,000 rows and columns, each run had a two-second
limit. All four solvers passed the same 38 cases in all rounds. Timings
sum those 38 per round. Residuals are the median across those cases of the
median per-run maximum of the three feasibility and gap measures.

| Solver | Passed per round | Total ms, median (range) | Median residual |
| --- | --- | --- | --- |
| jkopt `1c711f9` | 40/40 | 31.14 (30.12–33.64) | 7.80e-15 |
| jkopt revised | 40/40 | 32.32 (29.60–33.03) | 7.45e-15 |
| Gurobi 14.0.0 | 38/40 | 53.74 (51.48–57.71) | 1.04e-15 |
| HiGHS 1.16.1 | 38/40 | 72.77 (70.95–79.18) | 1.98e-15 |

Both competitors reported optimality on `grow15` and `grow22`, where the
common primal test exceeded tolerance. Their median residuals on common
passes were smaller. The jkopt timer includes solver construction after
parsing. The other timers measure optimization on loaded models. These
data do not establish an overall speed or accuracy lead.

The first precision changes reduced the two-second Netlib result from
91 to 89 passes. The [follow-up](solver-gaps.md#continuous-results)
recovered both cases in the integrated run.
One further round with ten seconds per model gave 91 and 90 passes.
Two cases explain the difference.

- `dfl001` timed out after the stricter column checks. A separate ten-second
  rerun took 0.94 s before and 1.81 s after. Relative objective error fell
  from `1.13e-9` to `3.72e-14`. Price repair avoided a full simplex restart.
- `greenbea` has large cancelling terms. Ordinary accumulation yielded
  `4.38e-9` before and `1.47e-8` after. Recomputing the global primal residual
  with exact rational products and sums of the exported binary64 values
  gave `1.47e-8` before and `6.98e-9` after. The reported pass counts retain
  the ordinary checker. The rational calculation covers primal feasibility
  only.

## Replay

Build each revision separately. Save the two executable paths named
`jkopt` and `netlib` from Cargo's JSON output before building the other
revision. Use the resulting four saved binaries below. The checker needs
Python 3.12 or later and the Gurobi comparison requires a valid license.

```sh
mise exec -- cargo build --locked --release --features direct,threads \
  --bin jkopt --bench netlib --message-format=json
mise exec -- uv run --no-project --python 3.12 scripts/check_independent_blocks.py \
  "$BEFORE_CLI" "$AFTER_CLI"
mise exec -- uv run --no-project --python 3.12 scripts/check_small_lp.py \
  "$AFTER_CLI" --method auto --point --seeds 1000
mise exec -- uv run scripts/fetch_benchmarks.py --tier 2
mise exec -- uv run --no-project --with highspy==1.16.1 --with gurobipy==14.0.0 \
  --with numpy python -B scripts/compare_netlib.py --solvers before auto highs gurobi \
  --before-binary "$BEFORE_NETLIB" --auto-binary "$AFTER_NETLIB" \
  --tier 1 --max-dimension 2000 --time-limit 2 --rounds 5 --tolerance 1e-8
```

For the 91-case comparison, use `--solvers before auto`, omit the dimension
filter, set `--tier 2 --rounds 1` and run each time limit separately.
Both builds also passed all 1,000 small LPs with rational reference optima
and exported-point checks.
