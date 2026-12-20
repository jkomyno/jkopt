# Exact and split quadratic steps for PDHG

This page measures two changes to the PDHG path for convex QPs without
cones, both from cuPDQPx (Lu, Peng and Yang, arXiv:2610.38706), and one
rejected alternative from PDHCG-II (Li et al., arXiv:2602.23967).

Before these changes every QP went through the centered Condat-Vu step:
the primal step linearized Q, the primal step size was capped at
`τ ≤ 0.5/‖Q‖` (row sum bound), `η = 0.8/‖A‖` used the row and column
sum bound, and the Halpern step was anchored without reflection.

## What changed

**Diagonal Q** (`src/pdlp/engine.rs`). When the scaled Hessian has no
off-diagonal entry and no negative diagonal entry, the LP engine takes
the exact proximal step
`x⁺ = Π_X((x + τ(Aᵀy − c)) / (1 + τq))`, written for the centered
correction. The step is the PDHG step of `½xᵀDiag(q)x + cᵀx + ι_X`,
so it keeps the LP metric and step rule `τσ‖A‖² < 1`, drops the
curvature cap and takes the reflected Halpern step. A zero diagonal
entry is an ordinary LP column.

**Nondiagonal Q** (`src/pdlp/split.rs`). The auxiliary-variable
splitting of eq. 10a-c:

```text
x⁺ = Π_X(x − τ(c + Qw − Aᵀy))
w⁺ = (w + β(2x⁺ − x)) / (1 + β)
y⁺ = the box dual step at 2x⁺ − x
```

with `τ = η/ω`, `σ = ηω/δ`, `β = ηδω` and
`η = 0.99/√‖δQ + δ⁻¹AᵀA‖₂`. `Qw` is kept with `w` and updated from
`Q(2x⁺ − x)`, so a step costs one product with each of `A`, `Aᵀ`
and `Q`, as the linearized step did. The auxiliary variable keeps its
own center as an offset from the primal one, so a restart anchors
Halpern at the full candidate `T(z) = (x, w, y)` (eq. 18), and the
reflection covers `w` too. Restarts measure `‖T(z) − z‖_P` with all
five terms of the split metric. At each restart `δ` moves by eq. 31
(`γ_δ = 0.1`, `κ_δ = 1.2`), then `ω` is updated at the new `δ` with
the dual drift `√(‖Δw‖²_Q/δ + δ‖Δy‖²)` of eq. 29, then `η` is
re-estimated.

Cones, GPUs and grids keep the linearized step. `--method auto` sends
QPs to the direct backend, so its results do not move (measured below).

### Deviations from the paper and why

| Item | Paper | Here | Reason |
|---|---|---|---|
| Scaling | Ruiz and L2 passes include Q, Pock-Chambolle on A | jkopt's scaling of A only, unchanged | keep the diff to the step; open decision |
| Initial ω | eq. 27 and eq. 37 | jkopt's `ω₀ = 1` | same controller as LP |
| ω update | proportional only, `K_P` 0.5 or 1 | jkopt's PID (P 0.99, I 0.01) | task default; proportional-only was not measured |
| Diagonal suspension rule (θ_b, N_b) | (0.9, 3) | not implemented | not needed for the step to be valid; open decision |
| Restart constants | (0.2, 0.5, 0.2), checks every 100 | jkopt's (0.2, 0.5, 0.36) and check schedule | same controller as LP |
| `‖A‖` for the diagonal step | power iteration | at most 200 passes, else the row and column sum bound; `η = 0.998/‖A‖` | 5000 passes cost 3.2 s of setup on cont-300 (measured) |
| `δ₀` search | golden section, tolerance unstated | 12 evaluations on `log δ` in `[δc/2, 2δc]`, `δc = ‖A‖/√‖Q‖` | `λ(δ) ≥ max(δ‖Q‖, ‖A‖²/δ)` and `λ(δ) ≤ δ‖Q‖ + ‖A‖²/δ` put the minimum in that range; `λ` is convex in `δ` |
| Norm estimates | unstated | search and updates: at most 100 warm-started passes; first step: at most 1000; `‖A‖`, `‖Q‖`: 100-pass estimates | the step norm falls back to a proven upper bound when a power iteration does not settle |
| Norm after a `δ` update | "one power method" | warm-started power iteration, else `min(max(r, 1/r)·λ_old, δ‖Q‖₁ + ‖A‖²_bound/δ)` with `r = δ_new/δ_old` | both fallbacks are upper bounds |
| Negligible movement for the `δ` update | unstated | skip when `‖Δw‖_Q` or `‖Δy‖` is at most `1e-8 ‖Δx‖` | |
| Fused `[A; Q]` product | yes | separate products, plus one `Q` product per restart for the offset | CPU, one thread |
| Termination and bound multipliers | `r` from `Qw` | jkopt's unchanged KKT check on `(x, y)` with `Qx` | stopping tests unchanged |

## Benchmarks

Setup, measured on an Apple M1 Pro (10 cores) shared with other work;
load averages were 15 to 25 during the runs, so times are noisy and
iteration counts are the stable signal.

- Inputs: all 138 Maros-Meszaros QPs in `benchmarks/maros.tsv`, 55 with
  a diagonal Hessian and 83 without, as read from the QPS Hessian
  section.
- Builds: `cargo bench --locked --bench maros --no-run --features direct,threads`
  at `c6b78cf` (base) and at `78c3985` (new), the same harness
  `compare_maros.py` builds. The new build's code is that of `e0df3ba`;
  later commits change only `src/nlp.rs` and documentation.
- Each solve is a fresh process with one instance, one thread, `--method pdhg`
  unless stated, a 10 s solve limit and at most 4 solves at once. Ten
  seconds matches the default of `scripts/compare_maros.py` and leaves
  the full sweep at about ten minutes per tolerance.
- **Verified** means status Optimal, setup plus solve time within 10 s,
  and primal, dual and gap at most the tolerance in the independent
  HiGHS-based KKT check of `scripts/verify_maros.py`.
- SGM10 is the shifted geometric mean of setup plus solve time, 10 s
  shift, with 10 s for an unverified instance.

Reproduce from the repository root after building both executables:

```sh
uv run --script scripts/compare_qp_splitting.py base=BASE_BENCH new=NEW_BENCH --tolerance 1e-4
uv run --script scripts/compare_qp_splitting.py base=BASE_BENCH new=NEW_BENCH --tolerance 1e-6
uv run --script scripts/compare_qp_splitting.py base=BASE_BENCH new=NEW_BENCH --tolerance 1e-6 --method auto
uv run --script scripts/compare_qp_splitting.py base=BASE_BENCH new=NEW_BENCH --tolerance 1e-4 --rounds 3 --only NAMES...
```

Results: [1e-4](results/qp-splitting-final-1e-4.tsv),
[1e-6](results/qp-splitting-final-1e-6.tsv),
[auto at 1e-6](results/qp-splitting-auto-1e-6.tsv),
repeats at [1e-4](results/qp-splitting-repeat-1e-4.tsv) and
[1e-6](results/qp-splitting-repeat-1e-6.tsv).

### PDHG, all 138 instances (measured)

| Tolerance | Subset | Base verified | New verified | Base SGM10 | New SGM10 |
|---|---|---|---|---|---|
| 1e-4 | diagonal (55) | 27 | 29 | 4.58 s | 4.21 s |
| 1e-4 | nondiagonal (83) | 64 | 82 | 2.79 s | 0.43 s |
| 1e-4 | all (138) | 91 | 111 | 3.47 s | 1.79 s |
| 1e-6 | diagonal (55) | 23 | 26 | 5.27 s | 4.75 s |
| 1e-6 | nondiagonal (83) | 50 | 80 | 3.75 s | 0.74 s |
| 1e-6 | all (138) | 73 | 106 | 4.34 s | 2.19 s |

No instance verified by the base build failed in the new one at either
tolerance. Every status the new build reported as Optimal passed the
independent check.

On the instances both builds verified (measured):

| Tolerance | Subset | Common | New >20% faster | New >25% slower | Base SGM10 | New SGM10 | Base iterations (geometric mean) | New iterations |
|---|---|---|---|---|---|---|---|---|
| 1e-4 | diagonal | 27 | 24 | 0 | 0.505 s | 0.145 s | 3349 | 744 |
| 1e-4 | nondiagonal | 64 | 54 | 7 | 1.196 s | 0.187 s | 17201 | 1182 |
| 1e-6 | diagonal | 23 | 20 | 1 | 0.496 s | 0.316 s | 3284 | 975 |
| 1e-6 | nondiagonal | 50 | 41 | 4 | 0.742 s | 0.160 s | 12436 | 1121 |

### Changed outcomes, three more rounds (measured)

The repeat runs rotate the order of the two builds per instance and round.
All 20 instances gained at 1e-4 and all 33 gained at 1e-6 verified in
3 of 3 new rounds with the same iteration count each round. The base
build verified none of them in any round, except `cvxqp2_l` at 1e-6,
which it verified in 2 of 3 rounds at 9.7 to 9.8 s (new: 0.35 to 0.37 s).

Gained at 1e-4: cont-050, powell20 (diagonal); q25fv47, qbandm,
qbeaconf, qbore3d, qbrandy, qcapri, qe226, qfffff80, qgrow15, qgrow22,
qgrow7, qpilotno, qscfxm2, qscfxm3, qscrs8, qseba, qshare1b, qsierra.

Gained at 1e-6: cont-050, qpcboei1, qpcstair (diagonal); cvxqp1_l,
cvxqp2_l, cvxqp3_l, gouldqp2, hs268, s268, qbandm, qbeaconf, qbore3d,
qbrandy, qe226, qfffff80, qforplan, qgfrdxpn, qgrow15, qgrow22, qgrow7,
qpilotno, qscagr25, qscagr7, qscfxm1, qscfxm2, qscfxm3, qscrs8, qseba,
qshare1b, qshare2b, qshell, qsierra, qstair.

### Regressions (measured)

- `qpcboei2` (diagonal) at 1e-6: 236,252 to 1,063,566 iterations,
  0.64 to 0.67 s to 2.62 to 2.77 s over three rounds. At 1e-4 the same
  instance went from 199,608 to 5,061 iterations. The diagonal step has
  no curvature cap and no suspension rule; which of the two matters here
  is not measured.
- Setup: the nondiagonal path's norm estimates and golden-section
  search take up to 0.22 s (`exdata`) and 0.10 to 0.17 s on the
  `cvxqp*_l` instances. On small instances a few hundredths of a second
  of setup outweighs the iteration savings (for example `mosarqp1`
  0.026 to 0.046 s, `laser` and `gouldqp3`). The diagonal path's `‖A‖`
  estimate takes up to 0.29 s (`cont-300`). All of it counts in the
  times above.
- `liswet4` (diagonal) at 1e-4 in an earlier run of `2081541` returned
  Optimal after 9.84 s of solve time plus 0.26 s of setup, so it counted
  as unverified. Commit `e0df3ba` cut that setup to 0.02 s, but in the
  final run the solve hit the time limit, so the instance is near the
  limit either way.
- SQP (`src/nlp.rs`, without the `direct` feature): the pendulum test of
  `tests/nlp.rs` failed its line search at outer KKT error 3.5e-6. The
  split step met the 1e-9 subproblem tolerance in about 1,000 to 2,000
  iterations where the linearized step took 40,000 to 80,000, but its
  linearized row violation, about 1e-11 against 5e-13, outweighed the
  step's model decrease of 4e-11 in the penalty slope. Commit `744b5ac`
  tightens the subproblem tolerance from a thousandth to a ten-thousandth
  of the outer one (1e-10 by default). The test then passes in 0.25 s,
  against 4.6 s for the linearized step at the old tolerance (measured,
  debug build). With `direct` the subproblems go to the direct backend,
  which now also gets the tighter tolerance; its tests pass.
- Still unsolved within 10 s by the new build: the large diagonal
  families (boyd, cont-1xx to cont-300, liswet, stadat, ubh1, yao, dtoc3,
  ksip, huestis, hues-mod) and `exdata`; at 1e-6 also powell20,
  q25fv47 and qcapri.

### Default method (measured)

With `--method auto` at 1e-6 both builds verified the same 136 of 138
instances with SGM10 0.251 s, and every instance had the same iteration
count in both builds except `boyd2` and `cont-201`, which hit the time
limit in both. Auto sends these QPs to the direct backend
(`src/pdlp/auto.rs`, inferred from the code and the unchanged counts),
so the default path does not move.

Keep automatic selection unchanged. Of the 138 QPs in [`maros.tsv`](maros.tsv),
31 have at least 10,000 columns. In the `new` rows of the
[auto](results/qp-splitting-auto-1e-6.tsv) and
[PDHG](results/qp-splitting-final-1e-6.tsv) runs, auto verified 29 of
those and PDHG verified seven. PDHG recovered neither
auto timeout. On the three large nondiagonal QPs, both verified all
three and PDHG was faster on two. Test any narrower routing rule on
unseen models and charge failed attempts against the same 10 s budget.

Keep the tighter SQP subproblem tolerance from `744b5ac`. It restores
the [pendulum line search](#regressions-measured) while preserving the
descent test. Revisit the line search if an accurate subproblem step
still fails that test.

## PDHCG-II as an alternative for nondiagonal Q (measured, rejected)

Commit `15c58ef` added an inexact proximal primal step behind the
internal `JKOPT_QP_PRIMAL=pdhcg` switch, and `78c3985` removed it. The
paper's code repository was empty, so these choices are ours:

- Subproblem `argmin_{x∈X} ½xᵀQx + gᵀx + ‖x − x_k‖²/(2τ)` by projected
  gradient with BB1 steps, clamped to `[1/(1/τ + ‖Q‖₁), τ]`, warm started
  at `x_k`, at least one and at most 100 inner steps. No CG branch for
  unbounded variables.
- Stationarity is `‖(z − Π_X(z − τ∇φ(z)))/τ‖₂`; the tolerance follows
  eq. 10 with `γ = 5e-4`, `ε_min = 1e-9`, `ε₀ = ∞`, `ω = √(σ/τ)`, and is
  not reset at restarts.
- LP step rule `η = 0.998/‖A‖`, LP restart metric, jkopt's PID weight
  and restarts.

Same build (`15c58ef`), the 83 nondiagonal instances, one round:

| Tolerance | Split verified | PDHCG verified | Split SGM10 | PDHCG SGM10 |
|---|---|---|---|---|
| 1e-4 | 82 | 67 | 0.43 s | 2.12 s |
| 1e-6 | 80 | 59 | 0.76 s | 3.06 s |

Results: [1e-4](results/qp-splitting-pdhcg-1e-4.tsv) and
[1e-6](results/qp-splitting-pdhcg-1e-6.tsv). The inner solve took about
21 products with Q per outer step on `cvxqp2_m` and about 3 on
`qship04s` and `values` (measured with `JKOPT_QP_REPORT=1`). The
split step needs one.

## Open decisions

- Include Q in the Ruiz and L2 scaling passes, as cuPDQPx does.
- Test the paper's proportional-only ω rule and its ω₀ against the PID.
- The diagonal suspension rule, and the `qpcboei2` regression at 1e-6.
- A cheaper `δ₀` search for small instances, where setup dominates.
