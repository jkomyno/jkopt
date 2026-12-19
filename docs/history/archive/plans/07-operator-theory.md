Archived from the untracked design notes, `07-operator-theory.md` (2026-12-11).

# Operator theory: what it offers jkopt

Written 2026-12-11. Restarted reflected Halpern PDHG is already a
fixed-point method: one PDHG step `T` is a proximal-point step on the
monotone KKT operator in the metric `M = [[I/τ, Aᵀ], [A, I/σ]]`, the
engine runs Halpern iteration on `2T − I`, and restarts are driven by
`‖T(z) − z‖_M`. The notes below are the parts of that theory that change a
decision in milestones 3 and 4. Markers follow `README.md`.

## Done: nonexpansiveness as a test oracle

`one_step_is_firmly_nonexpansive_in_the_pdhg_metric` in
`src/pdlp/engine.rs` checks
`‖Tu − Tv‖² + ‖(I − T)u − (I − T)v‖² ≤ ‖u − v‖²` in `M` on 200 random
pairs, using the engine as the solver drives it: recenter at a point, take
one step, read the candidate.

- **Measured.** It fails when either step has its sign flipped, when the
  primal extrapolation `2x̂ − x` is dropped, or when the cross term of `M`
  has the wrong sign. That last one is the sign `fixed_point_error` uses.
- **Measured.** It passes with `τσ‖A‖² > 1`. The inequality is algebraic;
  the step condition only makes `M` positive definite, and random pairs
  rarely find its negative directions. It also passes a projection onto a
  wrong convex set, because every projection is firmly nonexpansive.
- **Next.** Run the same check on `GpuEngine` in `f32` with a tolerance at
  rounding level, and on every cone projection added in milestone 3.

## Milestone 3

**QP is a forward-backward step, and the reflection must shrink.** The
natural QP step is Condat–Vũ: a gradient step on `½xᵀQx` inside the
existing primal projection, with `1/τ − σ‖A‖² ≥ ‖Q‖/2`. The resulting `T`
is `α`-averaged with `α > ½`, not firmly nonexpansive, so `2T − I` is
expansive. Reflect by `1/α` or less instead of 2. **Inferred** from the
Condat and Vũ convergence analyses. Estimate `‖Q‖` with the existing power
iteration. Extend the test above to check averagedness with the derived
`α`.

**A cone is a projection, and projections may be inexact.** A cone block
replaces the dual clamp by a projection, which is the resolvent of the cone's
normal cone, so the guarantees carry over unchanged. Moreau's decomposition
gives the dual cone's projection from the primal one. The second-order cone
has a closed form; the exponential cone needs a one-dimensional Newton root
find (Friberg 2021). Inexact Halpern iteration still converges when the
errors shrink faster than the anchor weight, so a projection tolerance that
tightens at each restart is enough. **Inferred.**

## Milestone 4

**Infeasibility from the minimal displacement vector.** When the problem is
infeasible or unbounded, `T` has no fixed point, and for averaged
iterations `z_k − T(z_k)` converges to the minimal displacement vector
`v` (Pazy 1971; Baillon, Bruck and Reich 1978). The primal and dual parts
of `v` are the unboundedness and Farkas rays; PDLP's detection is built on
this (Applegate et al.). **Open.** Park and Ryu (2023) study anchored
iterations in this setting; confirm what holds for restarted Halpern before
building on it. Two parts of the current design help:

- The difference between successive `f64` restart centers is a ready
  estimate of `v`, with no extra device work.
- A candidate certificate can be checked exactly in `f64` beside
  `kkt::evaluate`, so a wrong "infeasible" is as impossible as a wrong
  `Optimal`.

**The active-set step boost is a semismooth Newton step.** For an LP,
`F(z) = z − T(z)` is piecewise affine. Once the active set stops changing,
one Newton step on the reduced KKT system lands on the solution. Factor it
with the milestone 3 `faer` LDLᵀ, verify the result on the host, and
discard it if it fails. Targets: `fit2d`, `pilot`, `greenbea`,
`greenbeb`, and `1e-8` on the GPU. **Guess** that identification is fast
enough on those instances; measure the active-set churn per restart first.

**Restart when the error reaches the rounding floor.** Inexact fixed-point
theory (Combettes) is why recentering works: rounding in the correction
shrinks with the correction. It also gives a rule. When the fixed-point error
comes within a small factor of `ε · ‖A‖ · ‖correction‖` in the working
precision, further steps iterate on noise, so restart to refine. This bears
on risks 6b and 14. **Guess** that it changes any Netlib count; measure on
`f32` at `1e-8`.

## Keep

- Change the primal weight only at a restart. It changes `M`, and a change
  mid-epoch voids the Halpern guarantee. The code does this today.

## Not pursuing

- **Anderson acceleration.** It needs `m` extra vectors and per-step dot
  products, which breaks one synchronization per batch on a GPU, and its
  interaction with Halpern restarts is unproven.
- **Ishikawa, multistep and implicit Mann variants, metric-space and
  modular-space fixed-point theory, set-valued selection theorems.** Halpern
  already has the optimal `O(1/k)` rate for nonexpansive maps (Lieder), and
  none of these changes a kernel. This includes *Fixed Point Theory,
  Variational Analysis, and Optimization* (Al-Mezel, Al-Solamy, Ansari, CRC
  2014), whose contents were checked against this list.
