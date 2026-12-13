# Milestones 5–11

## Milestone 5. Portable solver sessions

Reuse host residual and correction storage, retain both restart movement
reductions on the device and transfer a single candidate for the paired
steps. The original-unit convergence check remains on the host. The browser
exports `prepare`, `setObjective` and `run` for repeated solves.

[Repeated solves](../benchmarks/README.md#repeated-solves) covers three
sizes, native CPU, Metal, WASM with and without SIMD, and WebGPU. Verify
each update reaches the residual target. Measure initialization, preparation,
first solve and warm updates separately. Native peak RSS and WASM linear
memory have different scopes. The browser run cannot establish performance
on a hardware WebGPU adapter.

The current CubeK reduction API works along a tensor dimension. jkopt
needs indexed sparse gathers, variable-length row segments and interleaved
movement sums. The [CubeCL implementation](../src/pdlp/gpu.rs) keeps
those layouts and reuses the reduction roots directly. Reconsider CubeK
for a measured dense reduction bottleneck. This was a source comparison.

## Milestone 6. Single-device quadratic and cone iteration

Keep the scaled sparse Hessian on device, run independent Lorentz projections
in parallel and allow tight `f32` cone solves to finish with an `f64` CPU
correction. Repeated solves preserve the model and warm start.
The [CUDA test](../benchmarks/README.md#single-device-cuda-quadratics-and-cones)
and `mise exec -- cargo test --locked --features wgpu --test conic` check
the analytic optimum after cost changes. Multi-GPU partitioning is still
limited to LPs. General sparse QPs and cones use the Rust solver. PyTorch
exposes a narrower diagonal quadratic layer with its own device path.

## Milestone 7. Independent verification and competitive performance

Recheck the [complete Maros corpus](../benchmarks/README.md#full-automatic-qp-sweep)
and [all infeasibility witnesses](../benchmarks/README.md#independent-infeasibility-checks).
Compare [three matched rounds](../benchmarks/README.md#three-round-ipm-comparison)
with HiGHS IPM on both Netlib and generated LPs. Count only paired passes
for speedups and report coverage separately. A 20× speedup is demonstrated
on the structured families. The target remains open on general LPs.

## Milestone 8. Differentiable research workflows

`mise run check-python` builds and tests with PyTorch 2.15.0. The
[sensitivity experiment](research.md#learn-from-sensitivities) compares
a mixed derivative against finite differences and evaluates new inputs
after training. [Device checks](../benchmarks/README.md#higher-derivatives-and-replay)
cover eager higher derivatives, compiled first derivatives and CUDA Graph
replay of a frozen projection. On CPU, compiled forwards
with `backend="eager"` also support Hessian-vector products. Full solver
graph capture and double backward under AOTAutograd remain open.

## Milestone 9. Mixed-integer search and independent evaluation

[Root cuts and primal heuristics](architecture.md#root-cuts-and-primal-heuristics)
strengthen the relaxation and search for feasible points.
[Parallel branching probes](architecture.md#parallel-probes-and-packed-relaxations)
share the tree's time and iteration limits. The sparse batch API lets
researchers evaluate node relaxations on Metal or other PDHG devices.
The current tree still needs individual CPU checks for pruning.

The [MIPLIB comparison](../benchmarks/milp-9.md) separates the ten
development models from the full 240-model suite. All ten development
proofs and a general performance lead over HiGHS remain open.

## Milestone 10. Early feasible solutions across MILP families

Find and improve feasible points before solving the root LP. The
[sparse repair pass](architecture.md#sparse-repair) handles both
integer and continuous variables. Its move scores never certify a
bound. The [MIPLIB evaluation](../benchmarks/milp-10.md) compares
coverage, time to first point, final objectives and proofs separately
under a 250 ms CPU solve budget.

## Milestone 11. Stronger early bounds and better incumbents

Price constraints before the root LP finishes and revisit local exchanges
in different orders. For [fixed-charge networks](architecture.md#fixed-charge-networks),
use shared routes to construct points and separate combinatorial bounds
to check them. The [comparison on 178 MIPLIB inputs](../benchmarks/milp-11.md)
limits both builds to one iteration to isolate early progress, then
compares the new build against HiGHS at 250 ms.
