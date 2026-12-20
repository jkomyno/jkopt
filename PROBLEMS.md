# Open problems

See [benchmarks](benchmarks/README.md) for run history and
[embedded examples](embedded/README.md) for working demos.

## Next three priorities

1. **Generalize [exact SOCP recovery](benchmarks/socp-certificates.md#exact-replay).**
   Recognize balance and scheduling structures without pinned column layouts
   and test unseen CBLIB instances. Keep verification on original rows.
2. **Test [MPC](benchmarks/robust-mpc.md) with noisy positions and unknown routes.**
   The new controller uses 100 ms of preview and finite differences.
   Bound estimator noise and measure extreme gust failures.
3. **Close the [larger fleet](benchmarks/fleet.md#root-repair) search gap.**
   Root schedules improved, but only 5/30 searches finished optimally on
   time under load. Isolate cut quality and node throughput on fresh seeds.

## MILP scorecard

- [ ] **Find feasible points earlier.** The [one-second study](benchmarks/choices.md)
  found points on 30 of 88 difficult development inputs and proved two
  results. All three gains came from one scheduling family. Test whether
  the repair generalizes to other mixed models on fresh inputs.
- [ ] **Improve incumbent quality and bounds.** On [72 compact models](benchmarks/choices.md#four-solvers-on-72-compact-models),
  Gurobi won 31 paired objective comparisons to jkopt's six and 35 bound
  comparisons to 11. HiGHS and SCIP each won 27 bound comparisons.
  Separate root relaxation quality from progress during search. Count
  failed solves and timeouts. The [60-model replay](benchmarks/holdout.md)
  now measures regressions because those models guided development.
- [ ] **Resolve the `supportcase26` audit discrepancy.** MIPLIB v38 gives
  1745.123813. The [independent checker](scripts/check_chain_schedule.py)
  gives about 1745.124182346033. Reconcile the input, reference solution
  and objective conventions. Keep the [rejected bound](benchmarks/milp-23.md#why-the-official-audit-fails)
  outside proof counts until the discrepancy is explained.

## Continuous solvers

- [ ] **Improve general SOCP coverage.** In the [0.5 s CBLIB audit](benchmarks/cross-solver-audit.md#second-order-cone-programs),
  jkopt passed 4 of 41 models, Clarabel 8 and ECOS 9 at `1e-6`.
  [Later results on nested losses](benchmarks/nested-socp.md) cover
  selected structures. Repeat the full audit and isolate the remaining
  scaling and convergence failures before choosing a new algorithm.
- [ ] **Reduce LP factorization cost.** Profile numerical factorization
  and Newton step counts on [dfl001](benchmarks/pareto.md#dfl001-factorization).
  Repeat the full Netlib comparison against HiGHS IPM. Use
  [reordered LPs](benchmarks/lp-balances.md#sensitivity-to-ordering) to
  check that speed and accuracy survive changes in row and column order.
- [ ] **Close the remaining QP gaps to PIQP.** PIQP won 28 of 121 shared
  timings in the [signed bound study](benchmarks/pareto.md#signed-bound-elimination).
  Recheck the losses after [local feasibility changes](benchmarks/structured-solves.md#accuracy-controls).
  Compare time, objective error and all three residuals on the same inputs.
- [ ] **Recover two missing LP reproducers.** The original reports of
  wrong optimal objectives lack replayable inputs. Retrieve the models
  or seeds and exact oracle outputs before diagnosing them. The separate
  [two-million-case audit](benchmarks/lean-certificates.md) cannot resolve
  those reports.

## Further experiments

- Compare moving-horizon state estimation with direct noisy measurements
  in the MPC loop. Measure tracking error and the time left for control.
- Tune controller weights with [differentiable QP layers](docs/research.md).
  Evaluate on held-out trajectories and check whether tuning increases
  constraint violations.
- Extend single-step guidance to a trajectory with velocity limits and
  obstacle clearance between samples. Check the entire path independently.

## Hardware-dependent work

Defer these until the relevant equipment or synthesis tools are available.

- Measure controller latency, jitter, stack usage and deadline misses on
  an MCU. Compare emitted Rust plans with fixed-point or C implementations
  using the same inputs and f64 reference solutions.
- Compare CUDA PDHG with cuPDLPx on large LPs and MIPLIB relaxations.
  Include transfers, setup, timeouts and independent accuracy checks.
- Synthesize an FPGA kernel for the MPC plan. Report clock, latency,
  resource use and error against f64. Label synthesis estimates separately
  from board measurements.
