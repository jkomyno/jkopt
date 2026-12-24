# Milestones 5–37

## Milestone 5. Portable solver sessions

Reuse host residual and correction storage, retain both restart movement
reductions on the device and transfer a single candidate for the paired
steps. The original-unit convergence check remains on the host. The browser
exports `prepare`, `setObjective` and `run` for repeated solves.

[Repeated solves](../benchmarks/devices.md#repeated-solves) covers three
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
The [CUDA test](../benchmarks/devices.md#single-device-cuda-quadratics-and-cones)
and `mise exec -- cargo test --locked --features wgpu --test conic` check
the analytic optimum after cost changes. Multi-GPU partitioning is still
limited to LPs. General sparse QPs and cones use the Rust solver. PyTorch
exposes a narrower diagonal quadratic layer with its own device path.

## Milestone 7. Independent verification and competitive performance

Recheck the [complete Maros corpus](../benchmarks/maros.md#full-automatic-qp-sweep)
and [all infeasibility witnesses](../benchmarks/netlib.md#independent-infeasibility-checks).
Compare [three matched rounds](../benchmarks/netlib.md#three-round-ipm-comparison)
with HiGHS IPM on both Netlib and generated LPs. Count only paired passes
for speedups and report coverage separately. A 20× speedup is demonstrated
on the structured families. The target remains open on general LPs.

## Milestone 8. Differentiable research workflows

`mise run check-python` builds and tests with PyTorch 2.15.0. The
[sensitivity experiment](research.md#learn-from-sensitivities) compares
a mixed derivative against finite differences and evaluates new inputs
after training. [Device checks](../benchmarks/layers.md#higher-derivatives-and-replay)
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

## Milestone 12. Close gaps at the root and reuse branch probes

Check the prices of interrupted relaxations and round eligible
[objective bounds](architecture.md#early-row-prices) to the next
multiple of the cost GCD. Use [verified probes](architecture.md#parallel-probes-and-packed-relaxations)
to bound a split or force a child. For wide LPs, price sparse rows and
restore parent bases when the search returns to a sibling. The
[measurements](../benchmarks/milp-12.md) separate these changes from
a direct proof for [precedence constraints with a quota](architecture.md#precedence-constraints-with-a-quota).

## Milestone 13. Improve root bounds and wide simplex pricing

[Combine overlapping rows](architecture.md#early-row-prices) into
a dual direction and check the resulting bound. Track touched columns
with reusable bits on wide LPs. The [measurements](../benchmarks/milp-13.md)
separate early MILP bounds from fixed-work simplex time.

## Milestone 14. Improve integer solutions at the root

[Repair paired moves](architecture.md#sparse-repair) that can share
a setup cost. If early construction fails, try the rounded root LP
once. The [comparison](../benchmarks/milp-14.md) measures costs
and coverage before and after the first relaxation.

## Milestone 15. Reduce root LP cost and recover from numerical stops

Reuse sparse row indices and order dual breakpoints only as needed.
[Exactly-one alternatives](architecture.md#exactly-one-alternatives)
can supply an incumbent before simplex. Check noisy infeasibility
rays and recovered node bounds against the original acceptance tests.
The [comparison](../benchmarks/milp-15.md) covers fixed root work,
standalone relaxations and time to a verified proof on 178 models.

## Milestone 16. Prove bounds with less search

[Matching lower bounds](architecture.md#matching-lower-bounds)
can close a binary assignment model before the first LP. The general
search reuses direction-specific bounds from [branch probes](architecture.md#parallel-probes-and-packed-relaxations)
and checks whether the next attainable objective value closes a node.
See the [benchmark comparison](../benchmarks/milp-16.md) and
[independent proof replay](../scripts/check_matching_proof.py).

## Milestone 17. Automatic decomposition and schedule cuts

Count maximal patterns for [interchangeable bins](architecture.md#interchangeable-knapsacks).
For [coupled paths](architecture.md#coupled-production-paths), price
each path independently and add schedule inequalities to a shared LP.
The [comparison](../benchmarks/milp-17.md) measures proof times and
includes an [independent bound replay](../scripts/check_decomposition.py).

## Milestone 18. Linked integer blocks

Discover [independent blocks](architecture.md#linked-integer-blocks)
by removing up to three wide constraints. Combine feasible local plans
by dynamic programming and check the reconstructed point in original
units. The [benchmark report](../benchmarks/milp-18.md) separates
the generated workloads from the MIPLIB regression comparison.

## Milestone 19. Mixed-integer block pricing

[Price shared resources](architecture.md#mixed-integer-block-pricing)
across binary switches with continuous loads. Recover feasible points
by allocating spare capacity and exchanging loads. For repeated
[switched quantities](architecture.md#switched-quantities), mix partial
patterns to reach a separately checked capacity bound. See the
[MIPLIB results](../benchmarks/milp-19.md).

## Milestone 20. Conditional pricing bounds

[Use the cost of each switch setting](architecture.md#conditional-bounds-for-binary-switches)
to fix variables, rank complete assignments and bound both children
in branch and bound. Reprice promising assignments before starting
an LP. See the [proof checks and MIPLIB comparison](../benchmarks/milp-20.md).

## Milestone 21. Odd-cycle cuts

[Use pairwise conflicts](architecture.md#root-cuts-and-primal-heuristics)
to bound the number of binary choices on an odd cycle. The same search
handles complemented variables in mixed models and conflicts learned
by probing. The [signed-cycle tests](../src/pdlp/milp/mir/cover.rs)
enumerate all sign patterns and feasible assignments for cycles of
lengths three through seven. See the [comparison](../benchmarks/milp-21.md)
for the effect on search and the limits of the MIPLIB evidence.

## Milestone 22. Root recovery and sparse parity

A failed first LP gets one retry without simplex scaling. The
[60-model replay](../benchmarks/holdout.md#root-retry-on-all-60-models)
recorded no numerical stops at ten seconds. Eight models closed.

[Sparse parity elimination](../src/pdlp/milp/integral.rs) can also
prove infeasibility before the first LP. The [graph comparison](../benchmarks/results/sparse-parity.tsv)
uses five seeds at each of 256, 512, 1,024 and 2,048 vertices. A cycle
and a random perfect matching give three incident edges per vertex.
Each vertex has a binary variable `z` and an equation
`sum(incident edge bits) − 2z = b`. A random set of edges determines
the parity bits `b`. Flipping one bit makes the total right side odd,
while every edge contributes twice on the left.

Both builds returned verified assignments on all 20 feasible controls.
On the 20 contradictions, `ced27f0` reached the 64-node limit every
time. The sparse pass at `5bb78cf` proved all 20 before starting an LP.
This measures a generated family of parity systems. It does not
estimate the effect on general MIPLIB models.

Run the comparison with two release binaries built with `direct`.

```sh
python3 scripts/check_parity.py "$before" "$after"
```

The [early return audit](../benchmarks/results/parity-miplib.tsv) ran
`ea0fa1a` with `direct` on all 240 cached MIPLIB models at 100 ms per
solve. It verified 85 points, checked 227 finite bounds against the
manifest and accepted 18 optimality claims. The other 222 runs reached
the time limit. No audit failed. This short run checks early claims
only. Three large inputs reached the time limit before the first LP.

```sh
uv run scripts/compare_miplib.py "$after" --jkopt-only --seconds 0.1 --wall 12
uv run scripts/compare_miplib.py "$after" --jkopt-only --seconds 0.1 --wall 35 \
  --max-mib 1500 --names neos-3402454-bohle square41 square47
```

## Milestone 23. Two-chain schedules

[Merge two ordered job sequences](../src/pdlp/milp/chains.rs) with
binary decisions for every cross-chain pair. On `supportcase26` the
bound and schedule agree within 1e-11 before the first LP. An
[independent rational calculation](../benchmarks/milp-23.md)
confirms the result and exposes a conflict with the MIPLIB reference.

## Milestone 24. Feasible flows after rounding

For a model with binary switches and continuous variables, fix switches
above 1e-6 to one and the others to zero, then solve for the flows.
If needed, try thresholds of 0.5 and 1 − 1e-6 and finally open all
switches. The [search](../src/pdlp/milp/neighborhood.rs) charges each LP
to the solve limits and rechecks every point on the original model.

At [one second](../benchmarks/results/switches-1s.tsv), `63c5ab4` found
94 checked points against 92 for `8f04b8f`. Both proved the same 20
results with no audit failures. The 177 pairs cover the milestone 20
development list except for the [reference conflict](../benchmarks/milp-23.md).
At [ten seconds](../benchmarks/results/switches-10s.tsv) the earlier build
still had no points on the two gains. The new build found its first point
at 0.15 s on `b1c1s1` and 0.10 s on `tr12-30`. Neither closed.

## Milestone 25. Fixed charges

On models with positive switch costs, `ec98a73` tries up to eight
reweighted relaxations. Divide each charge by the previous switch
value, capped at a factor of 256. This favors concentrating flow on
fewer switches. Fix the switches and solve with the original costs
before accepting an improvement.

In [three paired trials](../benchmarks/results/switches-reweighted.tsv)
at five seconds, the cost on `b1c1s1` fell from 70,433.52 to
33,303.30–33,476.51. On `tr12-30` the new cost of 136,251 beat one
earlier result and lost to two. The comparison uses one CPU thread,
`direct` release builds, tolerance 1e-8 and a shared host. These are
development models. The two gains in coverage do not establish an
overall lead on incumbent quality.

```sh
uv run scripts/compare_miplib.py "$fixed" --baseline "$before" --seconds 1 \
  --names $(awk -F '\t' '$5=="jkopt" && $1!="supportcase26"{print $1}' benchmarks/results/branch-10s.tsv)
uv run scripts/compare_miplib.py "$fixed" --baseline "$before" --seconds 10 --names b1c1s1 tr12-30
uv run scripts/compare_miplib.py "$reweighted" --baseline "$fixed" --seconds 5 --names b1c1s1 tr12-30
```

## Milestone 26. Integer congruences

In an integer equality, divide by the common factor of the coefficients.
Modulo the GCD of all coefficients except one, the remaining variable
has just one possible residue. [Presolve](../src/pdlp/milp/integral.rs)
tightens both finite bounds and retains short lists of admissible values
for branching. The tests compare 615 signed intervals with direct
divisibility checks, including intervals ending at ±2⁵³. The
[composite-modulus regression](../tests/milp.rs) proves infeasibility
before the first LP and recovers the optimum when one endpoint moves.

## Milestone 27. Packing conflicts

A group of switches with sum strictly less than its size requires
at least one zero. If each zero enforces a coordinate difference, a
pair of objects must be separated along at least one axis. On an axis
with bounds `[l,h]` and separation `d`, assign a coordinate `x` the
cell number `floor((x-l)/d)`. Two coordinates in the same cell
differ by less than `d`. The [grid check](../src/pdlp/milp/grid.rs)
looks for a clique larger than the product of the cell counts.

On `fhnw-binpack4-4` ten items must fit in nine cells. Their long
side cannot fit across the width of 360. With rotation fixed, the
long sides of length 400 cannot be separated within 560. Width 110
allows three positions across 360 and height 33 allows three across
100. The test also checks a feasible assignment on the upper boundary
and another where a single missing edge allows two points to coincide.

## Milestone 28. Constructive packing

The [placement search](../src/pdlp/milp/cuboids.rs) tries a common
rotation per shape and six axis orders. It places larger boxes first
and considers the three new corners created by each placement.
Only a point satisfying every original row and bound at zero tolerance
can close a constant objective. On `fhnw-binpack4-48` it placed all
35 items. The independent checker verified the export.

The [ten-second comparison](../benchmarks/results/cuboids-10s.tsv)
used `d012e79` and the packing build of milestones 27 and 28, before
the final input size guard. The earlier build timed out at 98,730
and 19,436 nodes. The new build proved infeasibility in 6.0 ms and
optimality in 1.5 ms, both at zero LP nodes. The [one-second replay](../benchmarks/results/cuboids-1s.tsv)
on the same 177 models as milestone 24 accepted 22 proofs, up from 20,
with no audit failures. Checked points rose from 94 to 95. Besides
the packing result, `icir97_tension` gained a point and `neos-911970`
lost one. The runs shared the host and several solver changes separate
the two sweeps.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" --seconds 10 \
  --names fhnw-binpack4-4 fhnw-binpack4-48
uv run scripts/compare_miplib.py "$after" --jkopt-only --seconds 1 \
  --names $(awk -F '\t' '$5=="jkopt"{print $1}' benchmarks/results/switches-1s.tsv)
```

## Milestone 29. Signed clique cuts

When a violated triangle contains three mutually exclusive literals,
[extend it](../src/pdlp/milp/odd_cycle.rs) with other literals that
conflict with every member. Each additional choice keeps the upper
bound at one. The search remembers which triangles previous cuts
already cover. Small mixed models also run the primal dive from eight
binary columns.

The [regression](../tests/milp.rs) has three groups of size 4, 5, 6,
8, 10, 12, 16 or 20. Within a group each pair satisfies
`0.5 x_i + 0.5 x_j + 0.25 t ≥ 0.75`, with binary choices and one
shared continuous variable in [0,1]. At most one choice can be zero
per group. On the first four sizes the previous CLI used 5, 6, 11
and 197 nodes. It hit the 256-node cap on the last four. All eight
close in two LP solves at `57a07d7`.

An initial greedy search at `851ad9f` worsened the incumbent on
`gmu-35-40` from −2,303,997.46 to −1,738,628.80 at 256 nodes in all
three trials. Extending violated triangles restored the earlier
incumbent and iteration count. On [46 matched pairs](../benchmarks/results/clique-256.tsv)
the final version kept all statuses and incumbent values. Two bounds
improved slightly under the three-second limit. The cut budget depends
on elapsed time, so this comparison does not establish general progress
on the root bound.

```sh
uv run scripts/compare_miplib_root.py "$before" "$after" --seconds 3 \
  --nodes 256 --iterations 10000000 \
  --names $(awk -F '\t' 'NR>1 && $15>=256{print $1}' benchmarks/results/cuboids-1s.tsv)
```

## Milestone 30. Tighten integer rows with a bounded remainder

In a row such as `4000 sum(x) + z ≥ 4200`, binary `z` cannot make
one unit of the sum sufficient. The left side must reach at least
8000. [Presolve](../src/pdlp/milp/integral.rs) takes the term with
smallest absolute coefficient and computes the GCD of the others.
When the term's range is narrower than the GCD, round the remaining
sum with the most favorable value of that term, then restore the
least favorable value. This preserves all feasible integer points
without changing the matrix. Signed integer tests compare both sides
against enumeration over 4,428 combinations of bounds and coefficients.

The [paired replay](../benchmarks/holdout.md#bounded-remainders)
recovered an infeasibility proof on `neos-2626858-aoos` at 60 seconds.

## Milestone 31. Scaled continuous endpoints

The [mixed interval audit](../scripts/check_mixed_intervals.py) enumerates
60 integer assignments per seed and solves the remaining continuous
interval with rational arithmetic. It checks the exported floats, rows
in both scaled and unscaled units, objective and bound. Each planted
feasible model runs with alternating row factors 2^k and 2^−k.

| Power | Seeds | Verified at 4b47895 | Verified at 8f06a2c |
| ---: | ---: | ---: | ---: |
| 0 | 5,000 | 5,000 | 5,000 |
| 15 | 5,000 | 4,999 | 5,000 |
| 50 | 5,000 | 4,607 | 4,999 |

All other solves stopped with a numerical error. A scaled LP can return
a continuous coordinate a few ulps outside a tight row. The
[repair](../src/pdlp/milp/repair.rs) uses compensated residuals to
adjust continuous columns, then reruns the full original feasibility
check. The [regression](../tests/milp.rs) includes an equality that
rejects either adjacent float.

Seed 1640 at power 50 still stops. The optimal integer assignment
(−1, 4, 0) forces the continuous coordinate to 4/5. Even after widening
the rows and objective by the audit tolerance, no integer slice admits
a binary64 value. The audit checks this by comparing each upper endpoint
with the least binary64 value at or above its lower endpoint.

```sh
python3 scripts/check_mixed_intervals.py "$after" --seeds 5000 > mixed.tsv
cut -f2,4,5 mixed.tsv | sort | uniq -c
```

## Milestone 32. Disjoint sets with a cardinality limit

On `neos-1445743`, [presolve](../src/pdlp/milp/reduce.rs)
eliminates 18,194 continuous columns. Each is one of k terms bounded
between zero and one that sum to k times a binary switch. They must
all equal the switch. The original solution is reconstructed and
checked after search.

The smaller problem selects at most 20 mutually disjoint sets. Each
resource has a binary indicator equal to the number of selected sets
using it. [Pricing](../src/pdlp/milp/disjoint.rs) assigns nonnegative
prices to resources. Subtract those prices from each set's profit,
sum the 20 largest positive surpluses and add every resource price
once. This bounds profit from above because a feasible selection uses
each resource at most once. Prices are multiples of 1/256. The bound
uses integer arithmetic and rounds down to whole profit units.
Tests enumerate all 4,096 incidence patterns on four sets and three
resources. A separate test requires exchanging three sets at once.

In the [paired replay](../benchmarks/results/disjoint-sets.tsv) with
three seconds, the incumbent improved from −1,108 to the reference
−17,905 and the bound from −24,579 to −19,066. Three 250 ms replays
also matched the reference. At ten seconds HiGHS 1.16.1 returned
−14,318 with a stronger bound of −18,634. Both solvers timed out.
The remaining jkopt gap was 6.48%. This instance guided development.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 3 --names neos-1445743
uv run scripts/compare_miplib.py "$after" --manifest benchmarks/holdout.tsv \
  --seconds 10 --names neos-1445743
```

## Milestone 33. Prove the disjoint packing optimum

[Three 10 s replays](../benchmarks/results/disjoint-proof.tsv) on
`neos-1445743` proved −17,905 in 5.28–5.63 s at `8e3b089`.
The solver counts pricing passes as iterations. The node count is
zero because this path starts no LP solves. This was a development
case after the first sweep exposed the poor incumbent.

[The proof search](../src/pdlp/milp/disjoint/proof.rs) groups sets that
intersect pairwise. Each group can supply at most one selection, so it
admits a nonnegative price like an original resource. Frequencies in
recent relaxations guide the choice of groups. Every price bound uses
integer arithmetic.

To exclude a profit one unit above the incumbent, branch on including
or excluding one set. In the inclusion branch, drop conflicting sets
and decrease the remaining cardinality and profit target. Forcing a set
below the top k surpluses costs at least the difference between the
positive part of surplus k+1 and that set's surplus. If this loss makes
the target unreachable, the set can be discarded. Both branches must
finish before the solver closes the gap. An interruption preserves the
root bound. At iteration limits 1, 256 and 8,448 the observed bounds
were −24,866, −19,066 and −18,181, respectively.

The exhaustive test challenges the exclusion rule at the true optimum
and one unit above it on 4,096 incidence patterns. A five-cycle tests
interruption and an insufficient incumbent. The independent MPS audit
checks the reconstructed point and compares the result to the reference.
It does not replay the branch tree.

```sh
uv run scripts/compare_miplib.py "$after" --jkopt-only \
  --manifest benchmarks/holdout.tsv --seconds 10 --names neos-1445743
```

## Milestone 34. Independent sets and fractional clique covers

The binary conflicts on `sorrell8` split into ten connected components.
In the [paired replay](../benchmarks/results/independent-cover.tsv)
at one second, `62ead93` found −350 with a −374 bound. The previous
release build found −260 with a −1,022.5 bound. Three additional
one-second runs also reached the reference −350. All four timed out
with a 6.86% gap. The model guided development.

The [search](../src/pdlp/milp/independent/walk.rs) starts with a
maximal independent set, replaces a selected vertex by two compatible
choices and perturbs the selection after local improvements stall.
It gives every component a short search before longer restarts.

A [separate calculation](../src/pdlp/milp/independent/cover.rs)
assigns fractional weights to cliques. Every independent set chooses
at most one vertex from each clique. Round the weights to multiples
of 2^−24 and cover any remaining deficit at each vertex with a singleton.
The sum of the resulting weights bounds the selection size from above.
The solver computes that sum in integers, rounds down within each
component and adds the bounds. The tests check all 1,024 labeled graphs
on five vertices and a disconnected model with both row orientations.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 1 --names sorrell8
```

## Milestone 35. Recover signed differences from vertex labels

In the [previous 60 s comparison](../benchmarks/results/branch-holdout-60s.tsv),
jkopt, HiGHS and SCIP all timed out on `neos-5125849-lopori` without
a point. The [paired development runs](../benchmarks/results/graceful.tsv)
now close the problem in 16.6–17.0 ms. The independent audit accepted
all 8,130 columns in each of four runs. The objective is constant.

The [heuristic](../src/pdlp/milp/graceful.rs) permutes vertex labels
to make every absolute edge difference distinct. It favors larger
differences because fewer pairs realize them. A short tabu list
discourages reversing a swap. The solver reconstructs signed differences,
opposite orientations and binary encodings before checking every row
and bound at zero tolerance. A failed search gives no infeasibility
information. Tests include paths, a pinned star and an extra row that
invalidates the labeling.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds .25 --names neos-5125849-lopori
```

## Milestone 36. Cyclic double round robins

On `acc-tight2`, [three paired runs](../benchmarks/results/round-robin.tsv)
gave an optimal zero-cost schedule in 0.245–0.271 ms at `5fd2c51`.
The previous release build timed out in all three at 250 ms. At a
one-second limit HiGHS 1.16.1 also proved optimality in 63 ms. These
are solver times. Process startup and file I/O dominate jkopt's wall
time on this development case.

[The constructor](../src/pdlp/milp/league.rs) reads bye, home and visit
columns from the constraints. Rotating one directed matchup through
all teams covers every pair with that modular difference. Two rounds
with complementary sets of differences therefore generate a double
round robin. The solver tries different rotations to satisfy side
constraints. Only a point passing every original row at zero tolerance
with every priced column zero can close the problem. Tests cover odd
league sizes from three through eleven and a conflicting bye rule.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --seconds .25 --manifest benchmarks/holdout.tsv --names acc-tight2
```

The [one-second development sweep](../benchmarks/results/league-1s.tsv)
kept the same 22 proofs on 177 models as milestone 28. No audits failed.
The solver returned 94 points, down from 95. It gained `neos-911970`
and lost `neos-3627168-kasai` and `supportcase40`. In
[three paired rechecks](../benchmarks/results/league-rechecks.tsv)
both builds found points on all three every time. On `supportcase40`
the first points arrived after 0.90–0.94 s. The one-second comparison
is sensitive to host load.

## Milestone 37. Overlapping activation bundles

On `neos-555424`, the LP bound reached 1,286,800 before the solver
could find any integer assignment. The [new incumbent search](../src/pdlp/milp/bundles.rs)
matches that bound. [Three paired runs](../benchmarks/results/bundle-cover.tsv)
took 32.7–34.6 ms and one LP solve each. In ten seconds HiGHS 1.16.1
returned 1,331,800 with the same bound up to rounding. All exported
points passed the independent audit. This instance guided development.

Selecting a bundle forces all its members on. A separate equality
sets the number of active members to the sum of selected widths.
When bundles overlap, the equality leaves room to activate additional
members. The solver first tries staffing at the lower bound and splits
the remaining demands into groups sharing a plan. It exchanges one
assignment at a time within each demand to repair the bundle counts.
A full feasibility check in original units decides whether to keep
the assignment. Pricing and LP bounds remain independent of this search.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds .25 --names neos-555424
```

## Milestone 38. Remove irrelevant terms from integer rows

For each side of an integer row, compute the last admissible multiple
of the other coefficients' GCD under the most favorable value of the
smallest term. If the least favorable value still admits that multiple,
the term cannot affect that side. When both sides pass, [remove the
term](../src/pdlp/milp/integral.rs) and use the bounds on the remaining
sum. The original constraints still decide whether to accept a point.
The signed enumeration from milestone 30 checks both versions.

On [three runs](../benchmarks/results/aoos-projection.tsv) of
`neos-2626858-aoos`, the proof fell from 36,721 nodes to 23,157.
The previous build took 10.52–12.29 s and the new build 7.39–8.16 s
on a shared host. This model guided development. Across [46 other
models](../benchmarks/results/remainder-projection-256.tsv) at 256
nodes, all statuses and incumbent objectives agreed. The lower bound
rose from 5 to 7 on `lectsched-5-obj` and from 955,410 to 955,698
on `neos-3627168-kasai`. The other 44 bounds agreed. These measurements
compare release builds of `bce5994` and `ea58533` with `direct`.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 25 --names neos-2626858-aoos
uv run scripts/compare_miplib_root.py "$before" "$after" \
  --seconds 10 --nodes 256 --iterations 10000000 \
  --names $(awk '$2 == "before" {print $1}' benchmarks/results/remainder-projection-256.tsv)
```

## Milestone 39. Count attainable rewards

A unit reward can be positive only if a binary switch is off. A second
row then imposes a threshold on the selected alternatives. For disjoint
groups requiring one selection each, [enumerate the choices](../src/pdlp/milp/threshold.rs)
and count the thresholds each selection can meet. Rounding each slack
contribution up on a binary grid gives an upper bound. A point must
attain this count and pass every original row with zero measured
violation. Otherwise the ordinary search continues.

On `prod1`, seven groups of seven alternatives give 823,543 selections
and 100 thresholds. In [three one-second comparisons](../benchmarks/results/threshold-rewards.tsv)
the previous build (`ea58533`) timed out at −51 each time. The new
build (`fa5ba75`) proved −56 in 20.8–21.8 ms each time with no LP solve.
This model motivated the change. Tests cover 256 generated instances
and a threshold missed by one binary64 step.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 1 --names prod1
```

## Milestone 40. Replace continuous penalties with integer assignments

The [local search](../src/pdlp/milp/jump.rs) now tries moving each
priced continuous variable that appears in one row to its favorable
finite bound. While the variable stays pinned, the search repairs
the row and any new violations by changing other assignments. This
pass follows the single and paired integer moves so it can keep
the best verified point from either stage.

At [one node and one iteration](../benchmarks/results/penalty-root.tsv)
on 177 models, `8541458` improved two objectives over `fa5ba75` with
all other objectives, statuses and bounds unchanged. At [one second](../benchmarks/results/penalty-1s.tsv)
`neos-933966` went from 482,002 to 7,481 and `uct-subprob` from
496 to 453 in three comparisons each. The objective on `binkar10_1`
tied in each pair. One comparison on `neos-935769`, which motivated
the change, improved from 4,890 to 4,165. All four remain unsolved
at this budget.

Before this change, the [one-second sweep](../benchmarks/results/threshold-1s.tsv)
at `fa5ba75` matched the [earlier run](../benchmarks/results/league-1s.tsv)
on 22 accepted proofs, 176 finite bounds and zero audit failures.
Verified points fell from 94 to 93. In [three two-second replays](../benchmarks/results/threshold-rechecks.tsv)
both builds found points on `neos-3083819-nubu` and `neos-3627168-kasai`
and neither found one on `icir97_tension`. As before, these 177
models exclude `supportcase26` because of the unresolved audit discrepancy.

```sh
uv run scripts/compare_miplib_root.py "$before" "$after" --seconds 5 \
  --names $(awk '$2 == "before" {print $1}' benchmarks/results/penalty-root.tsv)
```

## Milestone 41. Repair a chain of assignments

While replacing a penalty, [repair](../src/pdlp/milp/jump.rs) skips
moves that increase a continuous penalty of equal or higher unit price
in another row. A repair can now try up to 512 moves within the same
pass budget. A final integer pass can collect discounts unlocked by
those assignments. This ranking affects incumbents only.

At [one node and one iteration](../benchmarks/results/penalty-chain-root.tsv),
`baceec0` improved two objectives over `8541458` on the same 177 models.
All other objectives, bounds and statuses agreed. In [three one-second
pairs](../benchmarks/results/penalty-chain-1s.tsv) each, `neos-933966`
improved from 7,481 to 444, `neos-935769` from 4,165 to 3,632 and
`uct-subprob` from 453 to 441. All three guided development.
On `neos-933966` the checker verified the point of cost 444 with zero
violation. The reference optimum is 318.

On `binkar10_1` the new build tied once and lost twice at one second.
It reached 1,338 and 1,284 nodes in the losses while the baseline
reached 1,605 and 1,635. At [1,750 nodes](../benchmarks/results/penalty-chain-binkar.tsv)
both builds agreed on the cost, bound and 23,101 iterations in all
three pairs. The one-iteration run took 27 ms versus 12 ms. Extra
repair work costs time, and shared host load varied across trials.

## Milestone 42. Project private integer periods

In an equality with a private integer count and a private continuous
slack, the remaining activity lies in a union of translated intervals.
[Coordinate descent](../src/pdlp/milp/periodic.rs) evaluates a move
by rounding to the closest interval center and clipping the period
count to its bounds. It increases the penalty on rows that remain
violated. The search samples shared variables at integer values and
reconstructs the private variables before checking every original row.
Failure leaves the continuous domains and the proof unchanged.

On `icir97_tension` the preceding solver found no point in [three
one-second runs](../benchmarks/results/periodic-1s.tsv). The new
search found 6,389 in 44–57 ms each time with zero measured violation.
The reference optimum is 6,375. In a [five-second comparison](../benchmarks/results/periodic-5s.tsv)
HiGHS 1.16.1 reached the stronger bound of 6,357 versus 6,340 and
returned no point. A [separate run](../benchmarks/results/periodic-baseline.tsv)
did return 6,415. Neither solver proved optimality. The instance
guided development, including the choice of initial penalty weight.

Across [177 models](../benchmarks/results/periodic-root.tsv) at one
node and one iteration, `icir97_tension` was the only changed
incumbent. All statuses and bounds agreed. The tests compare the
projected distance with enumeration over bounded period counts,
including overlapping intervals, and check both coefficient signs.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --seconds 1 --names icir97_tension
uv run scripts/compare_miplib.py "$after" --seconds 5 --names icir97_tension
```

## Milestone 43. Price competing discounts

For a row requiring at least `k` assignments, subtract a nonnegative
price times the surplus from the minimization objective. This gives a
lower bound. Choosing the marginal cost as the price leaves discounts
on cheap assignments. [Weighted cover pricing](../src/pdlp/milp/cover.rs)
bounds the total discount on binary variables subject to shared
capacities. It rounds every price to a nonnegative integer multiple of
2⁻²⁴ and pays uncovered discounts in full. Only the final integer sum,
rounded down to a multiple of the reward GCD, enters the proof.

In [three one-second pairs](../benchmarks/results/discount-1s.tsv)
the lower bound on `neos-933966` rose from 265 to 316 and on
`neos-935769` from 2,387 to 2,786. Both guided development.
The incumbent costs stayed at 444 and 3,632. In a [48-model
comparison](../benchmarks/results/discount-root.tsv) at one node,
one million iterations and five seconds, only the bound on
`neos-933966` changed. Both builds hit the deadline on this instance.
These runs compare `ecf803d` against `d3586d5`. The tests include
128 generated systems with early stops and exhaustive subset checks.

```sh
uv run scripts/compare_miplib_root.py "$before" "$after" --seconds 5 \
  --iterations 1000000 --names $(awk '$2 == "before" {print $1}' benchmarks/results/discount-root.tsv)
```

## Milestone 44. Charge a discount for each required assignment

If binary `z` requires `x`, write `x = z + (x - z)`. The residual
is nonnegative and is binary when `x` is binary. This lets the
[cover calculation](../src/pdlp/milp/cover.rs) charge `z` for
each unit of capacity its assignments consume. For equality rows
the upper side lets pricing recover excess charges from the lower side.
The search uses a separate step size per row and reduces smoothing
more rapidly for weighted rewards. The final certificate still uses
integer arithmetic.

In [three one-second runs](../benchmarks/results/linked-discount-1s.tsv)
on `neos-935769`, the bound rose from 2,786 to 3,010, matching the
reference optimum. The incumbent remained 3,632. This case guided
the pricing schedule. On [48 other models](../benchmarks/results/linked-discount-root.tsv)
the same root limits as milestone 43 gave identical statuses,
objectives and bounds. The builds were `d3586d5` and `25c20a7`.

## Milestone 45. Minimum ordering width

The [ordering solver](../src/pdlp/milp/width.rs) minimizes the largest
difference between a prefix length and the number of groups completed
by that prefix. In the complementary suffix, the same difference is
the number of groups still blocked minus the suffix size. Build the
order backwards and cache failed suffix sets. The feasibility of the
remaining extensions depends only on that set. Binary search finds
the least attainable width. Every flag chain and permutation must be
present or implied, and the recovered point must satisfy all rows.
Tests compare with every permutation on 60 generated instances.

On `pw-myciel4`, [three one-second runs](../benchmarks/results/width-1s.tsv)
at `8c7c1ca` proved width 10 in 0.28–0.30 ms each (15–24 ms including
process overhead). The previous build returned 21 with bound zero.
In a [ten-second comparison](../benchmarks/results/width-10s.tsv)
HiGHS 1.16.1 found 10 with bound four. This case guided development.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 1 --names pw-myciel4
```

## Milestone 46. Balanced leagues with repeated games

For 10, 18 and 26 teams, the [schedule](../src/pdlp/milp/league/balanced.rs)
rotates two starting rounds. Every team plays once per round, faces
every other team and plays twice in each period. Repeated games use
different periods. Tests check all three sizes.

The lower bound follows from counting appearances. Each slot contributes
at most two team appearances. The team equations require twice as many
appearances as slots, so a choice with fewer than two contributes zero
to every feasible solution. Some demand rows then have only one way
to pay their penalty. The solver checks that the schedule pays only
those mandatory penalties and satisfies the original rows.

On the development case `neos-503737`, build `15acd76` proved 50 in
0.23–0.26 ms (11–12 ms including process overhead) in
[three trials](../benchmarks/results/balanced-league-1s.tsv).
The previous solver returned 91 with bound zero. HiGHS 1.16.1 reached
53 with bound 50 in [ten seconds](../benchmarks/results/balanced-league-10s.tsv).

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 1 --names neos-503737
```

## Milestone 47. Price overlapping demands and prerequisites

The [multicover bound](../src/pdlp/milp/multicover.rs) starts
with a common price per unit of demand. For each unfixed column, the
sum of these prices cannot exceed its cost. A projected gradient
iteration adjusts the prices of demands and implications together.
Smoothing guides the updates. The existing box minimum and objective
rounding checks evaluate the original costs without smoothing.

On `30_70_45_095_98`, [three one-second runs](../benchmarks/results/multicover-1s.tsv)
raised the bound from 4 to 12, matching the reference. The incumbent
remained 178. This model guided the smoothing schedule. With the same
limits as milestone 43, [48 other root comparisons](../benchmarks/results/multicover-root.tsv)
gave identical statuses, objectives and bounds. The builds were
`15acd76` and `4c22275`. Tests compare the bound with every feasible
assignment on 128 generated binary models.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 1 --names 30_70_45_095_98
```

## Milestone 48. Exchange entire prerequisite trees

With the common price from milestone 47, excess cost comes from
selected columns priced above their contribution and demand rows
covered more often than required. The [exchange search](../src/pdlp/milp/multicover/exchange.rs)
chooses one of these sources, removes a column with its selected
dependents and repairs shortages. Each repair charges for the whole
chain of missing prerequisites. Shared demands earn credit only up to
their shortage. The walk allows occasional cost increases and checks
the best point against the original rows before returning it.

On `30_70_45_095_98`, [three one-second runs](../benchmarks/results/multicover-exchange-1s.tsv)
reduced cost from 178 to 31 with bound 12 in both builds. The
[ten-second run](../benchmarks/results/multicover-exchange-10s.tsv)
returned 29 with bound 12. HiGHS 1.16.1 returned 45 with bound
−5,910. Neither proved optimality. The model guided the move penalties
and acceptance rate. The one-second comparison used the command from
milestone 47 with builds `4c22275` and `b30b7f1`.

## Milestone 49. Exchange individual assignments and discounted pairs

The [assignment search](../src/pdlp/milp/discount.rs) replaces one
or two choices for a demand, preserving its count. It can exchange
a discounted pair for two individual assignments or the reverse.
Each action consumes capacity for all its columns, including repeated
uses of one resource. A test checks the same pair with a hard limit
and with paid overflow. Repeated violations raise a resource's
penalty, which decays after the conflict clears. Only schedules that
pass the original model check can become incumbents.

In [three one-second comparisons](../benchmarks/results/assignment-exchanges-1s.tsv),
`neos-933966` improved from 444 to 342 with bound 316. On
`neos-935769`, cost fell from 3,632 to 3,081–3,087 with bound 3,010.
Both models guided the search and penalty schedule. In
[48 matched root runs](../benchmarks/results/assignment-exchanges-root.tsv)
with the limits from milestone 43, `neos-933966` reached 341. All
other statuses, objectives and bounds agreed.
The comparison used `b30b7f1` and `f957ac6`.

## Milestone 50. Mandatory spacing

When improving a checked incumbent would require collecting every
binary reward, [fix those switches](../src/pdlp/milp/spacing.rs)
temporarily and eliminate unit pivots from integer equations. The
remaining inequalities can force coordinates apart. Discard directions
that exceed the available span. If every remaining direction separates
the same pair, record the smallest required distance. A clique of
`n` coordinates needs room for at least `n - 1` such gaps.

On `pigeon-08`, eight coordinates would need seven gaps of at least
10 in a span of 60. This proves the checked cost of −7,000 optimal.
In [three runs](../benchmarks/results/spacing-1s.tsv), the proof took
1.39–1.44 ms of solver time and zero LP nodes. The previous build
searched 4,341–4,528 nodes in one second. Both it and
[HiGHS at ten seconds](../benchmarks/results/spacing-10s.tsv)
retained a bound of −8,000. This model guided development. Tests
cover two to ten coordinates, including exact fits and missing pairs.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 1 --names pigeon-08
```

## Milestone 51. Saturated assignment quotas

The [quota bound](../src/pdlp/milp/quota.rs) substitutes the value of
each exactly-one choice into the objective. Each selection now pays
a loss relative to its best option. A required selection count costs
at least the sum of that many smallest losses. When disjoint assignment
blocks and their binary switches must have equal totals, every link
is tight. An assignment quota on a union of whole blocks then applies
to their switches too.

On the development case `neos-738098`, the unconstrained reward is
1,212. The 63 required selections cost at least 110. Splitting them
into quotas of 36 and 27 raises that loss to 113. In
[three one-second comparisons](../benchmarks/results/quota-1s.tsv)
the minimization bound rose from between −3,126 and −3,096 to −1,099.
[Both solvers](../benchmarks/results/quota-10s.tsv) reached −1,099
without finding a feasible point in ten seconds. On [48 other
models](../benchmarks/results/quota-root.tsv) the root limits of
milestone 43 gave identical statuses, objectives and bounds.
Enumeration covers 162 generated cases with tight and loose totals.

## Milestone 52. Balanced pair assignments

The [assignment search](../src/pdlp/milp/quota/design.rs) gives one
quota every pair of groups. It fills the other quota with a regular
graph so that each group receives the same number of assignments.
It distributes single assignments evenly and exchanges items between
slots to satisfy capacity and ordering constraints. Column order
suggests the pair labels. The solver checks every original row and
requires the objective to match the quota bound before declaring
optimality.

On `neos-738098`, the nine groups share 36 distinct pairs and
27 extra pairs. Of the remaining 84 items, 63 serve one group and
21 sit out. In [three trials](../benchmarks/results/quota-design-1s.tsv)
the solver proved −1,099 in 21–24 ms (55–59 ms wall time) without
solving an LP. The previous build timed out with the same bound and
no point each time. [HiGHS](../benchmarks/results/quota-design-10s.tsv)
also reached that bound without a point in ten seconds. This model
guided development. Tests check regular graphs for 3–16 groups and
a seven-item instance with and without an incompatible extra row.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 1 --names neos-738098
```

## Milestone 53. Weighted set exchanges

The [cover search](../src/pdlp/milp/set_cover.rs) removes a set
that loses little coverage per unit saved. It then picks a missing
row and buys the set that covers the most missing weight per unit
cost. Rows that repeatedly lose coverage gain weight. A row with a
single owner contributes its weight to that owner's removal cost.
Updating these costs only on affected rows saves a scan of all
selected sets' memberships. The original model checks the returned
point, including any capacities left out of the exchange search.

In [three paired one-second runs](../benchmarks/results/set-cover-1s.tsv),
`core2536-691` improved from 831 to 704 and `rail507` from 220 to 185
every time. Both models guided development. Each gap shrank despite
weaker lower bounds. The exchanges left less time for the LP, with
bounds falling from 637–639 to 615–627 and from 163–164 to 161–162
respectively. [Another 48 paired roots](../benchmarks/results/set-cover-root.tsv)
had identical statuses, objectives and bounds under the milestone 43
limits.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/holdout.tsv --seconds 1 --names core2536-691
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --seconds 1 --names rail507
```

## Milestone 54. Prices for overlapping unit demands

Each demand needs one set. Clipping purchases to one preserves
these demands and can only lower nonnegative cost. Give each row a
nonnegative price. The sum of prices is a lower bound after subtracting,
for every set, the excess of its rows' prices over its cost, whenever
that excess is positive. The [pricing pass](../src/pdlp/milp/set_cover/price.rs)
searches with smoothed discounts and backtracking. It rounds prices
to multiples of 2⁻²⁴ and recomputes every discount in integer arithmetic.
Only integral purchases with whole costs justify rounding the resulting
cover bound up. Unrelated columns may have fractional costs because
their nonnegative contributions were dropped.

In [three paired runs](../benchmarks/results/cover-prices-1s.tsv)
at one second, bounds rose from 613–623 to 684–685 on `core2536-691`
and from 161–162 to 166–167 on `rail507`. Objectives stayed at 704
and 185. At [ten seconds](../benchmarks/results/cover-prices-10s.tsv)
both solvers reached bounds of 689 and 173. jkopt had objectives
704 and 182, HiGHS had 733 and 176. Neither solver closed either gap.
Both models guided development. The [48 other matched roots](../benchmarks/results/cover-prices-root.tsv)
retained their statuses, objectives and bounds. Tests compare computed
and arbitrary prices with all subsets of seven sets on 128 generated
instances. A fractional triangle checks the integrality requirement.

## Milestone 55. Repair with near-tight sets

The [exchange search](../src/pdlp/milp/set_cover.rs) now tries sets
whose cost exceeds their rows' total price by at most one thousandth
of the cheapest set cost. A row keeps all its options if none qualify.
This restriction affects only the heuristic. The price certificate
and LP retain every set. Generated tests check both coverage and the
certificate after filtering.

In [three one-second comparisons](../benchmarks/results/cover-repair-1s.tsv)
on the same development models, `core2536-691` improved from 704 to
693 each time. `rail507` improved from 185 to 176 twice and 177 once.
At [ten seconds](../benchmarks/results/cover-repair-10s.tsv) jkopt
reached 693 and 177, compared with 733 and 176 for HiGHS. Both solvers
returned bounds of 689 and 173. A longer pricing pass can change which
sets the heuristic considers. [All 48 other root pairs](../benchmarks/results/cover-repair-root.tsv)
retained their statuses, objectives and bounds.

The [one-second development replay](../benchmarks/results/cover-dev-1s.tsv)
at `8e1c659` retained all 22 proofs and 176 finite bounds from the
[league replay](../benchmarks/results/league-1s.tsv). All 177 audits
passed. Both runs exclude `supportcase26` pending the cost discrepancy.
Checked points rose from 94 to 96. Of the 94 shared objectives six
improved, four worsened and 84 tied. Seventeen bounds improved,
21 worsened and 138 tied at relative tolerance 10⁻⁶.

A [one-node replay](../benchmarks/results/cover-dev-root.tsv)
of the 24 models with a worse objective or bound allowed one million
iterations and ten seconds. Twenty reached the node limit. Among
these, `icir97_tension` gained a point and the other results agreed
within tolerance. The four time-limited pairs agreed at [20,000
iterations](../benchmarks/results/cover-dev-20k.tsv). This comparison
leaves deeper search differences unresolved.

## Milestone 56. Conditional label paths

On a square grid, a one-hot successor choice can require the next
cell to have the same label. The [path search](../src/pdlp/milp/indicator/paths.rs)
tries disjoint routes between pairs of equal fixed labels, extending
the most constrained endpoint first. Propagation fills the auxiliary
columns. The search only attempts constant objectives. A solution
must satisfy the original bounds, unconditional rows and every active
indicator with zero violation. Failure returns to ordinary search.

On the development model `amaze22012-06-28i`, [three runs](../benchmarks/results/indicator-paths-1s.tsv)
proved objective zero in 2.9–4.8 ms (27–36 ms wall time) before the
first LP. The previous build timed out without a point in all three.
[HiGHS](../benchmarks/results/indicator-paths-10s.tsv) rejected the
input. Tests cover copied labels, switches active at zero and an
impossible crossing.

## Milestone 57. Distinct distances in indicator models

The [ruler solver](../src/pdlp/milp/indicator/ruler.rs) checks that
each pair of distances must differ. If their difference is zero,
two conditional inequalities would force both switches on. A third
variable would then have to be at least one despite a strict upper
bound below one. The solver requires this contradiction for every
pair before using the ruler relaxation.

The search tries spans in increasing order and reserves the smallest
unused distances for the remaining consecutive gaps. Reflection lets
it keep the orientation with the shorter first gap. Interrupted
searches discard the attempt. A proposed optimum must also satisfy
the full original model. Tests compare 60 small cases with subset
enumeration. Removing a switch or loosening a cap changes a test
optimum from three to two and disables the proof.

On `ghoulomb4-9-10i`, [three comparisons](../benchmarks/results/ruler-1s.tsv)
replaced a timeout at bound nine with a proof of 44 in 17.6–18.5 ms
(89–110 ms wall time). [HiGHS](../benchmarks/results/ruler-10s.tsv)
rejected the input. Across the [six indicator models](../benchmarks/results/indicator-six-1s.tsv)
at one second, the last two milestones added two proofs. Four models
still timed out without points. Both solved models guided development.

## Milestone 58. Staffing and project start times

The [project heuristic](../src/pdlp/milp/indicator/project.rs)
reads precedence arcs and staffing choices from resource rows for
the first period. For each task it enumerates minimal worker sets.
It tries different priority orders, using a bit per period at each
resource load level to find the earliest available start. Propagation
fills the remaining columns. The original rows and active indicators
check the whole schedule.

In [three one-second trials](../benchmarks/results/project-starts-1s.tsv)
both development models gained points. The makespan was 35 on
`mspsphard01i` and 31 on `mspsphard03i`. The first matches the
reference, and the second misses by one period. The lower bounds
were 18 and 20, down from 21 on the second model. The
[ten-second run](../benchmarks/results/project-starts-10s.tsv)
gave the same results. HiGHS rejected both inputs. The
[six-model comparison](../benchmarks/results/project-indicators.tsv)
retained both existing proofs.

## Milestone 59. Staffing load certificates

The [deadline check](../src/pdlp/milp/indicator/project/load.rs)
bounds integer start times from the proposed finish and precedence
arcs. For each possible start it follows the implications of the
original switches into capacity rows. Each term in a summed row
contributes to at most one task. A requirement for several workers
costs at least the sum of that many cheapest contributions. Taking
the largest such bound per task avoids counting overlapping
requirements twice.

On `mspsphard01i` a 34-period deadline leaves capacity for 68
worker-periods. Even the cheapest starts need 69. The schedule of
length 35 therefore closes the gap. [Three paired runs](../benchmarks/results/staffing-load-1s.tsv)
proved 35 in 28–32 ms with no LP nodes. The previous build returned
35 at bound 18. [HiGHS](../benchmarks/results/staffing-load-10s.tsv)
rejected this development input. The [six-model replay](../benchmarks/results/staffing-indicators.tsv)
retained both earlier proofs. Tests vary the worker capacity, deadline,
integrality of the finish time and number of active implications.

## Milestone 60. Earlier starts for critical chains

For a target one period shorter than the incumbent, each task has
a latest start given by its longest remaining precedence chain.
Summing lateness across tasks distinguishes schedules with the same
finish time. The search changes the task order or staffing preference
and gradually reduces the chance of accepting a larger penalty.
The first verified schedule remains available if the search expires.

On `mspsphard03i` the incumbent improved from 31 to the reference
30 in [three paired runs](../benchmarks/results/project-lateness-1s.tsv).
The first verified point took 75–79 ms. The lower bound stayed at 20
even at [ten seconds](../benchmarks/results/project-lateness-10s.tsv),
so optimality remains open. The [indicator replay](../benchmarks/results/project-lateness-indicators.tsv)
retained the three earlier proofs.

## Milestone 61. Flexible job shops

For each pair of machine choices the solver checks both possible start
orders. At every potential later start it looks for a capacity row
that would overflow for the entire range of overlapping earlier starts.
A missing period leaves the pair unrestricted in the relaxation.
The search enumerates precedence orders and machine choices, placing
each operation as early as its predecessors and previous conflicts
allow. The resulting lower bound proves optimality only when a schedule
at that value passes every original row and switch.

On `fjspeasy01i` the previous build reached a bound of 216 without a
point. [Three paired runs](../benchmarks/results/job-shop-1s.tsv)
proved 253 in 14.7–15.5 ms. The search explored 131,154 partial or
complete schedules in a diagnostic run. These are internal to the
relaxation and do not count as LP nodes. [HiGHS](../benchmarks/results/job-shop-10s.tsv)
could not read the input. The [six-model replay](../benchmarks/results/job-shop-indicators.tsv)
gave four proofs and five checked points. All six models guided development.

## Milestone 62. Project modes and resource budgets

Some execution modes reduce a task's duration at the expense of
higher demand. Propagating the three choices through equalities
recovers a duration and resource profile for each mode. The search
tracks renewable capacity at each period and a separate budget
for the whole project. After assigning starts and modes it completes
the weighted binary choices and checks the original model.

On `mrcpspj30-53-3i`, [three paired runs](../benchmarks/results/project-modes-1s.tsv)
improved from no point to the reference 34 in 104–108 ms. The
[ten-second run](../benchmarks/results/project-modes-10s.tsv)
still had a lower bound of 30. The [indicator replay](../benchmarks/results/project-modes-indicators.tsv)
found all six reference objectives, with four optimality proofs.
The two remaining gaps are on this model and `mspsphard03i`.

## Milestone 63. Prove a deadline impossible at completion events

The project search first checks that the original rows imply the
precedence arcs and capacity limits at every possible start. Each
allowed staffing assignment must contain a retained mode. This lets
the search drop extra workers without excluding a feasible schedule.

In that relaxation, a task starting between two finish events can
move back to the earlier event. Any task using resources during the
added interval was still running at the old start. The search therefore
needs to consider only time zero and task completions. It records
failed states by unfinished tasks, active modes and remaining durations.
Cancellation or an exhausted state budget leaves the proof open.
Tests compare 256 small project and deadline combinations with
enumeration over every integer start and mode.

On `mspsphard03i` all 12 resources passed the calendar checks.
[Three paired runs](../benchmarks/results/project-events-1s.tsv)
proved 30 in 0.75–0.87 s. The previous build found 30 with a lower
bound of 20. [HiGHS](../benchmarks/results/project-events-10s.tsv)
could not read this input. The [indicator replay](../benchmarks/results/project-events-indicators.tsv)
gave five proofs and six checked reference objectives.

## Milestone 64. Limit the memory used by completion search

A cache slot now holds four complete state keys with the longest
deadline each failure rules out. The index uses a hash, but a lookup
must match the entire unfinished set, running tasks, modes and
remaining times. Evicting a state can require another search.
The table occupies at most 8 MiB.

In [three paired runs](../benchmarks/results/project-cache-2s.tsv)
on `mspsphard03i`, median solve time fell from 857 to 563 ms and
median process peak memory from 89.3 to 48.6 MiB. Both builds proved
30 every time. The [six-model replay](../benchmarks/results/project-cache-indicators.tsv)
kept all five proofs and all six checked points.

### Development replay after the completion proof

The [one-second replay](../benchmarks/results/project-dev-1s.tsv)
at `fd23e8b` retained all 22 proofs and 176 finite bounds from the
[cover replay](../benchmarks/results/cover-dev-1s.tsv). All 177 audits
passed. Checked points fell from 96 to 94. Five shared objectives
improved and one worsened. Of 176 shared bounds, 21 improved and
six worsened. Other builds ran during the replay.

The [eight follow-ups](../benchmarks/results/project-dev-budgets.tsv)
used the earlier node counts, 20,000 iterations and a 12-second limit
for both builds. Both recovered feasible points on `supportcase40`
and `neos-3083819-nubu`. Seven pairs had identical objectives and
bounds. On `neos-3627168-kasai` both hit the iteration limit and
the newer build returned a better objective and bound.

## Milestone 65. Price simultaneous work on multimode projects

On `mrcpspj30-53-3i`, [three paired runs](../benchmarks/results/project-pricing-1s.tsv)
with a one-second limit found 34 on both builds. Milestone 64 stopped
with a bound of 30. At `d56b4c9` the solver verified its first schedule
in 105–107 ms and proved 34 in 362–369 ms, using one LP and 127 pivots.
Peak memory rose from 40–42 to 69–73 MiB. The [six indicator models](../benchmarks/results/project-pricing-indicators.tsv)
all passed the checker with optimal results. These models guided
development. HiGHS rejected the indicator input in the
[ten-second comparison](../benchmarks/results/project-pricing-10s.tsv).

The proof checks both resource limits at every possible task start.
It prices sets of tasks that can run together, then converts the LP
prices to integers and recomputes the maximum price per period.
Every schedule has to pay for each task in one mode. Choosing a more
expensive mode or leaving capacity unused consumes part of the slack
between that minimum charge and the deadline's total allowance.
The completion search excludes 33 by exhausting the remaining choices.

Run `python3 scripts/check_project_schedule.py target/release/jkopt`
with the cached model to reproduce the proof. A one-iteration budget
keeps the verified point without a proof. Relaxing a single capacity
row or weakening a switch also blocks the proof under the test limits.

## Milestone 66. Bound memory for multimode completion search

The [first cache](../benchmarks/results/project-budget-dominance.tsv)
grouped states by unfinished and running tasks. Failure with more
time and both budgets at least as large also rules out a tighter state.
With four entries per group this lost enough useful states to slow
the median proof on `mrcpspj30-53-3i` from 408 to 643 ms.

The [revised cache](../benchmarks/results/project-budget-cache.tsv)
includes both remaining budgets in the lookup. It stores all 119 key
bits and the failed deadline in 16 bytes. Collisions can evict an
entry but cannot turn a different state into a match. The table
uses at most 8 MiB. In three pairs against milestone 65, median
process peak memory fell from 70.8 to 47.7 MiB. Median solve time
fell from 376 to 336 ms, though one run was slower. All runs proved
34. Other builds and benchmarks shared the host.

An independent test compares the search with enumeration of start
times and mode choices on 128 four-task projects with two renewable
resources and two budgets.

## Milestone 67. Recover feasible flows at the root

A relaxation can split flow between fractional switches. The
dispatch heuristic sends each period's demand to the sources with
the lowest activation thresholds first. It interpolates each resulting
state between neighboring breakpoints and corrects the residual on
the smaller weight. The solver checks the reconstructed point against
the original rows. The root LP supplies the bound.

In [three one-second comparisons](../benchmarks/results/dispatch-1s.tsv)
the previous build found no feasible points on any of the three
models. At `ee9dc19` jkopt proved `neos-3699377-maori` in 60–61 ms
and `neos-3703351-marne` in 34–36 ms. Both needed a single LP.
The [ten-second replay](../benchmarks/results/dispatch-10s.tsv)
confirmed both proofs. HiGHS found no point on the three inputs.
Neither solver found a point on `neos-3762025-ognon`. The two new
proofs came after the 60-model project replay.

## Milestone 68. Adjust operating levels without changing output

On `neos-3762025-ognon`, the last two periods need higher operating
levels than the root settings can supply under the greedy allocation.
The solver tries pairs of compatible breakpoints at the required
output and checks the resulting dispatch against all original rows.

In [three paired runs](../benchmarks/results/dispatch-levels-1s.tsv)
the solver at `7f0c7ab` found a point worth 650844.84 within 21 ms.
The previous build found none. The [ten-second comparison](../benchmarks/results/dispatch-levels-10s.tsv)
left a 7.2% gap to the bound of 603955.75. Both previous proofs
remained intact. HiGHS returned no point on the three models.

## Milestone 69. Mix three operating points

Fixing output and the sum of the weights leaves one more equality
when the required operating level binds. The solver tries triples
of compatible breakpoints and solves the two differences for the
two free weights. Only a full check can accept the resulting point.

In [three paired runs](../benchmarks/results/dispatch-triples-1s.tsv)
on `neos-3762025-ognon`, the cost fell from 650844.84 to 609028.16.
The bound stayed at 603955.75. The first point took 19–20 ms.
The [ten-second replay](../benchmarks/results/dispatch-triples-10s.tsv)
retained the two previous proofs and a 0.83% gap on this model.
The reference cost is 607171.50, so the schedule still has room
for improvement.

## Milestone 70. Intersect conditional bounds before branching

When each row in a group contains one shared continuous variable
with unit coefficient and otherwise only binary switches, fixing
the switches gives an interval for that variable. Group identical
switch columns by count. Round all interval endpoints outward and
stop only if every combination gives an empty intersection. Skipping
rows relaxes the problem, so a contradiction still proves infeasibility.

In [three paired runs](../benchmarks/results/switch-conflict.tsv) on
`neos-3135526-osun`, the previous build stopped with a numerical error
after 61 LP solves in 1.21–1.22 s. At `c76f016`, presolve proved the
contradiction without an LP in 0.11–1.27 ms. This bypasses the
numerical failure for this family. Its cause in simplex remains open.

The [independent calculation](../scripts/check_switch_conflict.py)
uses only five rows and the upper bound on `C0001`. Across all 16,384
binary assignments the lower endpoint exceeds the upper by at least
0.000037733 in exact decimal arithmetic. The exact binary64 inputs
give a minimum separation of 0.00003773299804421537. The Rust tests
compare 289 smaller instances with exhaustive enumeration and include
a rounding case that must stay open.

## Milestone 71. Round disjoint switch quotas

When a row requires exactly k switches, rounding equal fractions at a
common threshold can never select k of them. At `f1a05d8` we rank the
switches in disjoint quota rows, fix the top k and reoptimize the
continuous variables. Six deterministic rankings share the LP budget.

The [one-second comparison](../benchmarks/results/switch-quota-1s.tsv)
against `e4c0186` covers 46 unfinished mixed models from the development
and former holdout sets. Both release builds used `direct` and one
thread. All 92 runs cleared the audit. On `bienst2` only the new build
found a point, first at 248 ms and ending at 65.6. Of 33 other shared
objectives, 30 tied, one improved and two worsened. Bounds tied on
36 models, improved on four and worsened on six.

We [repeated the four objective differences](../benchmarks/results/switch-quota-budgets.tsv)
with the smaller node count from each pair, 30,000 iterations and a
ten-second cap. Three differences disappeared. At 40 nodes on `bienst2`
only the new build returned a point, costing 69.33 in 417 ms. Both
bounds were 15.28. The evidence supports a feasibility gain on this
model. Closing the gap remains open.

## Milestone 72. Escape long sequences of dual ties

A child LP on `bienst2` took hundreds of thousands of pivots without
repeating the checkpoint basis. Its entering variables had zero or
nearly zero reduced cost. Restarting, disabling scaling and suppressing
zero-price bound flips all failed to clear the stall.

After 128 consecutive dual pivots with negligible entering cost, the
solver at `c64a4bd` temporarily shifts nonbasic costs in the direction
that preserves dual feasibility. It carries the shifts through basis
rebuilds and restores the original objective before cleanup, terminal
checks or export. Tests exercise interruption, warm restart and a
250-variable feasibility problem with a planted solution. The latter
took 1,345 iterations before and 695 after with a release CLI.

The [one-second pairs](../benchmarks/results/dual-ties-1s.tsv) use the
same 46 mixed models as milestone 71. The release builds used `direct`
and one thread on a shared host. All 92 results passed the audit.
Bounds improved on 17 models, tied on 26 and weakened on three.
Of 34 shared objectives, four improved, four worsened and 26 tied.
Only the new build found a point on `sct2`. Neither build proved a
result within one second.

We [repeated all nine objective differences](../benchmarks/results/dual-ties-budgets.tsv)
with limits of 512 nodes, 60,000 iterations and 15 seconds. On
`uct-subprob`, search advanced from two nodes to 512 and improved
the cost from 441 to 357. On `sct2`, it advanced from two nodes
to 512 and found a feasible solution. On `bienst2` it reached
164 nodes instead of 51 and reduced the cost from 69.33 to 63.
Both `berlin_5_8_0` and `neos-4338804-snowy` lost their early
incumbent at these limits. More nodes can also cost more time when
the baseline spends its iteration budget on cheap degenerate pivots.

## Milestone 73. Keep productive pivots and rank signed fractions equally

The first tie breaker could interrupt steady progress. At `e8178c1`,
simplex counts violated basic bounds every 64 consecutive dual pivots
with negligible entering cost. It shifts costs once when that count
stops falling. The interruption test checks exported prices after
192 iterations on a planted feasibility problem. A separate 320-row
case with a slightly more expensive substitute in each row must now
finish in one pass.

The [generated comparison](../benchmarks/results/dual-ties-generated.tsv)
against `229e784` uses zero objectives and unit boxes. Each row sums
either eight or sixteen variables in the boundary family. Every third
column is one in the planted point. The interior family includes
four-variable rows and has a constant feasible point of one half.
The [checker](../scripts/check_dual_ties.py) reconstructs the exported
binary64 coordinates as exact fractions and checks each equality and
box endpoint. Run it with the two release binaries as follows.

```sh
python3 scripts/check_dual_ties.py ./after --baseline ./before
```

| Family | Optimal before | Optimal after | Iterations before | Iterations after |
| --- | ---: | ---: | ---: | ---: |
| Boundary | 15/18 | 18/18 | 41,317 | 24,254 |
| Interior | 27/27 | 27/27 | 11,771 | 12,562 |

The totals include three baseline stops at 4,000 iterations. The
largest absolute violation among all exported optima was below
1.4e-12. The interior overhead remains a cost of the new rule.

The [one-second replay](../benchmarks/results/dual-progress-1s.tsv)
also includes the signed tableau ordering fix at `4e6f32d`. Ranking
by distance to the nearest integer lets a negative half-integer
compete on equal terms for the 16 tableau positions. On 46 mixed
models, six shared objectives improved, three worsened and 25 tied.
Only the new build found a point on `sct2`. Bounds improved on 15,
weakened on five and tied on 26. The shared machine also ran builds
and tests, so these time limits do not isolate search quality.

The [matched comparison](../benchmarks/results/dual-progress-budgets.tsv)
uses `scripts/compare_miplib_root.py` on all 46 models with 512 nodes,
60,000 iterations and a 15-second cap. Each build hit that cap twice.
The comparison from `229e784` to `e8178c1` shows 12 stronger bounds,
four weaker and 30 ties. Among 33 shared objectives, three improved,
three worsened and 27 tied. Only the new build found a point on
`sct2`. It also retained the early points on `berlin_5_8_0` and
`neos-4338804-snowy` that the first tie breaker lost. Neither build
proved any of the 46 results at these limits.

## Milestone 74. Focus single-row cuts on fractional values

An LP point that satisfies one row and assigns integer values to all
its integer columns satisfies every valid mixed-integer cut from that
row alone. At `478f02d`, such rows no longer consume any of the 64
single-row rounding attempts. They remain available for aggregation.
A regression puts 2,000 tight, integral rows ahead of a violated
rounding cut while other variables fill the tableau budget. The
original separator found no cut. The new one closes the target
variable's upper bound from one quarter to zero.

The [46-model comparison](../benchmarks/results/mir-fractional-budgets.tsv)
against `e8178c1` used 16 nodes, 15,000 iterations and six seconds.
Each build reached the node limit on 43 models and the iteration limit
on three. The new bounds were stronger on `csched010`,
`icir97_tension` and `timtab1`, weaker on `csched007` and `roll3000`
and unchanged elsewhere. All 26 shared objectives tied. Neither
build found a point on the other 20 inputs.
