# Architecture

jkopt solves linear, convex quadratic, and second-order cone programs. PDHG
runs on CPU or GPU. Quadratic objectives and cones use one CPU thread or
one device. The optional `direct` feature supports LPs, QPs and SOCPs. Every reported
residual is measured in `f64` on the original problem.

This guide says which module owns what, how a solve flows, and where to check a
change. For why the design is this way, read the module documentation it points
to.

## The problem shape

Every part of the crate consumes one model, the bounded form in
[`src/problem.rs`](../src/problem.rs):

```text
minimize    ½xᵀQx + cᵀx + c₀
subject to  row_lower ≤ A x ≤ row_upper
            var_lower ≤   x ≤ var_upper
            (A x + b)[block] ∈ K for each cone block
```

An equality row has equal bounds. A one-sided row has an infinite bound. MPS
files map to it without reformulation, and so do bound changes from a
controller or a branch-and-bound tree. QPS fills the optional symmetric
Hessian. An affine cone block uses consecutive free rows and has its own
offset. The model is always `f64`.

## Modules

| Module | Owns |
| --- | --- |
| [`scalar`](../src/scalar.rs) | `Real`, the sealed trait for `f32` and `f64`, and `Precision`, the run-time choice between them. |
| [`sparse`](../src/sparse.rs) | `Csr`, the one sparse format, with `u32` indices and validated invariants. |
| [`problem`](../src/problem.rs) | `Problem` and `Bounds`, with validation at construction and at every update. |
| [`mps`](../src/mps.rs) | `parse_mps` and `parse_qps`, from text to a `Problem` plus names, integer columns and indicator rows. |
| [`pdlp`](../src/pdlp/mod.rs) | `Solver`, the session. It owns the solve loop: restarts, the primal weight, termination, and the `f64` center. |
| [`pdlp::engine`](../src/pdlp/engine.rs) | The `Engine` trait and `CpuEngine`. An engine owns the scaled matrix and the iterates in its working precision. |
| [`pdlp::conic`](../src/pdlp/conic.rs) | CPU Condat–Vũ steps and second-order cone projections. |
| [`pdlp::conic::dense`](../src/pdlp/conic/dense.rs) | Predictor-corrector iterations for standard cone programs and [affine duals](../src/pdlp/conic/dense/affine.rs). |
| [`pdlp::auto`](../src/pdlp/auto.rs) | CPU method selection, reversible equality pivots and original-unit recovery. |
| [`pdlp::simplex`](../src/pdlp/simplex.rs) | Bounded-variable primal and dual revised simplex with a reusable sparse factorization. |
| [`pdlp::direct`](../src/pdlp/direct.rs) | Sparse LDLᵀ factorization and ADMM with cached factors. |
| [`pdlp::sensitivity`](../src/pdlp/sensitivity.rs) | Forward and reverse derivatives of LP and QP solutions. |
| [`pdlp::control`](../src/pdlp/control.rs) | Cancellation, progress and the one deadline check that every method calls. |
| [`pdlp::presolve`](../src/pdlp/presolve.rs) | Bound propagation and reconstruction of LP contradictions. |
| [`pdlp::certificate`](../src/pdlp/certificate.rs) | Displacement rays and original-unit verification. |
| [`pdlp::boost`](../src/pdlp/boost.rs) and [`pdlp::phase1`](../src/pdlp/phase1.rs) | Optional LP refinement and certificate recovery using the direct solver’s factorization code. |
| [`pdlp::partition`](../src/pdlp/partition.rs) | Matrix tiles for CPU simulation and [CUDA grids](../src/pdlp/gpu/multi.rs). |
| [`pdlp::gpu`](../src/pdlp/gpu.rs) | `GpuEngine`, the same iteration as CubeCL kernels. Compiled only with the `wgpu` or `cuda` feature. |
| [`pdlp::scaling`](../src/pdlp/scaling.rs) | Diagonal preconditioning and the maps between original and scaled units. |
| [`pdlp::kkt`](../src/pdlp/kkt.rs) | Residuals and objective values in `f64` on the original problem. |

The [`capi`](../capi/src/lib.rs) package wraps the public interface for C. It holds
all unsafe code of the project, and the solver forbids it.

Process I/O lives in [`src/main.rs`](../src/main.rs). Benchmark programs live
in [`benchmarks/harnesses/`](../benchmarks/harnesses) and use only the public
interface.

## Affine SOCPs

With `direct`, `Solver::new_socp` can solve small affine cone programs on
one CPU thread in `f64`. It tries the dual after the existing reductions.
For a linear objective in minimization form, write each finite lower or
upper bound as a nonnegative slack. Stack those slacks and the affine cone
blocks into `Gx + h ∈ K`. Variables can appear in any number of blocks.

The dual minimizes `hᵀz` subject to `Gᵀz = c` and `z ∈ K`. Its Newton
system has one equation per original variable. The solver scales each
cone as a unit and each equation independently. After undoing scaling,
the negative equality prices give the original primal point. Subtracting
upper from lower multipliers recovers ranged row prices. Each candidate
must pass the original feasibility, stationarity and gap tests.

The dense trial requires at least 64 iterations in the caller's budget and
allows up to 192 variables, 16,384 input rows and one million dense
matrix entries. It needs at least as many slack coordinates as variables.

### Sparse augmented systems

When the earlier trials do not produce a solution, the
[sparse solver](../src/pdlp/direct/cone.rs) can keep the original variables
and treat equalities `Ex = b` separately. It adds a nonnegative coordinate
per finite side of each inequality. Fixed variables become equalities.
With `z = Gx + h`, cone prices `s`, equality prices `y` and Nesterov–Todd
scaling `W²s = z`, the unregularized Newton equations are

```text
[ 0  Gᵀ  Eᵀ ] [dx]   [c − Gᵀs − Eᵀy    ]
[ G  W²   0 ] [ds] = [z − Gx − h + W r ]
[ E   0   0 ] [dy]   [b − Ex           ]
```

Only `r` changes between predictor and corrector. The solver analyzes
the sparse pattern once and shares each numerical LDLᵀ factorization
between the two directions. It shifts the primal and dual diagonals
with opposite signs. A failed factorization can trigger up to two retries
with stronger shifts. Tight solves and retries refine directions against
the unshifted equations.

The sparse trial allows up to 600,000 variables and rows combined and
two million input coefficients. It caps the estimated off-diagonal
storage and the numeric factor separately at 8,388,608 values each.
Large individual cones can exceed this budget because their scaling
blocks are dense. A factorization can run past a deadline.
Newton steps, retries and refinement solves share the iteration budget.
A trial can use half the iterations and half the wall time, extending to
three quarters of the wall time near convergence. PDHG gets the remaining
budget. If time expires, a better checked trial point can be returned
with timeout status. See the [paired measurements](../benchmarks/conic.md#sparse-affine-socps).

## Automatic LP selection

For LPs, `Solver::new_auto` accepts the same inputs as revised simplex. Budgets
below 128 iterations go straight to simplex. On unit boxes with at least
one zero-cost variable, the [objective face trial](../src/pdlp/face.rs)
first fixes priced variables to their cheapest endpoints. A row whose
maximum equals its lower bound forces every free term to its maximizing
endpoint. The analogous rule holds at the upper bound. Propagation uses
integer coefficients with absolute sum at most 2⁵² after omitting fixed
zeros. The trial tries midpoints and distributes the remaining right-hand
side of unit sum equalities equally. A feasible point attains the box
bound with zero row prices. The solver checks the original KKT conditions,
including rows skipped during propagation. Failure discards all fixings.

A [matching
solver](../src/pdlp/auto/assignment.rs) checks for a unit assignment LP.
It first contracts a fixed supply `s = 1` in a balance `sum x_j − s = 0`.
The supply has the opposite sign to the other terms. This distinguishes
it from a job that has only one eligible worker. After contraction,
dividing each equality by its right-hand side must give unit coefficients.
Each nonnegative variable must link two rows of a bipartite graph and
allow a value of one. Either objective sense and arbitrary row order work.

Initial right prices take the minimum of zero and the incident costs.
A shortest augmenting path adds one match per iteration. With node
prices `y`, an edge from `u` to `v` costs `c_uv − y_u − y_v`. Adjusting
prices by the remaining distance to the free endpoint keeps these costs
nonnegative and makes every matched edge tight. Summing the equalities
over the matching gives primal and dual objectives of equal value.
The solver unscales the prices and checks the original LP. A failed
search leaves simplex to establish the status. For the complementary
slackness argument and network flow formulation, see Boyd and
Vandenberghe, *Convex Optimization*, §§5.5.2 and 10.4.3.

The [packing solver](../src/pdlp/auto/packing.rs) considers maximization
with positive capacities, nonnegative coefficients and nonnegative
variables. Divide each row by its largest coefficient, then normalize
each column by its largest remaining coefficient. The resulting column
must have the form `e_i + u_j`, where `e_i` is a unit vector and the sum
of the other coefficients in `u_j` is strictly below one. Call `i` the
main resource for activity `j`. With normalized profits `c`, the update

```text
T_i(y) = max(0, max over j with main resource i of (c_j − u_jᵀ y))
```

is a contraction in the infinity norm. Its fixed point gives feasible
dual prices because each price covers every activity's remaining profit.
For the primal point, split the quantity of each main resource equally
among its tight activities. Let column `i` of `M` be the mean of their
`u_j` vectors. The capacity update `q ← b − M q` is a contraction in the
1-norm for fixed shares. Both iterations damp the update by 0.82.

This argument guarantees neither nonnegative quantities nor a useful
split when several activities tie. If a resource is overdrawn, the solver
tries retaining the tied activities that consume least of the deficits.
If this fails or either iteration exhausts 96 sweeps, the general solvers
can use the remaining budget. The original KKT checks decide acceptance.

With `direct`, the selector also uses dimensions, nonzero counts, column
degrees and the fraction of equalities to decide whether to try the
interior solver. Substitution of a singleton supply into a flow balance
can expose another assignment problem before that trial.

On sparse LPs with many disjoint [sum constraints](../src/pdlp/auto/groups.rs),
the solver first charges the cost of each auxiliary total directly to its
constituents. For each group `sum x_j = b`, it chooses a cheapest live
variable `x_p` and substitutes `x_p = b − sum_{j≠p} x_j` into the other
rows. Each remaining cost becomes `c_j − c_p`, and nonnegativity of the
eliminated variable gives a single upper bound on the sum. With two live
variables this becomes a bound on the other variable. A zero total fixes
the entire group. The solver skips this reduction if groups overlap or
the triplet count would more than double.

Simplex solves the smaller LP. For each group the maximum feasible
price is the least unit cost after subtracting the contributions of
the other row prices. Fixed zeros do not restrict this price. If clipping
negative roundoff adds excess mass, an orthogonal projection onto the
sum hyperplane distributes the excess equally over the positive entries.
A final clip can leave a residual, so the solver checks the recovered
point against the original model before returning it. This is a single
correction, with no convergence assumption. Reduced problem certificates
never bypass the original-model checks.

To see why the correction splits the excess equally, translate the
hyperplane by any point on it. The resulting subspace consists of
zero-sum vectors, so its orthogonal complement is spanned by the
all-ones vector. Removing the component in that direction subtracts
the excess divided by the support size from each positive entry.
See Axler, *Measure, Integration & Real Analysis*, §8B, 8.34 and 8.37.

On eligible all-equality models, [presolve](../src/pdlp/auto/reduce.rs)
checks a pivot by bounding the contribution of the other variables.
If the implied interval for the pivot variable lies inside its box,
the equation determines that variable. The pivot removes its row and
column, adjusts costs, the objective offset and the other equations,
and saves both the row and column. The fill bound ensures the number
of nonzeros cannot increase. The solver rebuilds the matrix only after
eliminating at least a tenth of its rows.

For a pivot at `(i,j)`, reverse substitution uses the saved data in
minimization form. The first equation reconstructs feasibility and the
second sets the reduced cost of the eliminated variable to zero.

```text
x_j = (b_i − Σ_{k≠j} A_ik x_k) / A_ij
y_i = (c_j − Σ_{r≠i} A_rj y_r) / A_ij
```

For sparse mixed systems, [automatic selection](../src/pdlp/auto.rs)
can also preserve variable bounds as rows when eliminating variables.
This applies to some tall systems and to wide systems with many finite
upper bounds. Both require at least half the rows to be equations and
a budget of at least eight iterations per row. With `direct`, automatic
simplex can reuse pricing weights for short auxiliary pivot rows on
wide systems with free columns.

The LP predictor-corrector trial starts from the current point. It
gets half the iteration budget, capped at 96 Newton steps, and usually
half the time budget. On unreduced LPs with at least 1,024 rows, at
least twice as many variables as rows and at least ten stored entries
per column on average, the trial uses a 0.05 starting margin and a
deadline at 90% of the original time limit. Its factor values are
limited to 24 MiB. Above 16 MiB it can
reuse a factor for up to three extra centrality corrections, keeping
only directions that increase the sum of feasible step lengths.
Checks use the original model after restoring all pivots. The session
retains a successful point and checks it again after edits. If the trial
fails, simplex gets the remaining budget on the original LP and retains
its basis for subsequent solves. Certificates always refer to that LP.

### Eliminate a signed identity block in sparse QP trials

For a coupled Hessian with few nonzeros, the
[Newton solver](../src/pdlp/direct/interior.rs) can remove one
inequality per variable before ordering the matrix. The trailing
rows must be a signed identity in variable order, with no equalities.
An upper bound contributes a sign of −1 and a lower bound +1.
Writing the sign matrix as `D` and the positive regularized bound
pivots as `R`, the Newton equations are

```text
 H dx − Aᵀ dy − D dz = p
−A dx − B dy        = q
−D dx          − R dz = b
```

Since `D R⁻¹ D = R⁻¹`, substituting the last equation adds only
`R⁻¹` to the primal diagonal and subtracts `D R⁻¹ b` from the primal
right-hand side. Every predictor, corrector and refinement solve
recovers `dz = −R⁻¹ (b + D dx)` before working with the full direction.
The bound pivots use the same signed regularization rule as the full
factor. The algebra is exact for those pivots. Changing the elimination
order can change rounding and the pivots that require regularization.

The selection rule is empirical. It applies to ordinary QP trials
with 512–4,096 variables, at least one off-diagonal Hessian entry
and fewer than half as many stored Hessian entries as variables.
Phase I, diagonal Hessians and larger trial budgets keep their
existing paths. If setup fails or the reduced step returns no
direction, the solver tries the full system. A failed step leaves
the iterate untouched. Finite directions may still lose accuracy
through cancellation. The existing original-unit KKT checks govern
acceptance.

### Repeated sparse Newton factorizations

For a fixed sparsity pattern, only the diagonal of the augmented
Newton matrix changes between steps. The [simplicial LDLᵀ
routine](../src/pdlp/direct/interior/sparse.rs) records each row's
exclusive end and its original diagonal's position in the upper
triangle. During setup the row counts become write cursors. Inserting
predecessors in elimination order advances each cursor to the end of
its row, preserving the order of the numerical updates.

With dimension `d` and `f` stored factor entries including the diagonal,
the plan uses `d` eight-byte rows and `f - d` sixteen-byte entries.
The extra storage budget is therefore `2f - d` double-precision values.
The first `d` elements of the Newton direction serve as scratch. Each
row initializes its predecessors before applying updates. After
factorization the predictor copies its right-hand side over those same
elements before solving. Larger or supernodal factors use faer directly.

### Reduced Newton steps

For a scaled inequality matrix `[A; I]` with at least twice as many
variables as rows of `A`, the [Newton solver](../src/pdlp/direct/interior/normal.rs)
eliminates bound multipliers and primal directions. Given the diagonal
blocks `P, −R, −B` of the regularized system and right-hand side `(r,b,c)`,
it solves

```text
W = (P + B⁻¹)⁻¹
(A W Aᵀ + R) Δy = −b − A W (r − B⁻¹ c)
Δx = W (r − B⁻¹ c + Aᵀ Δy)
Δz = −B⁻¹ (c + Δx)
```

Conjugate gradients uses the inverse diagonal as a preconditioner.
The relative tolerance in the preconditioned norm is `0.01 sqrt(μ)`
clamped to `[1e-11, 1e-4]`, with `μ` the mean complementarity.
No dense product is formed. A failed solve or a miss after 64 iterations
retries the same Newton step with the augmented factorization. The
ordering and storage for that fallback are still prepared up front.

The [CPU iteration](../src/pdlp/pcg.rs) also solves the reduced systems
below. Automatic LP selection continues to run on CPU.

On larger LPs with simple signed bound rows, the [sparse Schur
solver](../src/pdlp/direct/interior/schur.rs) eliminates those rows and
the primal direction. It forms the upper triangle of `A W Aᵀ + R` with
diagonal weights and reuses the pattern. The trial considers it from
200,000 augmented factor entries, caps outer-product work and requires
at least 10% fewer factor entries. Both numeric factors together fit
the trial budget. It checks the recovered row equations and retries
the full augmented solve if the reduced solve fails.

## Differentiable quadratic layers

The [layer](../src/pdlp/layer.rs) shares the sparse matrix A, positive
diagonal D and nonnegative diagonal R. Each sample supplies costs c and
targets b. The minimizer x and multiplier y satisfy

```text
D x + c = Aᵀ y
A x + R y = b
```

Eliminating x gives `(A D⁻¹ Aᵀ + R) y = b + A D⁻¹ c`. The quadratic form
of this operator on a vector v is the sum of `‖D⁻¹ᐟ² Aᵀ v‖²` and
`vᵀ R v`. Both terms vanish only at zero if the rows with zero compliance
are independent. Setup checks those rows by sparse elimination after
row normalization. It rejects pivots at or below `1e-12` in magnitude
and stops if the saved pivot rows exceed 2,097,152 coefficients.

For an upstream vector g, solve the same equations with costs g and
zero targets to obtain w and v. Differentiating the forward equations
and eliminating the differentials of x and y gives

```text
∂L/∂c = w                         ∂L/∂b = v
∂L/∂D_j = w_j x_j                 ∂L/∂R_i = −v_i y_i
∂L/∂A_ij = −y_i w_j − v_i x_j
```

The layer sums shared derivatives over samples and emits matrix
derivatives only for stored CSR entries. The adjoint differentiates the
mathematical solution. Its accuracy depends on both solves and their
conditioning. Only successful forward calls replace the per-slot warm
starts. Saved outputs retain their own x and y and belong to one layer.

In eager PyTorch, `create_graph=True` connects both saved outputs to a
differentiable solve of the symmetric system `[-D, Aᵀ; A, R]`. Its backward
accepts upstreams for both the primal and the dual. This permits a second
derivative through the adjoint without recording the numerical iterations.
The CPU extension and the device path share this derivative rule. Each
uses its own linear solver. For inequalities the rule is local to the saved
binding set. Compiled custom operators implement the first adjoint.

### Device iteration

The [CubeCL implementation](../src/pdlp/gpu/normal.rs) uploads A, its
transpose and the diagonals once. It interleaves samples so adjacent
threads gather the same sparse row with different right-hand sides.
Single samples retain the segmented path for long rows. The GPU keeps
the correction, residual, search direction, sparse products and reduction
trees on device throughout each block. Each sample has its own dot
products, step length and stopping test. Converged samples stop updating.

To limit roundoff in single precision, the host normalizes corrections
by their initial preconditioned residual norm. The GPU uses a relative
tolerance floor of `1e-5` in that precision. The first two blocks schedule
up to eight iterations each. The block size then doubles subject to the
row count, `check_every`, 256 and the remaining iteration budget.
The host reads one batch of corrections, accumulates in double precision,
reconstructs x and checks each row against `tolerance × (1 + |b_i|)`.
If needed, the next block starts from the new residual. Wall-clock limits
are checked between blocks. CPU execution uses the same outer checks.

The device tests exercise a single product, then compare entire forward
and adjoint passes against CPU results with changing batch sizes.

```sh
mise exec -- cargo test --locked --features wgpu --lib normal_product_wgpu
mise exec -- cargo test --locked --features wgpu --test layer
mise exec -- cargo test --locked --features cuda --lib normal_product_cuda -- --ignored
mise exec -- cargo test --locked --features cuda --test layer batched_cuda -- --ignored
```

### Fixed PyTorch projections

For fixed A, D and R, the minimizer is linear in the concatenated costs
and targets. `QuadraticLayer.fixed()` solves the equations for the basis
vectors in one batch. The resulting map has shape `(n + m, n)`. It is
limited to 1,048,576 entries and 512 constraint rows. It is a buffer
independent of the original coefficients. The forward pass multiplies
inputs by the map and ordinary autograd applies its transpose. This trades
setup time and dense storage for throughput. Matmul precision and roundoff
apply after setup. Use the regular layer for per-sample verification.

For `fixed(compact=True)` write `L Lᵀ = A D⁻¹ Aᵀ + R`. Store the transpose
of `L⁻¹ [A D⁻¹, I]` and the diagonal of `D⁻¹`. Multiplying the inputs by
the stored map gives a transformed dual. Multiplying by the transpose of
the first `n` rows and subtracting `D⁻¹c` gives the primal. The same
matrix-entry and row limits apply to the smaller map. Both snapshots
allow fixed-shape CUDA Graph replay with no host convergence checks.

### Differentiable inequalities

The [PyTorch active-set solver](../python/jkopt/_inequality.py) marks
upper bounds with `inequalities[i] = True`. With the sign convention above,
their multipliers satisfy `yᵢ ≤ 0`. Other multipliers are unrestricted.
The dual minimizes `½ yᵀ H y − hᵀ y` with `H = A D⁻¹ Aᵀ + R` and
`h = b + A D⁻¹ c`. Thus `h − H y` is the vector of primal slacks.

The solver scales by the inverse square root of the diagonal of H.

#### Packed Cholesky

Within each batch chunk, all samples share an initial factorization of the equality
and soft rows. The solver then adds all violated bounds and solves on the
resulting working sets. Each round releases bounds with positive multipliers
and adds newly violated bounds. Samples leave the search as soon as their
working set is unchanged and their unregularized factorization succeeds.
The solver packs the systems to the largest remaining working set, padding
shorter ones with identity rows and zero right-hand sides.

Simultaneous updates can cycle or select dependent rows. After six rounds,
the remaining samples restart from zero multipliers. A single pivot releases
the first inequality whose multiplier would cross zero or adds the most
violated scaled inequality. For dependent sets, a regularized direction may
help release a bound. Only unregularized solutions can pass the final checks
on row residuals, slack and multiplier signs. Exhausting the `8m + 8` pivot
attempts or failing a numerical check raises an error. Neither establishes
infeasibility.

#### Fused CUDA pivots

The [Triton kernel](../python/jkopt/_pivot.py) handles 2–64 rows on NVIDIA
devices with compute capability 8.0 or newer and Triton 3.5 or newer. It
requires fewer than 2³¹ entries in the batched right-hand side. Other sizes,
CPU inputs and installations without Triton use packed Cholesky. The first
call for each shape can incur compilation cost.

Each program keeps one sample's scaled equations in a tableau
`v = value − T u`. Initially `v` holds slacks, `u` holds scaled multipliers,
`value` is the scaled right-hand side and `T` is the scaled dual Hessian.
A pivot swaps `v[p]` and `u[p]`. Thus setting `u = 0` enforces zero slack on
active rows and zero multiplier on inactive rows. Solving row `p` and
substituting it in every equation gives the simultaneous update below,
where `e` is the p-th unit vector.

```text
delta = (T[:, p] − e) / T[p, p]
value ← value − delta * value[p]
T     ← T − delta * (T[p, :] + eᵀ)
```

Forward pivots unrestricted rows first. It then exchanges the row with
the largest positive active multiplier or negative inactive slack beyond
tolerance. Backward pivots exactly the saved rows with no sign restrictions.
A pivot at or below `1e-12`, or an unfinished search after `2m + 4` exchanges,
flags the sample for packed Cholesky. Both passes verify the solution in
original units. Only failed samples retry, and the retry also has to pass
verification. This keeps per-pivot decisions on the device while retaining
host checks at the batch level.

#### Gradients

Backward solves the adjoint on the saved working set. Inactive rows have
zero multiplier and adjoint and therefore zero coefficient and target
gradients. Marked rows must have zero compliance, and their compliance
gradient is zero. If a tight inequality has a numerically zero multiplier,
the selected working set may change under an arbitrarily small perturbation.
The layer rejects that backward pass.

### PyTorch CUDA tensors

The [CUDA implementation](../python/jkopt/_device.py) uses PyTorch
operations on the calling stream. The Rust CubeCL API takes host slices
and returns host solutions, so the Python layer dispatches CUDA tensors
directly to device operations. This avoids raw pointer ownership transfers
and host staging. PyTorch saves the
forward solution and operator with tensor version checks for backward.

For up to 512 rows and 1,048,576 matrix entries including zeros, the
default CUDA path forms the dense matrix and factors
`A D⁻¹ Aᵀ + R` once. Both forward and adjoint use this Cholesky factor.
The layer snapshots the shared coefficients on device. It checks their
contents before reuse, including writes outside PyTorch's version counters.
Changing device, stream, inference mode, tolerance or coefficients rebuilds
the cache. A failed factorization falls back to sparse iteration. If the
direct solution misses the original row tolerance, sparse iteration refines
it from the computed multipliers when finite. CPU users can select this
same path with `method="cholesky"`.

The sparse solver gathers and sums products with the batch dimension
innermost. It tiles the nonzeros to bound the size of intermediate
gathers. Each PCG block starts from the reconstructed residual and masks
converged samples. The first block runs up to eight steps, doubling to a
maximum of 64 or the row count. Scalar validation and convergence checks
synchronize with the host. This path does not support CUDA graph capture.

For hard equalities a nonzero column unique to each hard row certifies
independence. Otherwise the layer checks numerical rank on the normalized
hard rows with relative tolerance `1e-12`. It rejects ambiguous cases
above 2,097,152 dense coefficients. This conservative test can reject
matrices the Rust sparse elimination accepts.

With the package installed in a CUDA-enabled Python environment, run
`python -m unittest discover -s python/tests -p test_cuda.py -v`.
The tests run 48 generated problems on a non-default stream and check
solutions and all five gradients against a CPU dense solve. A dispatch
guard rejects operations that return CPU tensors during the device solve
or its adjoint. Separate checks cover mixed devices, in-place mutation
and a projection spanning two gather tiles. The tests skip without CUDA.

## Sensitivities of LPs and QPs

`Sensitivity` works from a problem and a solution, whatever method found it.
It reads the active bounds off the point by comparing each scaled slack with
its scaled multiplier. Over the free variables $F$ and active rows $W$, the
solution solves

$$
\begin{bmatrix} Q_{FF} & A_{WF}^T \\ A_{WF} & 0 \end{bmatrix}
\begin{bmatrix} dx_F \\ -dy_W \end{bmatrix} =
\begin{bmatrix} r \\ s \end{bmatrix}
$$

where $r$ and $s$ collect the changes of the data. The matrix is symmetric, so
the same factorization serves forward and reverse mode. A shift of $\pm 10^{-7}$
on the diagonal of the equilibrated matrix makes it quasi-definite. Refinement
against the unshifted matrix removes the shift.

The point is first refined on its active bounds. Its slacks and multipliers then
confirm the guess, or name the bounds to exchange for up to ten more attempts.
Refinement cannot recover a component in the null space, so a random vector that
does not survive a round trip through the system reveals a solution that is not
unique. The cached ADMM factor belongs to another matrix and is never reused.

## Simplex for repeated LPs

`Solver::new_simplex` works with the variables and row activities together.
Writing `z = (x, Ax)` turns the row equations into `[-A I] z = 0`. The
initial basis consists of the activity columns, so its inverse is the
identity. The solver stores the scaled structural matrix by row and by
column. The identity block is implicit.

For a basis `B`, entering column `a` and leaving position `p`, the two
[revised simplex](https://www.maths.ed.ac.uk/hall/HuHa13/HuHa13.pdf)
solves are `Bd = a` and `Bᵀu = e_p`. They give the entering direction
and the price change. Multiplying `u` by the sparse rows gives the pivot
row. Replacing column `p` of the identity with `d` gives a matrix `E`
such that the new basis is `BE`.

The [factorization](../src/pdlp/simplex/factor.rs) stores these sparse
column updates in solve order. It rebuilds the basis from the scaled
input after 32 to 100 exchanges, or sooner if the updates grow large
relative to the factors. Rebuilds eliminate unit activity columns first.
Threshold Markowitz pivoting then looks at up to six of the shortest
remaining columns. Among entries at least a tenth as large as their
column maximum in magnitude, it favors the sparsest row to limit fill.
The basis and steepest-edge weights follow the same permutation.

The solver stores both orientations of the triangular factors. This
lets a transpose solve starting from a unit vector skip the entries of
each pivot whose current right-hand side is zero. Storage grows with
the nonzeros of the input, factors and updates, plus linear work vectors.
Fill during elimination can still make the factors dense.

For at least 2,048 rows, the simplex pivot records positions reached by
nonzero sources in the forward and transpose solves. This is a conservative
support set even with cancellation. The approach follows Scott and Tůma,
*Algorithms for Sparse Linear Systems*, Theorem 5.2. The solver still visits
the factors in solve order. Sorted unique positions preserve the original
accumulation and tie order while avoiding full scans of the dual ratio
candidates, basic values and edge weights. If the index list grows past
one sixteenth of the vector during a scatter, dense loops take over.

On sparse dual steps the solver keeps one bit per basic row to record
bound violations. The first scan sets the bits. Each exchange revisits
the positions reached by the incoming column, including the pivot row.
The solver reads set bits in row order to preserve tie breaking. A batch
of bound flips refreshes the rows reached by the combined right-hand
side before the pivot. Dense updates, primal steps and refactorizations
invalidate the bits and restore full finite checks. The same support
lists let the next solve clear only previously written entries of its
work vectors.

Each solve reconstructs basic values and reduced costs from the retained
basis and current data. If a bound edit leaves prices valid, dual simplex
repairs violated bounds using steepest-edge pricing. A feasible point
after a cost edit takes the primal path with Devex weights.

For a dual step, each candidate reaches zero reduced cost at a price
breakpoint. If moving a boxed variable across its entire interval cannot
repair the violated row, the solver flips it to the opposite bound and
continues to the next breakpoint. For more than 64 candidates the
ratio test selects and sorts the first 32. If needed, it takes twice
as many from the remaining candidates until the remaining list is
small enough to sort in full. The comparison uses ratio, decreasing
absolute coefficient and column index, giving every candidate a
unique position. The selected prefix therefore agrees with a full sort.
The solver combines the flips into one right-hand
side and solves once before exchanging columns. Each flip and the final
pivot count against the iteration limit. Repeating a saved basis and its
nonbasic bound choices triggers least-index pivoting with batching disabled.

On a cold start, a finite minimizer of the objective over the variable
bounds can supply dual-feasible prices immediately. If both sides are
infeasible and the objective improves toward an infinite endpoint, the
solver first minimizes the same objective over recession directions in
the scaled unit box. A finite lower bound requires a nonnegative direction
and a finite upper bound requires a nonpositive one. Zero is feasible.
An optimum of zero gives prices compatible with the original bounds.
The solver restores those bounds and recomputes values from the basis
before testing optimality or issuing any certificate. Both phases share
the time and iteration budgets. If both sides still violate feasibility,
the solver uses a temporary zero objective while tracking the real costs.

The first pricing pass clamps the requested tolerance to `[1e-8, 1e-7]`
in scaled coordinates. This prevents a very small tolerance from changing
the pivot order just to eliminate tiny scaled violations. Before stopping,
simplex checks for reduced costs pointing to an infinite bound at the
stricter pricing threshold. A large unrelated cost can otherwise hide a
small improving ray in the normalized dual residual. Acceptance always
uses the requested tolerance on the original problem. If refinement and
repair fail that check after a looser pass, simplex reconstructs the point
from the retained basis and resumes pricing at the requested tolerance.
Simplex also checks basic bound violations above scaled roundoff. If
unscaling the violation or clamping a column would change an activity
by more than the tolerance, simplex tries half the scaled violation as
a tighter pricing threshold. Every retry reduces the threshold and
shares the iteration count and deadline with the first pass.

A variable exactly blocked at zero limits the primal step even during
the relaxed ratio test. If a dual row fails the ordinary pivot test and
cannot certify infeasibility, simplex can try a smaller pivot. It checks
the available movement and requires agreement between the forward and
transpose solves for tiny pivots. At refinement, active row residuals
include the endpoint subtraction in the compensated dot product. When
dual objective cancellation favors an infeasible iterate, an exactly
feasible refinement with no worse dual residual wins if it passes all
the original tolerances.

The solver refines the final basis solution against the original matrix.
If primal feasibility still misses tolerance, it tries [cyclic projections](../src/pdlp/simplex/projection.rs).
A feasible point is a common fixed point of the row and box projections.
With nonbasic variables fixed, a row correction moves along `D⁻¹a` for
row normal `a`, where `D` holds squared column norms on the basic variables.
After sweep `k` (starting at zero), the solver adds `k/(k+3)` times the
difference between consecutive sweep outputs and clamps basic variables
to their bounds. If 256 such sweeps fail, it retries up to 256 plain sweeps
from the original point. Both attempts share the solve deadline. Only
improvements to the worst original-unit KKT residual are retained.

Tests of this repair drew on the discussion of metrics and composite
maps in Ansari and Sahu, *Fixed Point Theory and Variational Principles
in Metric Spaces*, Chapters 1 and 2. The momentum schedule is an
experimental choice. The solver assumes no contraction rate.

For an infeasibility witness, infinite endpoints impose sign constraints
on row prices and on `-Aᵀy`. A second projection loop can repair a small
sign error after cancellation. Both loops are bounded applications of
[projection methods for linear inequalities](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/8EDDF8B5F08B146AC71A5CF4F304A560/S0008414X00023828a.pdf/the-relaxation-method-for-linear-inequalities.pdf).
The independent LP verifier must accept a witness before the solver
reports infeasibility or unboundedness. A numerical failure resets the
session to the initial basis.

`Solver::basis` exposes variable and row positions in the original order.
An explicit `warm_start` chooses the nearest available endpoints for
nonbasic columns from the supplied primal point. The basis determines
the multipliers. An unrestricted nonbasic column can remain at zero
when the feasible set contains a line and has no vertex.

## LP crossover

[`Solver::crossover`](../src/pdlp/mod.rs) takes the current
LP point as a hint for a CPU simplex basis. It keeps an existing simplex
basis if there is one. Setup and the subsequent solve have separate
limits. The next solve recomputes basic values and prices, repairs
infeasibility and checks the original KKT conditions. A limited first-order
solve can supply the hint. Its status never certifies the new solve.

For at most 256 interior columns, the [basis search](../src/pdlp/simplex/crossover.rs)
projects nearly tight rows onto those columns and selects independent
rows by scaled elimination. It prioritizes rows with larger absolute
multipliers. A missing pivot leaves a direction
along which the selected row activities stay constant in exact arithmetic.
Back-substitution computes that direction, then a ratio test against
all rows and variable bounds finds a blocking endpoint. Up to eight
such steps can add a tight row or remove an interior variable. Input size
limits the number of repeated sweeps and a separate work counter caps
elimination. The small echelon matrix is discarded. Its row and column
indices identify a square submatrix, and the remaining row activities
supply identity columns. The solver refactors this basis from the scaled
input. Failed factorization restores the initial basis.

This adapts the idea of increasing the rank of a partial basis from
*Linear Programming Computation*, Chapters 19 and 20. Ordinary revised
simplex takes over after initialization. The implementation does not
run the book's full deficient-basis simplex algorithm.

For larger interior sets on nearly feasible unit boxes with a zero-cost
column, up to 2,048 variables and 4,096 rows, start with every row
activity basic. Each interior variable in turn moves toward a box endpoint.
If another basic variable blocks that motion, exchange the two columns.
The solver refactors periodically and once more before returning. The
public method reports how many sequential pushes were attempted. Rank
search and factorization are setup work outside that count.

## Mixed-integer search

[`solve_milp`](../src/pdlp/milp.rs) keeps the original linear problem
and a set of integral column indices. `MilpSolution.method` records which
algorithm ran. Several structures can finish without simplex.

[`MpsModel::solve_milp`](../src/mps.rs) passes integer columns and all
indicators to [`solve_milp_with_indicators`](../src/pdlp/milp/indicator.rs).
Fixed switches directly enforce or discard their conditional rows. With a
variable switch, substitute the trigger and normalize each side to
`w x ≤ rhs` while active. An upper enclosure of the other variables'
activity gives a limit for the inactive state. The two states determine
the coefficient on the switch. Rounding it down in the upper inequality
keeps both states feasible at their respective limits. Unbounded sides
that need a finite limit are rejected. Setup consumes search time and
the solver checks any incumbent against the original active rows.

The incumbent check evaluates rows after integer rounding and again
after projecting any out-of-bound columns onto their box. A row
activity can round to a large endpoint even when the residual exceeds
the absolute tolerance. The [compensated dot product](../src/pdlp/certificate.rs)
retains multiplication and addition errors through subtraction of
the relevant side. For example, with `z = 1` the check of
`2^30 z + x ≤ 2^30` still sees a violation of `2e-8` at `x = 2e-8`.
The feasible start of an unbounded ray uses the same residual check
at zero tolerance.

At an integer leaf a small dual error can produce a weak lower bound over
a wide box. The solver tries a common denominator for the row prices and
recomputes the box minimum. It retains the strongest checked bound for
that leaf in the global gap while searching siblings. If the tree empties
with an unresolved gap the result is `NumericalError`. Only a closed gap
or verified exclusion of every leaf establishes a proof.

- [Independent binary capacities](../src/pdlp/milp/capacity.rs) require
  one-sided rows, disjoint columns, and bounded integral costs, offset
  and coefficients. Negative items are complemented, and each capacity
  is scaled by the greatest common divisor of its weights. The solver
  retains a single score array plus one decision bit per item and capacity.
  It skips states that cannot reach the final capacity with the remaining
  items. The limits of 65,535 capacity units and 8,388,608 cells bound
  score and decision storage to 1.5 MiB, plus bookkeeping. Models
  outside these limits fall through to ordinary search. A verified
  solution reports `MilpMethod::Presolve`.
- [Fixed-charge flow](../src/pdlp/milp/flow.rs) recognizes disjoint
  paths by constraint incidence, independent of column names and row
  order. Fixing the production switches leaves an integral network
  flow. The minimum over integer inventory levels therefore attains
  the continuous flow optimum for each switch schedule. The CPU
  updates contiguous ranges of ending stocks with a common marginal
  cost. The [CubeCL kernel](../src/pdlp/gpu/flow.rs) assigns one group
  per independent path and one lane per inventory level. The recurrence
  uses a shared vector and two barriers per period. One readback returns
  the cost tables for reconstruction and feasibility checking.
- [Binary packing](../src/pdlp/milp/packing.rs) accepts up to eight
  equalities and 32 binary items. Each row has one private, nonnegative
  continuous slack with coefficient one and enough room for the entire
  capacity. Only the slacks have costs. Coefficients, capacities and
  prices are nonnegative integers that fit in u16. The solver enumerates
  feasible subsets of each half and sorts the right half by weighted
  resource use. A pair cannot use more than the total weighted capacity.
  For each left subset, binary search skips right subsets above this
  bound. The first compatible partner maximizes the saving. After four
  million pair checks the solver falls back to general search.
- [Unit-cost bins](../src/pdlp/milp/bins.rs) can close a packing with
  a verified load bound, including some models with bundled placements.
- [Pair-linked assignments](../src/pdlp/milp/assignment.rs) can eliminate
  binary products and search over at most ten facilities.
- [Fixed-cost groups](#fixed-cost-binary-groups) can close a constant
  objective by constructing a feasible binary point.

The CPU can solve [linked integer blocks](#linked-integer-blocks),
compress [interchangeable knapsacks](#interchangeable-knapsacks),
and separate schedule inequalities for [coupled paths](#coupled-production-paths).
Other CPU models use branch and bound. The solver rescales extreme
rows by powers of two only when the coefficients and endpoints round-trip
exactly. It checks incumbents in original units. At the root it uses row propagation
and [domain reductions](#finite-integer-domains) before rounding integer
endpoints inward. An empty discrete interval proves infeasibility.
Finite integer endpoints beyond ±2⁵³ are rejected. Integer and
continuous variables can remain unbounded. Branching on an unbounded
integer splits at the floor and ceiling of its LP value.

For binary unit boxes with nonnegative minimization costs, the solver can
[probe the zero-cost face](../src/pdlp/face.rs). An endpoint is impossible
if moving a binary term there from its best endpoint loses more than the
available row slack. If propagation contradicts a row, or if both choices
of a high-degree free bit lead to contradictions, every feasible integer
solution must pay at least the smallest positive cost above the offset.
Only this bound survives. No conditional fixings reach the simplex basis.
Maximization uses the sign-reversed objective. See the [paired root
measurements](../benchmarks/root.md).

[Root cuts](../src/pdlp/milp/integral.rs) round each pure integer
row inward to multiples of its coefficient GCD. On systems of at most
512 variables, packed XOR elimination on up to 512 equalities detects
inconsistent parities and tightens single-variable bounds. For wider
models and excess equalities, sparse elimination stores the columns
whose normalized coefficients are odd. Each pivot cancels the smallest
remaining column. An empty row with an odd right side proves a conflict.
The sparse pass skips rows longer than 512 entries and stops after
charging 262,144 input and pivot entries, including row headers.
Exhausting the budget proves nothing about feasibility. If an integral
equality has one fractional coefficient, its product with the corresponding
variable must be integral. For short domains the solver retains the
possible values and branches across gaps first.

Before the root, the [integer dive](../src/pdlp/milp/dive.rs) can try a
primal point on models with a nonconstant objective, signed unit entries
and an equality demanding more than one unit. Every column must be
integer with a zero lower bound and an integral upper bound at most
2²⁰. These restrictions apply to the dive and its roster extensions.

The dive keeps local bounds. It propagates each row's attainable range
and revisits rows incident to changed columns using the simplex matrix
index. From the vector of current lower bounds, it fills each equality
in input order. Columns shared by more equalities get priority, then
lower signed cost and lower column index. A conflict discards the entire
attempt. No tentative bound survives. Only a candidate checked against
the original model can update the incumbent. A zero-price box bound
can supply an independent lower bound when binary probing does not apply.

The dive checks a soft deadline at one tenth of the remaining time after
simplex setup. A separate counter limits the row and column visits during
propagation and fixing to 24 times the sum of rows and nonzeros. These
visits are preprocessing work outside the LP iteration count. See
[incumbent quality and timing](../benchmarks/incumbents.md).

A verified dive can seed [roster exchanges](../src/pdlp/milp/roster.rs)
on minimization problems with consecutive shift coverage equalities and
daily exclusivity rows. Swapping assignments over the same interval
between two workers preserves both row families. Packed integer scores
guide the search. The solver limits the number of swap proposals
and stops starting batches at two thirds of the time budget. A second dive
uses the proposed assignments to reconstruct auxiliary variables under
the original deadline. Only a strictly cheaper point that passes the
original checks can replace the incumbent. The first incumbent timestamp
is unchanged. See [quality and cost of roster exchanges](../benchmarks/roster.md).

### Unit-cost bins

Each item row selects one column. A bundled column may cover several
items or use several bins. Each capacity row has a distinct binary
switch of cost one. Let $C$ be the maximum capacity, $w_i$ the smallest
positive total load of a single-item placement of item $i$, and $I_j$
the items served by column $j$. Check for **every** column that the
sum of its positive loads is at least $\sum_{i\in I_j} w_i$.
Summing the rows now gives

$$
\sum_i w_i \leq \text{total load} \leq C \sum_b z_b,
$$

where $z_b$ is the switch for bin $b$. All other costs must be
nonnegative. A feasible solution using only zero-cost placements and
exactly $\lceil \sum_i w_i / C \rceil$ switches is optimal.

The construction uses best fit in descending weight order, allowing
temporary overload. Moving net weight $d$ from load $a$ to load $b$
reduces the sum of squared loads by $2d(a-b-d)$. The solver tries
single moves and exchanges using this score. It assigns packs to
distinct eligible bins in order of increasing choice count. The
original rows must pass with zero violation, including any smaller
capacities. Failure to build a packing leaves the general search intact.

### Pair-linked assignments

Two orthogonal families of unit equalities force a permutation of
$n$ locations among $n$ facilities. A placement $u$ specifies one
facility and one location. For each compatible pair $u,v$ there is
one additional binary column $y_{uv}$. Recognition checks that each
placement has $2(n-1)$ links and each pair occurs twice per endpoint.
Summing the links for $u$ gives

$$
\sum_v y_{uv}=(n-1)x_u.
$$

An unselected placement forces every incident product to zero. A
selected placement has exactly $n-1$ selected neighbors, so every
product between selected placements equals one. Conversely, each
link ranges over all compatible placements of another facility or
all compatible users of another location. Every permutation therefore
satisfies the links. Recognition uses the matrix and bounds alone.

For a search prefix, charge all fixed placements and pairs once.
For each remaining choice $u$, let $p_u$ include its placement cost
and interactions with the fixed prefix. A subset dynamic program
computes $s_u$, the least cost of pairing $u$ with a bijection of the
remaining other facilities to their available locations. The search
bounds twice the remaining cost by summing the minimum of $2p_u+s_u$
over the choices for each facility. Each remaining pair contributes
at both endpoints. Allowing those minimizing bijections to disagree
only lowers the bound.

The solver accepts nonnegative integer costs up to one million.
With at most ten facilities, the doubled bound fits in a 32-bit
integer and the subset table takes at most 400 KiB. The objective
offset is constant and excluded from comparisons. The solver checks
the initial and final assignments against the original MILP and
reports a time limit if the permutation search stops early.

### Fixed-cost binary groups

The [margin solver](../src/pdlp/milp/margins.rs) looks for disjoint
cardinality equalities covering every binary variable. A group $G$
requires $\sum_{j\in G}x_j=k_G$ with a common cost $c_G$. Both signs
of the equality are allowed. Including the objective offset, the cost
of every feasible solution is $c_0+\sum_G c_G k_G$, even for fractional
assignments. A feasible binary point therefore closes the gap before
simplex runs. The result reports presolve and zero LP nodes.

For groups that choose one item, the solver tries assigning each item
to the eligible quota with the largest remaining deficit. Each choice
can have a different positive weight. When three partitions describe
a binary table, the solver instead fills the largest row totals first,
using columns with the largest remaining counts. It then flips the four
corners of rectangles to reduce errors in the third set of totals.
Moving two opposite ones to the other two corners preserves the first
two sets of totals. Flat arrays hold the cell indices and residuals.
Both axes are limited to 512 entries and a work budget bounds the scan.

In either case the solver checks the binary point against every original
bound and constraint with zero tolerance. If recognition or construction
fails, the general search retains the original model. A failed repair
gives no information about infeasibility.

### Binary covers with balance constraints

[Conflict probing](../src/pdlp/milp/conflict.rs) applies to wide binary
models where every column belongs to a unit equality. It also requires
a signed unit balance and a covering inequality. A packed bit in row
$j$ at position $k$ means that choosing $k$ forces $j$ to zero. Every
pair of distinct columns in a unit equality starts in conflict.

Two rules propagate these implications for up to five passes.

- For a balance $\sum_{j\in A}x_j = \sum_{j\in B}x_j$, a choice that
  rules out every term on one side rules out every term on the other.
- For a cover $\sum_{j\in R}x_j \ge d$ with $d$ equal to one or two,
  assign each term to its first unit equality, even when it belongs
  to several. Each group contributes at most one. If choosing $k$
  leaves fewer than $d$ other groups available, this group must supply
  one of its assigned terms. Every other choice in its unit equality
  conflicts with $k$. If this group is also unavailable, $k$ is impossible.

Intersections of bitsets test all hypothetical choices in parallel.
Conflicts are symmetric, and self-conflicts fix variables to zero.
The graph uses at most 18 MiB of bit storage for 12,288 variables.
The solver also caps the number of rows at 1,024 and nonzeros at
250,000. Interrupting the probe discards its tentative fixings.

At a fractional root the solver grows pairwise conflicting sets in
descending order of LP mass. For each set with mass above one, it
tries to add more conflicting columns, including those with zero mass.
At most one member of any such clique can be selected. The solver
adds up to 32 violated clique inequalities per round for at most eight
rounds, reusing the previous basis. The upper bound of one on unfixed
columns follows from their unit equalities. Certificates still use
the finite node box.

Column branching targets 0.51 to favor rounding up in close decisions.
This parameter was tuned on `neos-820879`. The search follows the nearer
child until it finds a feasible point. During the first 128 LP solves,
it can also continue a dive when the incumbent exceeds the current
node bound by more than 2% of the incumbent magnitude (floored at one).
Otherwise the [queue](../src/pdlp/milp/partition/queue.rs) visits the
smallest inherited lower bound first. Each sibling pair
shares a basis snapshot with the nonbasic row sides, so a covering
row can resume at its lower bound. The queue holds at most 1,024 open
nodes with up to 64 column decisions per path. At either limit,
depth-first search takes over within the current subtree.

### Set partitioning at the root

Before solving the root LP, the solver looks for an inexpensive
partition among columns that span consecutive rows. A column spanning
rows $i$ through $k$ is an arc from boundary $i$ to $k+1$. A shortest
path through this acyclic graph gives the cheapest such partition in
one scan of the incidence matrix. A different row order can hide this
structure. A missing path says nothing about feasibility. Any proposed
incumbent must satisfy the original problem.

After a fractional root LP, the [partition search](../src/pdlp/milp/partition.rs)
can price an exact cover. Every variable must be binary and appear
in at least one row. Every row must require exactly one selection
with all coefficients equal to one. Recognition uses the original
matrix, bounds and integer indices. The search supports up to 1,024
rows and 131,072 columns.

For minimization, set $r_j=c_j-\sum_{i\in S_j}y_i$ for the rows
$S_j$ covered by column $j$. Every partition costs the objective
offset plus $\sum_i y_i$ plus the selected reduced costs. The root
LP supplies the starting prices. For identical nonempty row masks
only the cheapest copy is needed. For each negative reduced cost,
charge its deficit to the first row in its mask. Decrease each row
price by the largest deficit assigned there. This makes every
remaining reduced cost nonnegative and preserves the identity.
Maximization negates costs and the offset first.

The search uses signed 128-bit integers with 64 fractional bits.
Costs and the offset must convert exactly. Prices may be rounded
because the identity holds for arbitrary prices. Each input magnitude
is at most $2^{32}$. In scaled units each initial reduced cost and
each row correction has magnitude at most $(1024+1)2^{96}$.
A disjoint selection uses each correction at most once. The solver
rounds the resulting lower bound toward negative infinity.

For a strict budget on the sum of reduced costs, remove columns at
or above the budget. If only one column covers a row, select it.
When masks fit one word and more than 32 columns remain, count the
columns covering each row and branch on the row with fewest choices.
Otherwise branch on a row with the highest minimum remaining price.
Subtract the selected price, remove intersecting masks and reject
branches with uncovered rows. A complete partition tightens the
budget. The search tries up to eight budgets, quadrupling after an
exhaustive failure. Only a completed pass can raise the lower bound.
Even an interrupted pass may yield an incumbent after original-model
verification.

Masks occupy one 128-bit word through 128 rows and eight words
above that. Child lists use contiguous scratch space. Depth, work,
scratch and wall-clock limits can interrupt the search. Ordinary
branch and bound retains any verified progress. These operations
run inside the root and do not add LP nodes or simplex iterations.
See the [MIPLIB comparison](../benchmarks/partition.md).

### Larger partitions

When a partition has more than 128 rows, more columns than rows,
nonnegative minimization costs, zero lower bounds and no empty columns,
the solver can omit upper bounds on unfixed variables in simplex.
Nonnegativity and any incident unit equality imply $x_j \leq 1$.
The integer tree retains the finite bounds for splitting and checking
the dual bound. Fixed columns keep their bounds in both models.

The same bound simplification works with extra rows if every column
belongs to at least one unit equality. The solver puts the unit rows
first and uses only those rows to generate subset cuts and branch on
pairs. Every relaxation retains the other equalities and upper
inequalities. Models with ranged rows and lower inequalities skip pair
branching and may qualify for [conflict probing](#binary-covers-with-balance-constraints).
The mixed path skips the pure
cover reductions, pricing and neighborhood search. It can branch on
pairs before finding a feasible point.

The [row reduction](../src/pdlp/milp/partition/reduce.rs) compares
unit equalities by the columns still allowed to be one. If one set
contains another, subtracting the two equations forces all extra
variables to zero. The solver drops the larger equality and repeats
for up to eight passes, with a limit on incidence comparisons.
It preserves column indices and expands the reduced row prices with
zeros before pricing on the original model.

With a feasible incumbent and a fractional root, the solver tries
[large neighborhood search](../src/pdlp/milp/partition/exchange.rs).
It retains subsets of the incumbent, favoring columns with high LP
values. With $m$ retained rows, a pool combines the incumbent choices
with the first $3m$ to $6m$ columns ordered by LP value and reduced
cost. Columns that conflict with fixed choices are removed. A search
branches on the uncovered row with fewest choices. Selecting a column removes every
conflicting choice once. A stack restores the live counts on return.
Two deterministic starts allow 256 and 512 neighborhoods with at most
400 visits per neighborhood and depth at most 128. These attempts
can improve the incumbent. They cannot remove branches or prove a bound.

The [cut separator](../src/pdlp/milp/partition/separate.rs) uses triples
of retained equalities. Any two columns covering at least two rows of
the same triple share a row. A binary partition can therefore select at
most one of these columns. The cut includes every qualifying column,
even when it has zero value in the current LP.

Let $w(S)$ be the sum of LP values of columns covering every row in
$S$. For a triple $i,j,k$ the cut activity is

$$
w(ij) + w(ik) + w(jk) - 2w(ijk).
$$

The subtraction counts a column covering all three rows once.
For each row $i$, the separator collects neighboring rows on the
fractional support. For each neighbor $j$, it accumulates the last
two terms by scanning columns in $j$ with a negative sign for
columns also in $i$. Two row-sized arrays suffice for these sums.
This bounded scan may miss violations. Skipping a cut leaves a valid
relaxation.

If no triple adds a cut, the [five-row search](../src/pdlp/milp/partition/separate/five.rs)
tries a larger odd set $S$. Let $t_j$ count the rows of $S$ containing
column $j$. Adding the five equalities gives $\sum_j t_j x_j = 5$.
Halving and rounding coefficients down gives a left side at most
$5/2$. At an integer solution this left side is integral, so

$$
\sum_j \lfloor t_j / 2 \rfloor x_j \le 2.
$$

Columns meeting four or five rows have coefficient two. The solver
preserves these coefficients and their row bounds across later rounds.
At a feasible LP point a violation requires the total mass on columns
with odd $t_j$ to be below one. The search starts with pairs sharing a
fractional column and adds rows greedily to reduce this mass, with a
small penalty for overlap on already paired columns.

Each search collects up to 1,024 candidates and ranks them by activity.
A round adds at most 16 distinct inequalities. Across eight rounds, added
entries cannot exceed the number of entries in the LP before separation.
Each reoptimization counts toward the LP solve limit and shares the
iteration and time budgets. Only the original root feeds the cover
heuristics. New row activities enter the basis with zero dual price.

The [node queue](../src/pdlp/milp/partition/queue.rs) uses Ryan–Foster
branching. Pure partitions first require an incumbent. Two rows must be
covered either by one column or by two different columns. The first child excludes columns
covering both rows. The second excludes columns covering just one.
These alternatives partition the feasible covers. Switching paths
undoes only the exclusions from the previous path.

For shared mass $v$ and largest shared LP value $h$, the score
$v(1-v)(1+v-h)$ favors balanced pairs with several alternatives.
The score affects search order only. The queue visits the smallest
inherited lower bound in minimization form. With $m$ retained equalities
it stores at most $\min(4m,1024)$ pending nodes with at most 32 pair
decisions each. At either limit or when the scan finds no suitable
pair, the solver branches on a column and searches that subtree
depth-first. Every pending bound contributes to the global bound,
including when a limit interrupts a relaxation.

Siblings share their parent's basic column indices and steepest-edge
weights. Unfixed nonbasic variables sit at zero and nonbasic row
activities at their upper bounds. Restoring the parent avoids carrying a negative
reduced cost from a fixed variable in an unrelated subtree into a
node where the variable is free to increase. The solver refactors
the basis and can start dual simplex with the child's new bounds.
Failed factorization restores the identity basis.
See the [airline comparison](../benchmarks/airline.md).

### Roster lower bound

[Calendar pricing](../src/pdlp/milp/roster/compile/bound.rs) requires
a zero objective offset and nonnegative integral costs. It uses the
integer dive's domain and signed-unit checks. Before pricing, the solver
reconstructs interval coverage equations for every day and matches their
columns, signs and bounds against the input. It also requires inequalities
that prevent adjacent intervals of the same type. These equations imply
that a worker's binary work mask uniquely determines the maximal work
and rest runs. Group indicators need both directions of the logical OR
over their days, plus the same interval checks for active groups. If a
required row is missing, the exchange search can still propose a point.

Let $m_w$ be worker $w$'s work mask and $d$ the daily demand vector
summed across shift types. Every feasible assignment satisfies
$\sum_w m_w = d$. Let $C_w(m)$ underestimate the worker's cost.
For any day prices $y$ the following expression bounds the objective
from below.

$$
y^T d + \sum_w \min_m ( C_w(m) - y^T m )
$$

Substituting the masks of any feasible assignment cancels the price
terms. Independent minimization can only decrease that value. The
solver charges a shared slack once at the largest amount its rows
require. It minimizes each three-day penalty table independently over
shift choices. Ignoring compatibility between windows is a relaxation.

The first stage groups identical calendars and drops nonnegative shift
costs. The second stage restores each worker's cheapest shift cost per
day. Floating-point updates choose day prices. Pricing, accumulation and
rounding the final lower bound up to an integer all use integer arithmetic
with a scale of 1,024.

The [suffix table](../src/pdlp/milp/roster/compile/bound/suffix.rs)
records a minimum remaining cost and a 32-bit witness mask. A state
consists of a run boundary, the preceding two work bits and the total
days worked so far. The next run must alternate. Extending it by a day
adds the day price adjustment and closes at most one three-day window.
The transition also charges the completed run. At the horizon, the
table charges the total workload penalty exactly once. The two initial
histories permit either first run. Their fictitious bits disappear
before the first three-day penalty.

This recurrence omits nonnegative group charges. Without those charges,
all prefixes reaching a state have the same continuation costs. With
charges, the table gives a lower bound. The stored mask supplies an
upper bound after adding the missing charges. If the bounds differ,
a depth-first traversal visits only prefixes whose accrued cost plus
table minimum could beat the best complete calendar. At a leaf it adds
the actual group charges. An interrupted traversal returns no minimum.

For $n$ days the table uses $O(n^2)$ states and $O(n^3)$ transitions.
The work counts occupy consecutive memory locations. At 31 days one
table occupies 64 KiB on the M1 Pro. Each worker can be priced
independently at fixed day prices.

With free group runs the pricing stages use 32 and 64 rounds. When
groups carry charges, the solver first tries a smaller table that
bounds only the cost of alternating runs. Its search adds count, local
and group penalties at complete masks. This path uses 96 and 32 rounds.

If a single search exceeds 65,536 prefix expansions, the solver
temporarily drops group charges and uses the larger suffix table.
If that happens during the first stage, the second gets 96 rounds.
A final stage of up to 96 rounds then restores the group charges and
uses the table to prune partial calendars. The best completed bound
survives every transition. All stages share six million units of work,
counting one per expanded prefix or table state, including unreachable
slots. See the [independent lower bound checks](../benchmarks/roster-proofs.md).

### Integer calendar cover

The [cover search](../src/pdlp/milp/roster/compile/bound/cover.rs)
can raise the rounded day-price bound by one. Let $L$ be the scaled
dual value, $S=1024$ and $B=\lceil L/S \rceil$. At fixed prices, the
excess of a worker's calendar is its priced cost above that worker's
minimum. These excesses are nonnegative integers. A schedule of cost
$B$ requires a calendar from every worker with total excess at most
$SB-L$. In particular every individual excess must fit that budget.

A second traversal of the pricing program enumerates these calendars,
including ties. Each calendar stores active days in a 32-bit mask.
A worker's domain occupies one 64-bit word, with a set bit for each
remaining calendar. Branches share the immutable lists. If a list
overflows, enumeration runs out of work or the deadline interrupts a
search, the solver retains the earlier bound. It cannot exclude a
schedule based on a partial list.

A branch first counts how many workers must and how many can cover
each day. A demand outside that interval rules out the branch. At an
endpoint all undecided workers must take the same decision for that
day. Removing incompatible masks can force more days, so propagation
repeats until no domain changes.

Each branch then re-prices the lists against daily demand. A calendar can
be dropped when its reduced cost alone exceeds the remaining budget.
The solver also checks the parity of daily demand. Starting with one
reference mask per worker, every change to aggregate coverage modulo
two is an XOR of differences from those references. If Gaussian
elimination over the binary field cannot express the required change,
the branch is impossible. Otherwise the search splits on whether a
worker covers a day. Both alternatives must fail to exclude that branch.

An exhaustive failure proves a lower bound of $B+1$. To look for a
matching schedule, the solver tries a separate list restricted to half
a cost unit of individual excess. This attempt cannot raise the bound.

If the full enumeration fails and group runs are free, a separate
heuristic uses the suffix table to collect calendars within a quarter
unit of each worker's minimum. It keeps up to 64 cheapest masks per
worker, abandoning the attempt if more than 512 qualify for any worker.
A cover of these lists can supply a candidate. Failure cannot change
the lower bound because the lists may omit the optimum.

When masks are available, the solver fills shift quotas and swaps shift
labels without changing anyone's active days. Otherwise it uses the
interval exchange search. With a positive lower bound and at most
2,048 shift columns the solver tries two cooling schedules. One runs
two 500-batch cycles, restoring the best point and recomputing cached
costs before the second. The other starts from the original seed and
runs 375 batches. These searches can run independently. The CPU tries
them serially and stops at the lower bound. Larger rosters use one
1,500-batch cycle. Both paths require a fresh integer dive and
verification of a candidate in original coordinates.

The pricing and cover searches share half of the overall time limit.
The cover search tries at most 1,024 nodes per attempt with depth at
most 64. Exchanges stop at two thirds of the overall time budget.
These are preprocessing operations. The public LP iteration and tree
node counters count the subsequent general search only.

### Root crossover and tree search

On models with more rows than columns the solver can try LP crossover
from a verified unit-box objective-face point before solving the root.
This trial uses the LP row bounds after integer cuts. It does not inherit
conditional fixings from binary probing. The trial stops starting new
passes after one third of the overall deadline. Sequential column pushes
are charged to the iteration budget and can use at most one third of it.
The root solve applies the current variable bounds and recomputes the
point. See [measured limits](../benchmarks/crossover.md).

On tall unit boxes with a constant objective, a feasible point suffices
for the node relaxation. During the first third of the time budget the
solver tries a balanced point at each node, respecting the current
branch bounds. If needed it makes up to 32 cyclic row projection sweeps,
keeping fixed coordinates unchanged. It checks the point against the
node KKT conditions before acceptance. Each sweep costs one iteration,
with one iteration reserved for simplex. A failed trial falls back to
simplex without pruning the node. See the [MILP child measurements](../benchmarks/reoptimization.md).

The solver updates a revised simplex basis. At each fractional solution
it tries rounding the discrete coordinates, checks row activities and
variable bounds in original units and recomputes the objective with
compensated products and sums. After exhausting the domain gaps, the
solver tries reliability branching on eligible models and falls back to
the most fractional coordinate. A plunge visits the nearer half first.
Each stack frame stores the previous interval, the pending sibling and
its inherited bound. When a node closes, the search backtracks to the
deepest pending sibling while that sibling's bound lies within a quarter
of the gap above the weakest open bound, the quotient SCIP uses by default.
Otherwise it parks every pending sibling with its chain of branching
decisions and resumes at the open node with the weakest bound. The global
bound then rises as the search runs, instead of waiting until the first
subtree of the root is exhausted. Without an incumbent the gap is infinite,
so the search stays depth-first. It parks at most 2²⁰ nodes, about
170 bytes each. At that limit it backtracks depth-first until parked
nodes close. A parked node also keeps its parent's basis at two bits per
column and row, so dual simplex resumes it one bound change away from an
optimal basis. The refactorization restarts the pricing weights at one.
These bases, with those held on the current path, share a 64 MiB budget.
A node parked beyond it resumes from the basis of the last node solved.
The [partition queue](#larger-partitions) can instead branch on pairs of rows.
[Binary covers with balances](#binary-covers-with-balance-constraints)
can use the queue for single columns. Models that use the queue keep its
frontier and do not park nodes.
A verified infeasibility certificate closes a node. An unbounded LP
relaxation stops the search with `UnboundedRelaxation`.

In minimization form the lower bound for row prices `y` is
`offset + min_z yᵀz + min_x (c − Aᵀy)ᵀx`, where `z` and `x` range
over the row and variable boxes. Row prices are projected onto
admissible signs before recomputing reduced costs. A nonzero reduced
cost pointing at an infinite variable endpoint triggers a retry with
nearby prices, followed by a search for implied finite bounds. Each
trial repeats the full bound check. If all fail, the inherited bound
still applies. The global bound accounts for open siblings, parked nodes
and nodes pruned within the gap tolerance. Maximization reverses the
sign on output. The reported gap divides the absolute difference by
`max(1, |incumbent|)`. These checks use floating-point arithmetic.

Tree traversal is serial. CPU branch probes can run concurrently. See the
[enumeration tests](../tests/milp.rs), [flow checks](../tests/flow.rs)
and [MILP measurements](../benchmarks/milp.md).

### Finite integer domains

[Domain inference](../src/pdlp/milp/domains.rs) separates bounds on
every feasible point from bounds that preserve a best representative.
For a nonnegative box, combining finite upper rows with nonnegative
multipliers gives `qᵀx ≤ b`. If all coefficients are strictly positive,
each coordinate is at most `b/q_j`. Cyclic projections suggest prices.
The solver recomputes the coefficients downward and the right side
upward before using any bounds.

For one-sided integers, flip the sign if needed so decreasing each
selected value cannot worsen the objective. Fix the other coordinates.
A covering constraint with finite worst-case demand yields a threshold
above which decreasing an individual term by one remains feasible.
Take H as the maximum of these integer thresholds and the lower
endpoints. The remaining supported dependencies have the form
`t_i ≥ t_j + d`. Let D be a nonnegative integer upper bound on every d.

Among representatives no larger than the starting point, minimize the
sum of the k selected coordinates. At least one coordinate is at most
H, since otherwise all could decrease by one. Sort the values clipped
from below at H. A gap greater than D would let the upper group
decrease by one. The gap protects differences crossing the split,
and differences internal to the group stay unchanged. The maximum is
therefore at most `H + (k-1)D`. Nonnegative integer totals defined by
weighted sums can follow the reduction when their other uses permit
it. Unresolved dependencies reject the reduction. The resulting bounds
apply to integer search, including its node LPs. The original standalone
LP relaxation retains its full domain.

A [local repair pass](../src/pdlp/milp/repair.rs) tries unit changes in
small integer models. It increases penalties on persistently violated
rows and discourages immediate reversals. Once feasible, it seeks
cost-decreasing moves. A checked incumbent can bound improving solutions
when variables and minimization costs are nonnegative. This cutoff
rechecks the incumbent with outward rounding and includes no objective
offset because it cancels on both sides.

### Sparse repair

When earlier dives leave no incumbent, [the mixed-integer pass](../src/pdlp/milp/jump.rs)
starts at zero clipped to the tightened box. It keeps the indices of
violated rows in a dense vector. A second vector records each row's
position so the pass can remove a repaired row in constant time.

In a selected row, each candidate column can jump toward the nearer
violated endpoint. Integer jumps round away from zero before clipping
to the box. The transpose identifies every affected row. The pass
scores the total change in weighted violation, breaks ties by cost
and raises the weight of rows selected repeatedly. A short tabu period
discourages cycling. Only rows incident to the changed column need
activity updates.

After checking the first feasible point, the pass spends slack on
profitable individual moves. It then tries fixing one discrete variable
at its preferred endpoint and repairing the other variables for up to
48 steps. It records each changed coordinate and restores them in reverse
order if the attempt fails or costs too much. Each phase retains the
best point checked in original units. Approximate activities and move
scores never contribute to a proof.

The pass shares the initial dive deadline. It skips unit partitions,
models with fewer than 16 integer columns, and models exceeding 100,000
rows, 100,000 columns or 500,000 nonzeros. Separate work limits cap
initial repair and exchanges even without a wall-clock limit.
The cost-ordered pass can be followed by up to three deterministic
shuffles for single moves. Up to four further shuffles try pairs of
distinct integer columns that both have room to improve. A pair
can pay a shared setup cost even when neither move pays for it alone.
Both variables stay pinned during repair. Each pass starts from the
preceding assignment. Only a pass accepting a change needs a new
full check. The best verified point survives a failed attempt or timeout.

For models eligible for the initial sparse dive, the search tries
one more repair if the first LP is optimal but fractional and there
is still no incumbent. It rounds only
integer variables, clips the LP point to the tightened box and
repairs violated rows. This retry uses the same matrix size limits,
a quarter of the initial repair work budget and a deadline of 2%
of the remaining solve time when a time limit is set. A point has to
pass the original model checks and agree with the lower bound.

### Exactly-one alternatives

The [disjunction dive](../src/pdlp/milp/disjunction.rs) recognizes
disjoint groups of binary switches whose sum is one. Each remaining
row has a lower bound and at most one switch, with negative coefficient.
Turning on a switch tightens all its associated inequalities.

For an initial choice of bounded continuous endpoints, the dive
orders the variables with no upper bound by increasing signed cost.
It processes each group at the last such variable appearing in the
group. Each alternative now permits an interval on that variable.
Starting at the lower endpoint, jump to the largest of the minimum
increments needed by the groups. Revisit all groups after a jump,
since a previously valid interval may have ended. The dive cycles
the order except for the most expensive variable and tries up to
64 deterministic placements within the shared dive deadline.

Only feasible points checked against the original model can become
incumbents. On equilibrated models with nonnegative variables and
nonnegative minimization costs, the incumbent also limits the cost
of each variable in any better point. Sum its variable costs with
outward rounding, excluding the offset, and divide by each positive
cost to cap previously infinite upper endpoints.

### Early row prices

The [pricing pass](../src/pdlp/milp/prices.rs) starts at zero prices
and visits each row once. Write one side as `vᵀx ≥ b`. Raising its
price t changes column j's reduced cost from r to `r − t v_j`.
The cheaper box endpoint switches at `t = r / v_j`. At a tie use the
endpoint giving greater row activity. This gives the right derivative
`b − vᵀx` of the dual objective along the chosen coordinate.

If this derivative is positive, sort the positive breakpoints and
subtract the available activity gain at each switch. Stop where the
derivative becomes nonpositive. The sweep skips very long rows and
directions with nonfinite initial deficit. It can supply a bound
even when the root LP runs out of time. Only the independently
recomputed [box minimum](../src/pdlp/certificate.rs) can raise the
search bound. The zero-price bound remains available if repricing fails.

A second trial starts from the original costs. For each row violated
at a minimizing box corner, take the signed distance to its nearest
endpoint divided by the squared norm of the row. These multipliers
combine overlapping rows into one direction. A single breakpoint
search along it can move several prices when individual updates would
stall. Keep the strongest independently checked bound across the two
trials and the zero prices.

A separate [root bound](../src/pdlp/milp/prices.rs) applies when
variables and minimization costs are nonnegative and the objective
offset is zero. Suppose every integer variable with positive cost
is zero. If all remaining nonzero terms of a row have the same sign
and that sign would violate a zero endpoint, each term must vanish.
A contradiction after at most eight passes proves at least one of
the costly integers is positive. Its contribution is at least the
smallest positive integer-variable cost.

For a demand `aᵀx ≥ d > 0`, positive coefficients must supply at
least `d`. The bound can therefore include `d min(cⱼ/aⱼ)` over the
positive coefficients only if every one belongs to an unused continuous
variable. Each accepted demand reserves those variables. The solver
applies `next_down` after each division and fused multiply-add to
keep the bound conservative. Each propagation sweep and the optional
pricing pass cost one iteration. The last iteration is reserved for
simplex. If propagation stops before proving a contradiction, the
trial returns no bound.

A simplex solve stopped by its time or iteration limit also provides
row prices. The search checks their box minimum against the current
node, even when the primal iterate violates constraints.

If simplex blocks on an unverified infeasibility ray, it can try
recovering small integer ratios. Divide by the smallest significant
multiplier, try denominators 1 through 64 and round. Only a positive
separation margin on the original LP accepts a trial. This pass is
limited to 4,096 rows, 16,384 variables and 65,536 nonzeros.

When the first root LP fails numerically, repeating a cold start can
repeat the same pivots. The solver retries once without simplex row
and column scaling. Earlier MILP row transformations still apply.
Both attempts share the node, iteration and time budgets. The retry
uses the same feasibility, price and gap checks.

When a general child LP fails numerically, its one retry first tries
outward-rounded row propagation on the failed LP. Taking the integer
hull of the tightened intervals can fix variables or show that a
fractional interval contains no integer. These changes stay local to
the retry. If propagation tightens the box and a packed parent basis
is available, simplex refactors that basis. The default is a cold
restart. Both attempts count against the solve limits.

After a failed retry, the independent box minimum can still
close the node if it certifies that the incumbent cannot be improved
within tolerance. Otherwise the numerical error remains visible.
For a scaled leaf with no split, a failed point check can also trigger
a fresh original-model check after snapping near-integer coordinates.

When every nonzero cost is integral and belongs to an integer column,
the objective excluding its offset is a multiple of the cost GCD.
At the root and in branch probes, jkopt recomputes a conservative
dual minimum without the offset. It repeats this check after forced
decisions while all siblings are closed, and when the LP objective
is within one step of pruning the node. The LP objective itself
only selects when to spend the extra work. Each fused multiply-add
rounds outward by one representable step. For a reduced-cost interval,
the lower endpoint prices positive variable values and the upper
endpoint prices negative ones. Taking the smaller value at the two
box endpoints gives a lower bound.
The solver rounds this bound up to a multiple using integer division,
then restores the offset. Nonfinite or oversized intermediates skip
the cut.

### Precedence constraints with a quota

The [precedence pass](../src/pdlp/milp/precedence.rs) looks for a
quota row whose coefficients equal the minimization costs on all
binary switches. Continuous variables have zero cost. A quota of
`b` proves a lower bound of `ceil(b)` before the offset.

For constraints of the form `t_v ≥ t_u + lag + delay × switch`,
start the continuous variables at their lower bounds and propagate
the lags with switches off. A switch is available if every affected
constraint has slack for its delay. Each row has at most one switch.
Descending subset sums track which available switches attain the
quota exactly. The solver checks the resulting point against every
original row and bound with zero violation tolerance. It falls back
to ordinary search if this attempt fails, including when the limited
propagation sweeps cannot construct a schedule.

### Fixed-charge networks

The [network pass](../src/pdlp/milp/network.rs) recognizes nonnegative
continuous arc flows with one binary switch per arc. Each flow has
opposite unit coefficients in two balance equations and satisfies
`x ≤ M z`. The minimization objective charges nonnegative integer costs
to the switches. Balances, capacities on the links, charges and the
objective offset must be integers of magnitude at most one million.
The pass handles up to 2,048 nodes and 10,000 arcs on CPU.

The routing heuristic sends flow along cheapest paths from remaining
supplies to demands. It reuses open arcs for free. Reverse arcs let it
cancel earlier shipments when several sources compete. It also tries
routes discounted according to the residual costs from cut packing.
Every proposed point must satisfy the original model, including capacity
limits, before it can be used.

Three lower bounds exploit different network structures.

* **Directed cuts.** Summing conservation equations over a set with
  positive net demand proves that some incoming arc must be active.
  Grow such sets backwards over arcs with zero residual cost. Charge
  each cut the smallest remaining incoming cost and debit every entering
  arc by that amount. No arc pays more than its charge. The sum of cut
  prices is valid even if interrupted.
* **Directed Steiner trees.** With one source, every feasible support
  contains a tree reaching the demand nodes. Relax capacities and compute
  the minimum tree cost for each subset of up to eight destinations and
  each possible root. Merge two disjoint subsets at a branching vertex,
  then run reverse shortest paths to account for the shared path to it.
  The table has at most 131,072 entries. Reconstruct the flow by sending
  the total demand of each subset along its shared path.
* **Series and parallel composition.** Without capacity limits, a
  two-terminal component has a minimum inflow, a cost there, and a
  constant surcharge for any greater inflow. A single arc has minimum
  zero and surcharge equal to its charge. Parallel components add their
  minima and base costs. All excess can use the cheaper surcharge. In
  series, the second component receives the first inflow less the first
  component's internal demand and the joining vertex's demand. Raise
  the inflow just enough to meet both minima, paying each surcharge
  triggered there. Any further increase triggers the remaining charges.
  Reduction to one component gives a bound at the fixed source inflow.

The solver can finish in presolve if a checked point meets its bound.
Otherwise branch and bound can continue with the incumbent and bound.

### Switched quantities

[Activation packing](../src/pdlp/milp/activation.rs) recognizes nonnegative
quantities linked to individual binary switches. The first-fit heuristic
reserves the switch's load before computing how much production fits.
For repeated blocks the solver removes the widest disjoint capacity
rows and identifies connected components by incidence. A conflict graph
on at most 128 groups records pairs that cannot both run at full
capacity in a representative block. Saturation-degree coloring groups
compatible quantities. Each placement checks the remaining resource
capacities, including switch costs in shared rows.

If full loads leave shared capacity unused, the [partial-load search](../src/pdlp/milp/activation/split.rs)
can combine patterns within one block. It enumerates compatible groups
that touch the local rows expected to be tight at full coverage. A
bounded exact cover search selects disjoint patterns. The solver then
tries to distribute unit copies of those patterns among the blocks.
Pairwise compatibility only guides the search. Each placement consumes
both quantity and switch capacity, and the final point must satisfy
the original problem. The pass allows at most 64 groups, 128 patterns
and 2,048 packing attempts.

The conflict graph only proposes a schedule. A separate pass assigns
dual prices to disjoint unit rows and recomputes the LP box bound.
Only a verified point that meets that bound can finish the solve here.
See the [capacity proof and permutation checks](../benchmarks/activation.md).

### Single-machine schedules

The [schedule recognizer](../src/pdlp/milp/schedule.rs) looks for
complementary binary variables enforcing one of two inequalities for
each pair of jobs. Either job i finishes before j starts, or j finishes
before i starts. The duration must be positive and consistent across
successors. The cost is the sum of start times and positive delays past
due dates, priced directly or through unit-cost totals.

Dropping the inactive big-M inequalities gives a relaxation. Every
feasible point induces a permutation because positive durations exclude
cycles. For a fixed order, starting each job as soon as its release and
the previous finish allow minimizes every start and delay. The search
inserts jobs by increasing duration to get its first permutation, then
checks the reconstructed columns against the original model.

For a prefix ending at time t, let T be the later of t and the earliest
remaining release. The kth remaining start is at least T plus the sum
of the k−1 shortest remaining durations. To lower-bound the delay cost,
pair these increasing start bounds with increasing due dates. For two
dates d ≤ e, the extra penalty for using d instead of e,
`max(0, s−d) − max(0, s−e)`, is nondecreasing in s. Swapping an
inverted pair therefore never increases the sum.

The CPU search prunes prefixes using that bound. It handles up to 24
jobs and visits at most 65,536 prefixes. If interrupted, it retains the
root bound and a verified schedule. Only a complete traversal can raise
the bound to the best relaxed cost. A tighter original constraint can
exclude that permutation, so the solver requires a matching verified
point to claim optimality. Otherwise ordinary branch and bound can
continue. See the [independent subset calculation](../benchmarks/schedule.md).

### Linked integer blocks

The [CPU implementation](../src/pdlp/milp/blocks.rs) traverses the
sparse matrix in both directions to find connected components. It
first tries the whole graph, then omits the widest row, the widest
two rows, and finally the widest three. Width counts nonzeros. This
heuristic can miss a separator made of narrower rows. Each remaining
row belongs to one block, except for empty rows, which are checked on
the final point. The [activation heuristic](#switched-quantities)
uses the same traversal with its own choice of shared rows.

For each block, enumerate integer assignments within the variable
bounds and check the local constraints. A plan records the signed
cost, a mixed-radix code for the assignment, and its contribution
to each shared row. Among plans with equal contributions, keep the
cheapest. A global solution selects one plan per block. Replacing
a plan by a cheaper one with the same contributions preserves
every shared constraint.

Subtract each block's minimum contribution on each axis and shift
both row limits by the sum of these minima. All increments are now
nonnegative. Divide by their greatest common divisor, rounding the
lower limit up and the upper limit down. If every lower limit is
redundant, a plan can also be discarded when another plan costs
no more and uses no more of any resource. This extra comparison
is limited to lists of at most 64 plans.

For each possible vector of cumulative contributions, a table
stores the least cost of reaching it. Start at zero. For each
plan in the next block, shift the preceding table by the plan's
contribution, add its cost, and take the minimum at each destination.
Clip each axis to its upper limit and to the reachable extent.
Nonnegative increments make the clipping exact. The last layer
gives the minimum over the required ranges. Replay the minimizing
transitions backwards and check the reconstructed point against
the original constraints and objective. This runs during presolve
with zero LP nodes. Each local enumeration is independent, and the
inner loop updates contiguous cost slices. Execution is single-threaded.

The pass accepts 12–4,096 integer variables with integral endpoints
in ±256, up to 8,192 rows and 32,768 nonzeros. Coefficients and
costs must be integers in ±2²⁰, with an integer offset in ±2⁵⁰.
These limits keep all integer dot products exact in f64. Shared
totals and table costs use i64. The solver limits enumeration to
512 blocks and 4,096 assignments per block, with a combined work
limit of two million column and local nonzero visits. It allows
65,536 states and one million table entries across the blocks,
plus the initial layer. Estimated transitions are capped at 16,384
per input column and 12 million overall. If the pass cannot finish,
ordinary search retains the original model and remaining time.
A partial enumeration never supplies a bound.

### Mixed-integer block pricing

The [CPU pricing pass](../src/pdlp/milp/pricing.rs) removes shared
resource rows and walks the remaining incidence graph. Each component
must have one binary switch. An item has continuous fraction x in
[0, 1], weight w and profit v. Its load w x counts identically
toward one resource and its local block. Turning the switch off
forces all loads to zero. Turning it on earns a bonus and requires
at least M units in total. The recognizer also accepts a complementary
switch z with a private slack s when the local equality is
`load + W z + s = W`. Here W is the sum of weights, M is W less
the slack upper bound and the off penalty becomes a constant plus
an activation bonus.

For a nonnegative price p per resource unit, subtract p w from
each item's profit. Solve the active block by taking positive
adjusted profits in full and filling any remaining minimum in
decreasing order of adjusted profit per unit. Exchanging load from
a lower density to a higher one cannot decrease this value. Take
the larger of zero and the active value including the bonus.
Sum over blocks, add the constant and add prices times shared
capacities. The result bounds feasible profit from above since the
added amount covers every feasible resource charge. This calculation
keeps the binary choice inside each local problem.

Prices are multiples of 2⁻²⁰ capped at 65,536. The pass rounds M
down to a multiple of 2⁻¹⁶. For complementary switches it rounds
the slack upper bound up before subtraction. Exact i128 cross
products order the items. At most one negative item is fractional,
and its loss rounds down in scaled units. The first pass at zero
prices caps the best bound within exact f64 integer range. Later
passes use excess resource demand to update prices. Only a full
pass can improve the bound. Each counts as one iteration, up to
160 passes, with a quarter of the solve deadline allocated to
starting new passes.

For primal recovery the solver tries blocks in decreasing order of
adjusted profit per required unit. It enforces the original minimum,
fills unused resources in order of profit per unit, then tries
[exchanges](../src/pdlp/milp/pricing/exchange.rs) between active
blocks. One exchange transfers equal amounts of two resources in
opposite directions. A column for unused block capacity allows
the load of one block to increase as another decreases. Every
incumbent must pass the original model check. Branch and bound
inherits the best point and bound when a gap remains.

This path supports both objective senses with zero offset, zero
variable lower bounds, 2–256 switches, up to 128 shared rows, 8,192
columns, 1,024 rows and 32,768 nonzeros. Item weights and profits
and switch bonuses must be integers up to 65,535. Resource limits
and full block loads must be integers up to 2²⁴. Components can
be priced independently with a reduction over resource usage. The
current implementation runs on one CPU thread. See the
[measurements and independent LP checks](../benchmarks/milp-19.md).

### Conditional bounds for binary switches

The [gate cut](../src/pdlp/milp/pricing/gates.rs) saves the best
completed pricing pass. With the objective normalized to minimization,
let B be its lower bound and d be the change in priced cost when a
switch moves from zero to one. Every solution with that switch
set against the sign of d costs at least `B + |d|`. The penalties
add across blocks at the same price vector. For complementary
switches the sign reverses. A switch can be fixed to its preferred
value if the opposite choice costs strictly more than the incumbent
and the incumbent agrees with the fixing.

For up to 128 switches the [ranked search](../src/pdlp/milp/pricing/ranked.rs)
represents each complete assignment as a bit mask. It sorts switches
by penalty and enumerates subsets of flips with decreasing indices.
Adding a flip can only increase the first bound. A second pass
subtracts half the mean price from each price and clips at zero.
This helps when a choice of switches leaves many resources partly
unused. The solver updates both bounds and the sum of required
loads incrementally. A second price vector can prefer a different
switch setting. Its bound and the capacity test apply to the current
assignment alone because a descendant can reverse their conclusions.

A heap retains the 64 most promising assignments. Each eviction
contributes a lower bound for the omitted assignments. At two
million visits or cancellation, the first bound on each unvisited
subtree also enters that minimum. This lets the solver stop early
without treating partial enumeration as exhaustive.

The solver then takes the assignment with the lowest bound. When
there are competing assignments, it can spend up to 11 pricing
passes on this one, starting from the shifted prices. An enabled
block must now accept even a negative adjusted profit. Reinsert the
assignment with its strengthened bound. When it leads again, solve
its continuous LP with all switches fixed and disabled loads zeroed.
Each LP counts as a node. Every complete price pass and simplex
iteration counts against the shared iteration limit.

The global bound accounts for omitted assignments, pending LPs,
processed LP bounds and the incumbent. Only verified infeasibility
can discard a failed LP. If a gap remains, ordinary branch and bound
inherits the resulting point and bound. Each binary split sums the
first price vector's penalties for the current domain and each child.
It takes the maximum of that bound and the existing LP or probe
bound. This avoids counting a penalty twice across branch levels.
See the [proof checks and timings](../benchmarks/milp-20.md).

### Interchangeable knapsacks

The [pattern master](../src/pdlp/milp/patterns.rs) detects integral
demand equalities linked through repeated capacity rows. Each count
column must appear in exactly one demand and one bin. A private binary
switch pays one unit to enable a bin. After grouping by item type, all
bins must have identical weights, count limits and capacity.

Enumerate maximal feasible count vectors for one bin. A master variable
counts bins using each vector. Minimize their sum subject to covering
every demand and using at most the available bins. Any original solution
can extend each used bin to a maximal pattern. In the other direction,
expand the counts into distinct bins and discard surplus items. The
capacity constraints are downward closed, so this gives the same
minimum cost. Check the expanded point against every original row.

The solver accepts up to 12 item types, 32,768 feasible count vectors
and 512 maximal patterns. It must finish enumeration and reduce the
column count to switch formulations. Otherwise it keeps the original
model. The compressed model shares the search limits and offset. The
formulation follows Desrosiers et al., *Branch-and-Price*, Example 2.1.

### Coupled production paths

The [path recognizer](../src/pdlp/milp/planning.rs) traces supply and
transport columns through balance equalities. Each stage has positive
demand and a production switch. Neighbors can ship in either direction.
Each production switch uses one shared slot, at most once per path.
One direction of transport can also require switches subject to a
single local quota per path. A production or transport capacity must
allow the entire path demand. Costs are nonnegative integers.

Fix the switches and discard redundant upper bounds on enabled arcs.
Removing directed cycles never increases cost. A basic flow can use
a forest, including the supply arcs from a common source. Two producers
in the same connected interval would create a cycle through the source.
Each interval therefore has one producer. Unneeded switches can be
turned off, which preserves the shared limits and local quotas.

The [dynamic program](../src/pdlp/milp/planning/path.rs) tries each
producer k and each available local budget. The cost to serve an
interval from k splits into a left and right part. For each k minimize
over left endpoints once, charging one quota unit per gated link.
Update all possible right endpoints with a contiguous minimum loop.
Replay the minimizing sources to reconstruct the plan. With T stages
and B quota units this takes O(T²(B+1)) work per path. There are at
most 16 paths of 128 stages and 256 shared slots.

For nonnegative slot prices p, each path chooses a plan minimizing
its own cost plus the prices of its occupied slots. The sum of these
minima minus the sum of all slot prices bounds the original minimum
from below. This follows because each slot can be occupied at most
once. See *Branch-and-Price*, Proposition 3.3.

A CPU simplex model maximizes the sum of path values minus total slot
prices. Each discovered plan with cost c and slots S adds the inequality
`value ≤ c + sum(p[j] for j in S)`. The model retains its basis as
these cuts arrive. An incomplete list can overestimate the bound.
Only the independent path minima at prices rounded to multiples of
1/1024 certify a bound. Integer arithmetic allows upward rounding to
the next whole cost. The largest row multiplier in magnitude suggests
a plan per path. An incumbent must pass the original feasibility check.

The pass shares the node, iteration, time and cancellation limits.
After at most 96 rounds, any open gap returns to general search with
the verified bound and incumbent. Both CPU decompositions have
[public examples and independent checks](../benchmarks/milp-17.md).

### Matching lower bounds

For a binary minimization with zero offset and unit switch costs,
[the matching pass](../src/pdlp/milp/matching.rs) tries to prove that a
verified incumbent costing `k` needs all `k` units of cost. It runs
before the first LP for costs between 2 and 16. Each assignment row
requires exactly one choice. A capacity row of the form
`sum(choices) <= switch` forces any selected choice to pay for
the switch and prevents two distinct choices from sharing the slot.

One switch proposes a graph. Capacity rows are vertices and an
assignment using two of those rows is an edge. An iterative depth-first
search splits this graph at bridges. On a block with at most 32 vertices
and 32 edges, a bit mask records the conflicts of each edge. Try to
color the edges with `k - 1` colors, taking the edge with the fewest
available colors first. Unused colors are interchangeable in this
relaxation. The pass shares a budget of 100,000 search steps across
blocks. Exhausting the budget gives no proof.

If a block cannot be colored, recheck every proposed conflict against
**all** pairs of alternatives in the original rows. They must be
distinct columns, and alternatives using the same switch must share
a capacity row. Thus any solution using fewer than `k` switches would
color this block by assigning the switch of each chosen alternative
to its edge. No assumption about identical switch layouts is needed.

The matching interpretation follows the edge-coloring discussion in
Desrosiers et al., *Branch-and-Price*, Example 2.3 and p. 518.
The local conflict check is specific to jkopt. A [separate enumeration](../scripts/check_matching_proof.py)
replays one [public benchmark proof](../benchmarks/milp-16.md)
from the input constraints without calling the solver.

### Structural MILP presolve

Before the general CPU tree, [presolve](../src/pdlp/milp/reduce.rs)
scans the sparse rows up to eight times. On an upper side, the minimum
box activity bounds the available slack. An integer variable can move
at most `floor(slack / |a|)` steps from its minimizing endpoint.
The lower side works in reverse. Directed arithmetic rounds slack and
step counts outward. A row drops out when the entire box satisfies it.
Conflicting boxes go back to the original proof path.

For a one-sided row `ax ≤ u`, let `A` be its maximum box activity.
In distances from the maximizing corner the row requires
`sum |a_j| d_j ≥ A − u`. Each integer distance is zero or at least
one. Capping its coefficient at an upper bound on `A − u` preserves
every feasible integer point while tightening the LP. Continuous
coefficients stay unchanged. Lower sides use the same argument after
negation.

The solver builds at most one compressed CSR model. It requires exact
shifts of row bounds and the objective offset. It remaps integer columns,
charges setup time to the solve, and checks the expanded incumbent and
objective on the original model. The reduced problem can expose an
independent capacity solver. Tiny problems and some nonnegative-cost
integer models keep their original supports for specialized searches.
Neighborhood searches and searches with prior pricing work or an
incumbent skip compression.

### Cardinality rows and infeasible subtrees

The [cardinality pass](../src/pdlp/milp/cardinality.rs) recognizes rows of
2 to 64 binary variables with equal absolute weights. Rewriting each
`−x` as `(1−x)−1` gives an integer interval for the number of true
literals. When the fixed literals already reach the upper limit, every
free literal must be false. When the lower limit requires all remaining
literals, every one must be true. Up to four sweeps tighten a copy of
the child bounds before reoptimization. A parked sibling retains its
own bounds.

When all rows qualify, a [packed search](../src/pdlp/milp/cardinality/packed.rs)
can prove a solution before the first LP. It accepts 16 to 128 binary
columns, more rows than columns, at most 4,096 rows and integral costs
of magnitude at most `2^40`. Each node stores two bit masks for fixed
columns and ones. The cost of fixed deviations from the cheapest box
corner bounds all completions. If every completion satisfies every row,
the cheapest remaining bits attain the bound. A proof requires a complete
search and a solution checked on the input. After `2^23` row visits or
a fifth of the time limit the solver falls back to the usual search.

On eligible general trees the [conflict pool](../src/pdlp/milp/nogood.rs)
uses a verified infeasibility ray to find a small set of incompatible
integer bounds. Every feasible pair of variables and row activities
satisfies `yᵀ(z − Ax) = 0`. Start with a lower enclosure of the left
side over the root box. Restore individual integer bounds in decreasing
order of their guaranteed gain. Only a strictly positive lower bound
within eight such changes justifies a conflict. The pool retains at
most 64 conflicts. If all but one term hold, the last one must be
false. If all hold, the child needs no LP solve.

### Root cuts and primal heuristics

The [MIR separator](../src/pdlp/milp/mir.rs) runs at the root of eligible
general models while the LP objective rises. A round stalls when it adds
less than a thousandth of the gain since the first round. Separation stops
after three stalled rounds, 50 rounds or a fifth of the time limit. Each
round keeps every exact MIR cut and adds up to 100 other cuts in
order of efficacy, skipping any whose cosine with a cut taken exceeds 0.9.
When separation ends, cuts whose activities are basic leave the LP. Their
prices are zero, so the root basis and objective stay the same.

The first round skips rows whose integer variables are already
integral. In pure integer trees using reliability branching with a
root domain wider than one, later rounds count these rows against
the 64 eligible row sides without rounding them. This keeps the
prefix stable as the fractional solution changes. The search applies
the same policy before each relaxation, including after appending
cuts. These trees update dual steepest-edge weights after primal
pivots and keep the original costs through stalls. Other trees keep
skipping integral projections throughout separation. The
repeated-basis safeguard remains active in both modes. These
choices affect search order and can change the size of the tree.
See the [paired proof replay](../benchmarks/pareto.md#integer-pricing).

Alongside complemented MIR, [flow covers](../src/pdlp/milp/mir/flow.rs)
use nonnegative flows with bounds `fᵢ ≤ uᵢ zᵢ`, where a switch can
be a binary variable or its complement. For a subset with capacity
`sum fᵢ ≤ b` and excess `λ = sum uᵢ − b > 0`, add
`sum max(0, uᵢ − λ) (1 − zᵢ)` to the left side. If any positive
term applies, the corresponding missing flow covers at least the
excess plus that term. Every other term is at most its missing capacity.
Otherwise the original inequality suffices. This argument also permits
shared switches. The separator rounds capacities and excess up and
the added weights down.

When MIR and flow covers find nothing, [implied bounds](../src/pdlp/milp/mir/implied.rs)
fix a binary switch at each endpoint in turn. The slack above the
minimum row activity bounds a second variable at each setting. Given
upper bounds `U₀` and `U₁` on that variable or its negative `w`,
`w + (U₀ − U₁) z ≤ U₀` holds at both settings. The slope rounds down
because the switch is nonnegative.

When these passes find no cut, [lifted covers](../src/pdlp/milp/mir/cover.rs)
can separate a signed capacity inequality. Substituting the least possible
contribution of each nonbinary term and complementing negative literals
leaves nonnegative weights. A set of literals heavier than the capacity
cannot all be selected. The separator uses fractional values to choose
a cover, then lifts additional literals using the minimum weight for
each attainable score. Lower weight estimates and an upper capacity
estimate make rounding conservative. Input rows are limited to 256 terms.

If lifting finds no violated cover, the solver looks for
[odd cycles](../src/pdlp/milp/odd_cycle.rs) among fractional choices.
A choice can mean either `x` or `1 − x`. Two choices conflict when
the lower bound on their combined weight exceeds the upper bound on
capacity. Multiple-choice models use the same search on conflicts
from probing once clique cuts stall.

A breadth-first search joins equal-depth neighbors through their first
common ancestor. On a cycle of length `2k + 1`, summing the edge
inequalities counts each choice twice. At most `k` choices can hold.
The solver skips cycles that repeat a column and adds only violated
inequalities. Each pass considers up to 65,536 edges, limits cycles to
31 vertices and returns at most 32 cuts. It can miss violated cycles.

The exact pass uses rows with small integral coefficients and small
integral endpoints. It can skip an unsupported row without affecting
feasibility.

For a row with nonnegative variables after translation or complementation,
write the right side as `d q + r` with `0 < r < d`. The transformed right
side is `q (d-r)`. For an integer variable with coefficient `d k + s`,
`0 ≤ s < d`, its transformed coefficient is
`k (d-r) + max(0, s-r)`. A continuous coefficient `a` becomes `min(0, a)`.
All divisions use Euclidean remainders, including for negative coefficients.

The Gomory pass takes a fractional basic integer and uses a row of the
inverse basis to select multipliers. Rounding those multipliers changes
the strength of a cut. Its validity follows from rebuilding an identity
`sum_i q_i (A_i x − activity_i) = 0` with integer multipliers. The separator
applies MIR to that identity and substitutes the row activities back out.
It uses bounded i128 arithmetic and only emits exactly representable
coefficients. The seeded tests enumerate the endpoints of each feasible
continuous interval for every binary assignment.

[Complemented MIR](../src/pdlp/milp/mir/aggregate.rs) follows Marchand and
Wolsey. It starts from the tightest rows and adds up to five more rows to
cancel continuous columns strictly between their bounds. Each continuous
column is replaced by its nearest simple bound or by the slack of a
two-column row that bounds it through an integer column. Divisors come from
the coefficients of integers strictly inside their domains, then halved up
to three times. Complementing such an integer is kept when it raises the
estimated efficacy. Floating-point values only make these choices.

The chosen cut is derived again with enclosures of the exact values.
Error-free transformations detect exact sums, products and quotients, and
an inexact result widens by one ulp. Coefficients of the nonnegative
transformed variables round down and right sides round up. An inexact
coefficient of an original column takes one end of its enclosure, and the
width times the column's bound moves into the right side. Coefficients
below a millionth of the largest leave the cut through their bounds. A
seeded test checks every cut at each vertex of the continuous slice for
every integer assignment.

The [implication aggregator](../src/pdlp/milp/links.rs) uses the fact that
a binary trigger requiring all members of a group also implies each member
individually. If several triggers imply the same variable and a packing
row permits at most one trigger, their sum is bounded by that variable.
The [conflict graph](../src/pdlp/milp/conflict.rs) also records incompatible
pairs whose combined weight exceeds a nonnegative packing row's capacity.
Wordwise intersections operate on contiguous u64 arrays.

For eligible binary models, the [feasibility pump](../src/pdlp/milp/neighborhood.rs)
alternates rounding and minimizing distance to a binary target. With an
incumbent, RINS fixes decisions shared with the LP relaxation. Local
branching limits the Hamming distance from the incumbent. A pass can
request up to 32 auxiliary LPs within a tenth of the remaining time.
On every model with an incumbent, [RINS as a sub-MIP](../src/pdlp/milp/rins.rs)
fixes the integer columns whose node LP value matches the incumbent
within 1e-6. With at least 30% fixed and one integer column free, it
drops the fixed columns, moves their activity into the row bounds and
runs this search on the rest, starting from the incumbent. The sub-MIP
gets a twentieth of the remaining time and nodes, at most 500 nodes and
at least 50 or it does not run. It runs no improvement searches of its
own. The first runs at the first fractional node with an incumbent,
normally the root after cuts.
The next waits 500 nodes, and each failure doubles the wait. Its nodes
and iterations count toward the search limits, and its point must pass
the candidate check on the full problem.
On wide exact covers of at most 128 rows, a [beam search](../src/pdlp/milp/partition/beam.rs)
retains up to 256 partial partitions ranked by reduced cost and an estimate
of the cost of covering the remaining rows. These searches supply checked
incumbents only. Failure to find a point never closes a node.

### Parallel probes and packed relaxations

[Reliability branching](../src/pdlp/milp/branching.rs) learns the objective
change per unit branch distance for each direction. For directions with
fewer than two observations, the solver can try both children of up to
three candidates. Each trial gets at most 48 iterations. After the
initial 24 probes, the solver permits two more for every 32 decisions
with multiple candidates and an incumbent while the allowance is empty.
This reserves work for finding a first point and prevents cut rounds,
probes or sub-MIP nodes from replenishing the parent allowance.
Each probe has a private simplex state initialized from the
parent basis. Results enter the pseudocosts in candidate order, and all
work counts toward the shared search limits. Pseudocosts use changes
in LP objectives and guide the choice of variable. See also the strong
branching discussion in Desrosiers et al., *Branch-and-Price*, p. 500.

For a cold search with at most 24 fractional candidates, the solver
checks the splits in sequence. It stops when the two independently
verified child bounds close the gap to a feasible point. This saves
LPs near an integer solution. Larger sets still allow up to six
simultaneous probes. Warm searches keep their full batch so that
later solves can reuse enough observations in both directions.

A probe can leave fractional flows around a circuit even after the
quantities paid for have settled. If nearest rounding fails and all
fractional integer variables have zero price and lie between zero
and one, the solver can retry with those uses removed. It records
at most 16 changes to reuse the same point buffer. Both attempts
must pass the original feasibility and objective checks.

For each split the smaller of the two independently checked child
bounds also bounds the parent. An unchecked side contributes negative
infinity. A verified infeasibility ray contributes positive infinity
and forces the other side. The search applies all such implications
together, saving the previous intervals for backtracking. If both
sides of a split are infeasible, the parent closes immediately.

For the chosen split, keep the individual probe bounds as well.
The first child inherits the larger of the parent bound and its own
checked bound. Its sibling stores the corresponding maximum for the
opposite direction. An incumbent found below the first child may then
close the sibling before its LP starts. Unprobed directions inherit
the parent bound alone.

On eligible models with at least 2,048 columns and at least eight
times as many columns as rows, the search can save the parent basis
for a pending sibling. It stores basic indices, edge weights and row
and column statuses. Restoring them requires refactorization. Limiting
snapshot depth keeps the saved data within 4 MiB. Deeper branches use
the current basis. On wide matrices, simplex can collect the
nonzero entries of an inverse row even when the basis solve is dense.
A sparse transpose solve supplies its sorted row indices directly.
For at least eight columns per row and 2,048 total entries in the
price vector, reusable bits mark each affected column. Traversing
the bits in order avoids sorting duplicate indices. If row indices
and their matrix entries exceed twice the usual sparse limit, simplex
switches to dense pricing. A short forward solve can also retain its
nonzero indices to limit the next feasibility check.

The separate [relaxation_batch API](../src/pdlp/milp/batch.rs) builds a
sparse direct sum for the continuous solver. For k boxes the index of
variable j in lane l is `j*k+l`. Rows follow the same rule. This lets
the existing GPU kernels operate on many small LPs together. The matrix
has k copies of each nonzero. There is one objective and one convergence
test for the whole batch. Infeasibility of a single lane can make the
combined LP infeasible. Individual lanes need their own bound checks
before any pruning. The general MILP search uses CPU simplex for probes.

## How a PDHG solve flows

1. `Solver::new` scales the matrix once (geometric mean, then Ruiz, then
   Pock-Chambolle, then scalar bound and objective normalization). It
   sets the step size and loads the scaled matrix into an engine chosen by
   `Settings::device` and `Settings::precision`. For linear objectives,
   power iteration estimates the largest singular value. At 500,000 or
   more constraint nonzeros, it gets 64 passes instead of 5,000. On
   exhaustion the solver uses one, an upper bound from the final scaling
   pass. If `r` and `c` are the absolute row and column sums before that
   pass, Cauchy-Schwarz gives
   `(Σⱼ aᵢⱼ xⱼ / √(rᵢ cⱼ))² ≤ Σⱼ |aᵢⱼ| xⱼ² / cⱼ`.
   Summing over nonempty rows proves the bound. Cone blocks use a
   common row divisor at least as large as each individual divisor.
2. For LPs, `Solver::solve` first propagates bounds and sets isolated
   variables to their best finite endpoints where possible. A verified
   contradiction or an already optimal center ends the solve at iteration zero.
3. Otherwise the session *recenters*: it hands the engine the problem vectors
   shifted by the center, and the engine starts a correction at zero.
4. The engine advances a batch of reflected Halpern PDHG steps and returns
   three scalars that describe how far the last step moved.
5. The session reads the candidate correction, adds it to the center in `f64`,
   and measures the result against the original problem. It then stops,
   continues, or restarts. A restart moves the center to the candidate, adapts
   the primal weight, and goes back to step 3.

A quadratic gradient limits the primal step and uses Halpern anchoring without
full reflection. Cone blocks use a common row scale so equilibration preserves
the cone. The dual step projects the full affine-cone multiplier before
returning a correction to the center. On a single GPU the scaled Hessian
uses the same segmented CSR products as the constraints. A separate
gradient launch reads the old iterate before the primal update.
[Short cones and box rows](../src/pdlp/gpu/cones.rs) share one launch.
Each cone with at least 1,024 tail coordinates gets a 128-lane workgroup
up to the portable dispatch limit of 65,535 groups. Extra cones stay on
the scalar path. Each lane gathers a strided subset of the tail. A maximum
reduction provides the scale for a second reduction of squared ratios.
All lanes reach every barrier, including those in partial tiles. The
projection adds no host readback.

A Lorentz boost can mix compatible free variables to balance a cone.
Rebalancing waits for the iteration count to double. Solves with a
time limit also wait until elapsed work covers the setup cost. Without
a deadline, slow setup cannot postpone a boost.
PDHG skips the boost search entirely for LPs and QPs without cones.
If a transformed coefficient or offset overflows during setup, it uses
the original coordinates. For `f32` cones with tolerance below `1e-6`,
a restart can switch to an `f64` CPU correction when the worst residual
is at most `1e-5`. With a boost, a primal residual at most `1e-5` also
allows the switch since the inverse map can amplify dual roundoff.
The next solve starts on the requested device.

`Solver::new_direct` builds a sparse quasi-definite system for ADMM. Its
factorization depends on the matrix, the Hessian, and the penalties chosen
at construction. Bounds and linear objective updates reuse the factorization.
Quadratic equality rows can receive a higher capped penalty according to
their Ruiz scale. These weights stay fixed across bound updates.

For [weighted convex regression](../src/pdlp/direct/regression.rs),
a positive diagonal Hessian, free variables and nonnegative consecutive
second differences allow a structured solve. Between knots, the solution
is a straight line. Only adjacent knots share samples, so the normal
equations for their heights are tridiagonal. Double integration of the
gradient recovers multipliers with zero endpoints on each segment.
Negative prices suggest split points. Decreasing slopes cause knot
removals. This trial has at most 48 passes. Every candidate, including a
warm start or fallback, must pass KKT checks and agree with the objective
on the lower convex hull and the dual Lagrangian estimate. These are
floating-point checks. The benchmark also uses an independent rational
verifier for the identity-Hessian cases.

For other QPs, `Solver::new_direct` can try one interior refinement after
a penalty change and 1,024 iterations if the cached factor contains at
most 3,145,728 numeric values. The trial shares the solve budgets and
can consume up to half the time limit including elapsed time. Convex
regression can attempt refinement at 128 iterations even without a
penalty change.

With `direct`, [automatic QP selection](../src/pdlp/auto.rs)
can try a structured solve before building an ADMM factor. With at
least 128 iterations available and at most eight variables and eight
rows, a [dense active-set trial](../src/pdlp/auto/tiny.rs) can follow
the specialized reductions if none spent an iteration or returned a
point. It starts with equalities and fixed variables. For coordinates
with no curvature it can also try a finite side in the direction of
decreasing cost. Each solve adds a violated side or drops a side
with a wrong-sign multiplier, or proposes a point for the original
KKT checks. A small pivot, failed check or unresolved active set
leaves the remaining budget to ADMM. The trial charges at most
`2n + 1` solves for `n` variables.

For a [cold predictor-corrector trial](../src/pdlp/boost.rs), it requires
at least 128 allowed iterations, 32 to 4,096 variables, at least
one row and bounded matrix sizes. The model must mix equality and
inequality rows or have at least 256 variables and more stored Hessian
entries than variables. If no earlier attempt used iterations or
returned a point, the cold path tries a band fit first. The interior
trial gets half the iteration limit and three quarters of the time
limit measured from the start of the solve. If the point fails the
original checks, ADMM can use the remaining budget.

[Constraint assembly](../src/pdlp/direct/interior.rs) counts finite
sides and reserves compressed sparse row storage before copying the
sorted columns. Polishing represents an equality once. Phase I keeps
both sides and appends the common violation variable to each row.
Newton steps reuse rejected primal and dual buffers while keeping
the best point separate.

The first QP trial adjusts starting margins using the bound scale,
scaled Hessian magnitudes and stored entry count. A retry can
normalize curvature. With the standard trial factor budget and at
most 4,096 variables, the centering floor drops from 0.02 to 0.005
if the scaled Hessian stores at least half as many entries as variables
but fewer than one per variable on average, all below 1,000 in absolute
value. Phase I retains a zero floor. These [empirical choices](../benchmarks/pareto.md#sparse-constraint-setup-and-centering)
leave the acceptance checks unchanged.

For a zero primal start at the 0.1 margin, the solver uses a slack
floor of 0.05 and a price floor of 0.15 when the same size and entry
count conditions hold and the scaled peak is in [100, 1000). The
count includes both halves of the symmetric Hessian. These thresholds
reuse the centering and starting scale heuristics. The floors reduce
the slack-to-price ratio on sides pinned at both minima. On sides
with large initial slack, raising the price can increase initial
complementarity. Phase I and fixed rows are unaffected.

In [the QP corrector](../src/pdlp/direct/interior.rs), a nearly
full affine step can signal that centering would delay convergence.
With nonzero curvature outside Phase I, require mean complementarity
below `1e-3` in scaled units, both affine step limits at least 0.99
and predicted mean complementarity below 1% of its current value.
Then use the cubic centering rule without a floor. If both corrected
step limits also reach 0.99, test a fraction of
`1 - sqrt(f64::EPSILON)` of each feasible step. Use it only when the
resulting mean complementarity is positive and below the same 1%
threshold. Otherwise retain the usual 0.995 fraction. This test
reuses the computed directions and needs no additional factorization.
It estimates only complementarity. The ordinary checks in
original coordinates still determine acceptance.

During an ordinary QP trial, the Newton solver normally starts
refining directions against the unshifted equations below mean
complementarity `1e-3` for factors within the standard budget.
With the sparse update pattern, the standard trial budget, at most
4,096 variables and between 0.5 and 2 stored Hessian entries per
variable on average, it waits until below `1e-6`. This avoids two
direction checks on early steps. With the same pattern and budget,
a nonempty Hessian averaging fewer than 0.5 entries per variable
also qualifies from 512 variables upward. In this last case, if
the first acceptable point has a worst residual above 1% of the
trial target, the solver can take one more Newton step. It keeps
the smaller worst residual and charges the step to the same budget.
Phase I still refines throughout.

For general QPs that start with the cached ADMM factor, the solver
can also try a predictor-corrector solve with the scaled Hessian.
Ordinarily it waits at least 128 iterations, limits numeric Newton factor
values to 24 MiB and allows the trial up to half the solve time including
elapsed time.

An automatic QP solve with no prior iterations can also try Newton
at a check between iterations 64 and 127 when the largest KKT error
exceeds four times the square root of the requested tolerance.
This empirical shortcut requires at least 128 allowed iterations,
8 to 1,024 variables, fewer than 1,024 total row and variable bounds
and the standard trial factor budget. It excludes the regression fit.
The shortcut uses the same single trial and fallback budget. See the
[measured tradeoffs](../benchmarks/pareto.md#qp-accuracy).

When the ADMM factor already exceeds that size and the Hessian is diagonal,
the trial can start after 32 iterations and run until 90% of the time limit.
It allows up to 1.25 times the cached factor entries, capped at 128 MiB of
additional numeric values. Index arrays and workspaces use extra memory.
For these large factors, refinement against the unshifted equations waits
until near complementarity. The trial stops at the requested tolerance.
Time checks occur between steps, so one factorization can exceed the
remaining time. All attempts debit the same iteration count. If the
original-unit check fails, ADMM resumes from its prior state.

At LP restarts the session tests the change in the center as an estimate of
the minimal displacement vector. A dual ray must separate the row box from
the image of the variable box. The verifier can replay outward-rounded bound
propagation to bound otherwise free columns. A primal direction must improve
the objective, respect every recession bound and have a feasible base point.
Both tests use the original LP in `f64` and run independently of the optimality
tolerance. Presolve repeats after updates so derived bounds never persist.

With `direct`, PDHG can try one primal-dual interior point solve at an LP
restart after 64 iterations. A session that has already restarted can try
at its first restart on the next solve. This helps when the active bounds
keep changing. The solver scales variable bounds along with row bounds
and represents an equality with one free multiplier. It reuses the sparse
LDLᵀ ordering across steps and reduces primal regularization as coordinates
grow. If a factorization fails, it retries with the original uniform shift.
Each step computes the matrix product and transpose product together in
one pass over the rows. During polishing, iterations refine the Newton
directions against the unshifted equations only when mean complementarity
falls to the square root of machine epsilon. Phase I refines throughout.

An interior point must meet the tighter of the requested tolerance and
`1e-6` in original units. The solver then estimates the active bounds by
comparing scaled slacks with their multipliers. It fixes variables on those
bounds, zeros inactive row prices and factors the system on the remaining
variables and active rows. Separate solves for primal and dual corrections
reuse this factor. Only improvements in the largest original-unit residual
replace the saved point. Both polishing stages skip factors that would
require more than 16 MiB of numeric values each.

If PDHG continues, a stable active set permits the same correction.
A persistent large gap can trigger a Phase I solve that relaxes all
inequalities by a shared variable and tests the resulting multipliers as
a certificate.

An LP that passes the ordinary PDHG checks can still have a gap above the
requested tolerance when normalized by `1 + max(|primal|, |dual|)`. With
`direct`, the solver saves that point and allows up to one eighth of the
completed iterations, capped at 2,048 extra steps, to meet this stricter
target. The original time and iteration limits still apply. On reaching
a limit the solver returns the saved point. An optimal starting point
still takes zero iterations.

A grid splits the scaled matrix into rectangular tiles. Each column of GPUs
sums its partial Aᵀy products before primal projection. Each row sums its Ax
products before dual projection. NCCL performs these reductions on one node.
Movement norms count each replica once, while the cross term sums every tile.
The CPU simulator uses the same tiles and reduces each product before projection.

Three properties follow from this split.

- **Any precision can reach tight tolerances.** The engine only ever represents
  a correction, so its rounding error scales with the correction, which shrinks
  as the solve converges. A restart is also a step of iterative refinement.
- **The engine interface is three methods.** `recenter`, `advance` and
  `read_candidate`. Warm starts and data updates never reach the engine. They
  change the center or the problem, and the next solve recenters.
- **An engine waits for its device in one place.** `advance` returns a
  future, because a browser cannot block while a GPU reads back.
  `Solver::solve_async` awaits it, and `Solver::solve` runs that to completion
  on the calling thread. A CPU engine returns a future that is already
  complete.

## Devices

Both engines take the same steps. On the Netlib set they agree on the
iteration count for 71 of the 88 instances that both solve in `f32`.

**CPU.** A step is two passes, one over the variables and one over the rows,
each reading the product it needs straight from CSR. With the `threads`
feature a pool splits each pass into one contiguous block per thread. The split
is fixed, so a solve is reproducible for a given thread count, and one thread
takes exactly the steps of the build without the feature.

**GPU.** The kernels in [`pdlp::gpu`](../src/pdlp/gpu.rs) follow three rules
that the CPU engine does not need.

- *At most seven buffers per kernel.* WebGPU guarantees eight storage buffers
  per shader and CubeCL uses one for scalars. The problem vectors are
  interleaved for this, and the step that records a candidate is split in two.
- *One synchronization per batch.* Plain steps only queue work. The last step
  of a batch reduces its movement on the device and reads those sums and the
  candidate back together. Waiting for the device costs about a third of a
  millisecond on Metal and tens of milliseconds in a headless browser,
  whatever the size of the read.
- *No long rows.* A kernel gathers each row in one thread, so a step would
  take about a microsecond per nonzero of the longest row. A matrix with a row
  over 128 nonzeros is cut into segments of the square root of that length.
  One kernel forms the segment products and the step kernels add them.

The single-device engine pairs an epoch's initial movement measurement
with up to eight following steps, bounded by the check interval and
remaining budget. It retains the initial reduction roots on the device.
One readback delivers both sets of scalars and the final candidate. The
host reuses correction vectors and residual products across solves.

Reductions on the GPU accumulate in the working precision. The session only
uses them to decide restarts. Everything it reports is recomputed in `f64` on
the host.

## Invariants worth knowing

- A `Solution` always carries residuals computed in `f64` by
  [`kkt::evaluate`](../src/pdlp/kkt.rs), whatever engine produced the point.
  Each row contributes the larger of its violations at `x` and at `x`
  clamped to the variable bounds. All models require each scalar row and variable
  bound to pass on its own scale, `1 + |bound| + Σⱼ |aᵢⱼ xⱼ|`. This keeps
  an unrelated large right-hand side from hiding an infeasible row.
  Each cone also contributes its distance divided by one plus its offset norm.
  When only the local feasibility test fails on a CPU QP, PDHG can try a
  single repair with the current prices. It spends up to 256 row sweeps,
  capped at a quarter of the iterations already spent and the remaining budget.
  Each sweep counts as one iteration. Only a full KKT check can accept the repair.
  For a QP, the gap numerator sums absolute complementarity terms.
  A multiplier on an absent bound contributes its absolute product with
  the priced activity.
- Multipliers follow the Lagrangian `cᵀx − yᵀAx`. Reduced costs are `c − Aᵀy`.
  For a minimization problem a positive multiplier marks a row at its lower
  bound. Maximization problems are solved as the negated minimization and the
  signs are restored on the way out.
- A row whose activity lies strictly inside its bounds gets a multiplier of
  exactly zero from the engine.
- PDHG keeps its center and adapted primal weight. Simplex keeps its basis.
  Solving again resumes, and solving after `set_objective`, `set_row_bounds` or
  `set_var_bounds` warm starts.

## What is not here yet

- Derivatives cover LPs, QPs and quadratic layers. Conic solutions have none.
- Certificates and presolve cover LPs only. A solver that cannot verify a
  witness can still reach a limit.
- Multi-device execution is confined to CUDA on a single host.
- The final convergence check still computes `Ax`, `Aᵀy` and, for QPs,
  `Qx` on a single host thread in `f64`.
- GPU grids support linear PDHG only. CPU thread pools also support MILP probes.

## Where to check a change

| Change | Check |
| --- | --- |
| Anything | `mise run check` |
| The iteration, restarts, scaling, or the primal weight | `cargo bench --bench netlib -- --tier 1` in both precisions and at `--tolerance 1e-8`. Solved counts and iteration counts are deterministic. Compare them before timing anything. |
| The GPU engine | `cargo test --features wgpu`, which compares its steps with the CPU engine, then `cargo bench --bench netlib --features wgpu -- --tier 2 --device wgpu --precision f32 --time-limit 60`. Its solved set and most iteration counts should match the CPU in `f32`. |
| Speed on a device | `cargo bench --bench assignment --features wgpu,threads -- --devices cpu,cpu:8,wgpu` |
| The browser build | `scripts/build_web.sh`, then load `examples/web/bench.html` over HTTP. |
| Simplex | `mise exec -- cargo test --locked --test simplex` and the [simplex comparison](../benchmarks/netlib.md#simplex). |
| Derivatives | `mise exec -- cargo test --locked --features direct --test sensitivity`, which compares both modes with finite differences. |
| The C interface | `mise run check-c` |
| Warm starts or data updates | `cargo bench --bench mpc` |
| The MPS reader | `cargo bench --bench netlib -- --tier 2`, which parses all 91 files and compares objectives with HiGHS references. |

Benchmark inputs, conventions and recorded results are described in
[`benchmarks/README.md`](../benchmarks/README.md).
