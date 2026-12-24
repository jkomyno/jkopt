# Learning which forecasts to trust

Suppose four sites report noisy estimates of their net energy use. A separate
meter supplies a reliable total. If the estimates sum to 42 and the meter
reads 40, how should we distribute the correction of −2? Subtracting 0.5
from every estimate is feasible. It can also make the best estimates worse.

The [experiment](../examples/reconcile.py) learns one positive penalty per
site from historical labels. A large penalty protects that site's estimate.
The optimizer inside the model enforces the known total on **every** prediction.
The outer optimizer, Adam, learns the penalties by minimizing prediction error.

## Run it

From the [configured checkout](../CONTRIBUTING.md#set-up-development), run
the following commands on macOS or Linux. The first builds the wheel and
runs the CPU tests and examples. The second repeats the experiment with
a seed you can change.

```sh
mise run check-python
.cache/pytorch/bin/python examples/reconcile.py --seed 42
```

If you already have a CUDA-enabled PyTorch environment, install jkopt from
this checkout into it and use that environment's Python for both commands.

```sh
mise exec -- /path/to/venv/bin/python -m pip install .
/path/to/venv/bin/python examples/reconcile.py --device cuda
```

## Put a solve in the training loop

For each batch row, the forecast is `p`, the meter reading is `b`, and the
shared penalties are `D`. Minimize `½ Σ Dⱼ (xⱼ − pⱼ)²` subject to `Σ xⱼ = b`.
Expanding the square gives linear costs `−D * p`. The omitted constant
doesn't change the minimizer. This is the core of the example.

```python
import torch
from torch import nn
from torch.nn.utils import parametrize
from jkopt import QuadraticLayer

project = QuadraticLayer(
    row_ptr=torch.tensor([0, 4]),      # one constraint, four stored entries
    col_idx=torch.arange(4),
    values=torch.ones(4),             # sum the four sites
    curvature=nn.Parameter(torch.zeros(4)),
    compliance=torch.zeros(1),        # enforce an exact total
).double()
parametrize.register_parametrization(project, "curvature", nn.Softplus())
optimizer = torch.optim.Adam(project.parameters(), lr=0.1)

def train_step(forecasts, totals, labels):
    optimizer.zero_grad()
    costs = -project.curvature * forecasts
    reconciled = project(costs, totals)
    loss = (reconciled - labels).square().mean()
    loss.backward()
    optimizer.step()
    return loss.item()

p = torch.tensor([[8., 9., 11., 14.]], dtype=torch.float64)
b = torch.tensor([[40.]], dtype=p.dtype)
labels = torch.tensor([[8., 9., 11., 12.]], dtype=p.dtype)
print(train_step(p, b, labels))
```

The implicit backward pass accounts for both appearances of the learned
penalty, in the quadratic term and in the costs. The script checks one
derivative with central differences before training. Replace `forecasts`
with `predictor(features)` and include the predictor's parameters in Adam
to train the network too. See [the predictor example](../examples/train_layer.py).

## Compile a training objective

On PyTorch 2.15.0, wrap the computation that maps a batch to its loss.
Use the same `project`, `optimizer` and data from the preceding example.
Keep the parameter update and logging outside the compiled function.

```python
def objective(forecasts, totals, labels):
    costs = -project.curvature * forecasts
    return (project(costs, totals) - labels).square().mean()

compiled_loss = torch.compile(objective, fullgraph=True)
optimizer.zero_grad()
loss = compiled_loss(p, b, labels)
loss.backward()
optimizer.step()
print(loss.item())
```

For an end-to-end example with a trainable predictor, run both commands
after `mise run check-python`. Each run starts at the same weights and
checks the allocation totals after every forward pass.

```sh
.cache/pytorch/bin/python examples/train_layer.py
.cache/pytorch/bin/python examples/train_layer.py --compile
```

The [registered operators](../python/jkopt/_compiled.py) keep numerical
checks and data-dependent iterations inside the solver. PyTorch captures
the surrounding tensor operations and calls the solver for both the forward
pass and the first-order adjoint. Inequality gradients use the binding rows
from their own forward pass. They still raise an error at ambiguous bounds.

Measure steady-state time separately from initial compilation. Compiled calls
copy the coefficients for backward and rebuild solver state, including any
Cholesky factor. Eager execution can benefit from warm starts and cached
factors. For frozen equality problems, create `project.fixed()` before
compiling if the [fixed projection tradeoffs](#when-geometry-stays-fixed)
suit your workload.

## Learn from sensitivities

Suppose a simulator tells you how a score changes when you add one unit of
capacity, but never exposes the individual allocations. The
[sensitivity example](../examples/sensitivity.py) learns the positive
curvatures of a four-site allocation model from 64 such responses. It tests
on 32 unseen score vectors.

```sh
.cache/pytorch/bin/python examples/sensitivity.py
# On a CUDA installation
python examples/sensitivity.py --device cuda
```

The key operation in eager mode is

```python
x = project(costs, totals)  # totals.requires_grad is True
response, = torch.autograd.grad((weights * x).sum(), totals, create_graph=True)
loss = (response - observations).square().mean()
loss.backward()
```

The last call differentiates the marginal response with respect to the
trainable coefficients. The example checks a mixed derivative by finite
differences before Adam runs. For held-out evaluation it measures the
change in allocations from two actual solves. Uniform curvature gave
mean squared error 0.05305 and learned curvature gave 0.00000831 on
both the M1 Pro and H100 in double precision.

This requires a locally unique, well-conditioned solution. Inequality
derivatives assume the binding rows stay fixed. A change of active set
can make the derivative undefined. Use eager execution or capture the forward
with `torch.compile(layer, backend="eager", fullgraph=True)`. Call
`torch.autograd.grad(..., create_graph=True)` outside the compiled
function. This keeps the backward in eager autograd, which reuses the
coefficient snapshot and active set from that forward. In PyTorch 2.15.0,
the default Inductor backend and `aot_eager` reject double backward.

## What to measure

Each run generates 512 training examples and 256 independent test examples.
It samples totals first, generates individual values that sum to them and
adds independent noise with standard deviations 0.1, 0.25, 0.6 and 1.2.
The model gets the aggregate at prediction time. Only the evaluation code
uses individual test labels. All methods see the same forecasts.

These are mean test RMSEs over five CPU runs with 80 Adam steps each.
The last column is the worst absolute total error across the five runs.

| Method | Mean test RMSE | Max total error |
| --- | ---: | ---: |
| Raw estimates | 0.6743 | 4.87 |
| Uniform correction | 0.5814 | 1.43 × 10⁻¹⁴ or less |
| Learned correction | 0.4041 | 1.43 × 10⁻¹⁴ or less |

For seed 42 the learned layer assigned 74.5% of the adjustment to the
noisiest site. For a discrepancy of −2 that site absorbs about −1.49.
Only the relative penalties matter here. Multiplying all four by the
same positive constant leaves the solution unchanged.

```sh
for seed in 42 44 46 48 50; do
  .cache/pytorch/bin/python examples/reconcile.py --seed "$seed"
done
```

## Adapt the study

- Supply forecasts and labels shaped `[batch, columns]` and independent
  measurements shaped `[batch, rows]`. Use one device and one floating dtype.
  A real deployment needs aggregates available at prediction time. Computing
  them from hidden labels would leak the answer.
- For several groups, store one CSR row per aggregate. Sort columns within
  rows and combine duplicates. Hard rows must be independent. Give a noisy
  aggregate positive compliance `Rᵢ` to penalize its squared residual by
  `1 / (2 Rᵢ)` instead of enforcing equality.
- Variables are continuous with positive diagonal curvature. Negative site
  values can represent net exports. For nonnegative values, use lower bounds
  as shown below. Integer choices are outside this layer's scope.
- For this single sum, the correction has a closed form proportional to
  `1 / Dⱼ`. Use that as a baseline. For a small fixed matrix and only
  cost and target gradients, compare against [cached PyTorch
  Cholesky](../benchmarks/layers.md#pytorch-layers). jkopt is useful when
  you need a sparse representation, trainable shared coefficients, mixed
  hard and soft rows or residual checks. Time your own forward and backward
  passes, especially when optimizer updates invalidate the factor every step.

## When decisions have capacity limits

The [allocation example](../examples/allocate.py) answers a different
question. How much of an extra unit of supply goes to site 0 when each
site has a capacity? Run `.cache/pytorch/bin/python examples/allocate.py`.
The layer projects three predicted allocations onto the following constraints.

| Rows | Matrix | Target | Inequality flag |
| --- | --- | --- | --- |
| 0 | One row of ones | Total supply | False |
| 1–3 | Identity | Each site's capacity | True |
| 4–6 | Negative identity | Zero | True |

Set compliance to zero on all seven rows. Pass a single Boolean vector of
row flags and one target vector per sample. In the first sample, forecasts
`[9, 3, −2]` and total supply 10 yield `[6, 4, 0]`. Site 0 is at its cap
of 6, so extra supply goes elsewhere. Raising its capacity by a small
amount increases its allocation by the same amount. The example checks
both derivatives. For the interior sample the three sites split extra
supply equally.

The active-set algorithm supports up to 512 rows and 1,048,576 dense matrix
entries on CPU or CUDA. Use `method="auto"`. It raises a runtime error
if it cannot verify a solution. At a change in binding constraints a unique
derivative may not exist. Backward rejects the batch if any sample has a
tight inequality with a near-zero multiplier. Inspect those samples
separately before interpreting sensitivities.

## When geometry stays fixed

For equality and soft rows, freeze the coefficients after training and
snapshot the projection for repeated inference or training an upstream model.

```python
project.requires_grad_(False)
fast = project.fixed()
with torch.no_grad():
    costs = -project.curvature * p
    torch.testing.assert_close(fast(costs, b), project(costs, b))
```

The snapshot works with changing costs and targets and supports gradients
through those inputs. It stores a dense matrix, uses PyTorch matmul precision
and does no per-batch residual or finiteness checks. Validate on your own
held-out inputs before switching. Changing the original layer leaves the
snapshot untouched. Rebuild it if any coefficient changes. Inequality
projections are piecewise linear and cannot use this shortcut.

For wide systems with few rows, `project.fixed(compact=True)` uses two
matrix products and a diagonal update. At 2,048 variables and one equality
it stores 4,097 numbers. The full projection would require 4,196,352 and
exceeds the workspace limit. The compact path requires a successful
Cholesky factorization.

For CUDA Graph replay, build the snapshot before capture, warm up on a
side stream and keep the input and output storage alive. Copy new data
into the same input tensors before replay. Batch shape, device and dtype
stay fixed. [The replay test](../python/tests/test_graph.py) captures a
forward pass and gradients for costs and targets, changes both inputs
five times and checks each replay against an analytic solution. The
iterative solver still performs host checks and cannot be captured this way.
