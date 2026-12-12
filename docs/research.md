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
- This layer supports free variables, diagonal positive curvature and
  first-order gradients. Negative site values can represent net exports.
  It cannot enforce nonnegativity, integer choices or general inequalities.
- For this single sum, the correction has a closed form proportional to
  `1 / Dⱼ`. Use that as a baseline. For a small fixed matrix and only
  cost and target gradients, compare against [cached PyTorch
  Cholesky](../benchmarks/README.md#pytorch-layers). jkopt is useful when
  you need a sparse representation, trainable shared coefficients, mixed
  hard and soft rows or residual checks. Time your own forward and backward
  passes, especially when optimizer updates invalidate the factor every step.
