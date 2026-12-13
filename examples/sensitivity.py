"""Learn an allocation rule from marginal responses instead of allocation labels.

A simulator reports how a weighted KPI changes when a shared total increases.
Fit the projection's stiffnesses using that derivative, then predict responses
to unseen KPI weights. The optimizer needs a mixed second derivative.
"""

import argparse

import torch
from jkopt import QuadraticLayer


def train(device="cpu"):
    dtype = torch.float64
    rng = torch.Generator().manual_seed(71)
    weights = torch.randn(96, 4, dtype=dtype, generator=rng).to(device)
    shares = weights.new_tensor([0.1, 0.2, 0.3, 0.4])
    observed = weights @ shares
    total = weights.new_ones((len(weights), 1), requires_grad=True)
    costs = torch.zeros_like(weights)
    logits = torch.nn.Parameter(weights.new_zeros(4))
    projection = QuadraticLayer(
        torch.tensor([0, 4], device=device),
        torch.arange(4, device=device),
        weights.new_ones(4),
        logits.exp(),
        weights.new_zeros(1),
    )
    optimizer = torch.optim.Adam([logits], lr=0.1)

    def loss():
        projection.curvature = logits.exp()
        allocation = projection(costs, total)
        (marginal,) = torch.autograd.grad(
            (weights * allocation).sum(), total, create_graph=True
        )
        return (marginal[:64, 0] - observed[:64]).square().mean()

    # Check a mixed derivative before training.
    (gradient,) = torch.autograd.grad(loss(), logits)
    step = 1e-5
    with torch.no_grad():
        logits[0] += step
    plus = loss().detach()
    with torch.no_grad():
        logits[0] -= 2 * step
    minus = loss().detach()
    with torch.no_grad():
        logits[0] += step
    torch.testing.assert_close(
        gradient[0], (plus - minus) / (2 * step), atol=1e-7, rtol=1e-5
    )

    for _ in range(80):
        optimizer.zero_grad()
        (logits.grad,) = torch.autograd.grad(loss(), logits)
        optimizer.step()

    # The holdout is evaluated by changing the total, independently of AD.
    with torch.no_grad():
        projection.curvature = logits.exp()
        baseline = (weights[64:].mean(1) - observed[64:]).square().mean()
        x = projection(costs[64:], total[64:])
        y = projection(costs[64:], total[64:] + 1)
        response = ((y - x) * weights[64:]).sum(1)
        fitted = (response - observed[64:]).square().mean()
        residual = torch.maximum((x.sum(1) - 1).abs(), (y.sum(1) - 2).abs()).max()
        if not (fitted < baseline * 0.01 and residual < 1e-8):
            raise RuntimeError("holdout response or feasibility check failed")
        return {
            "uniform_mse": baseline.item(),
            "learned_mse": fitted.item(),
            "feasibility": residual.item(),
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=["cpu", "cuda"], default="cpu")
    print(train(parser.parse_args().device))
