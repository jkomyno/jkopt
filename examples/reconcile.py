"""Learn how to reconcile four noisy estimates with a known total.

Only the training split supplies individual labels to the optimizer. The
synthetic test split evaluates accuracy and feasibility separately.
"""

import argparse

import torch
from jkopt import QuadraticLayer
from torch import nn
from torch.nn.utils import parametrize


def data(seed, size, device):
    rng = torch.Generator().manual_seed(seed)
    # Sample known totals first. Individual ground truth is hidden at prediction time.
    total = 40 + torch.randn(size, 1, dtype=torch.float64, generator=rng)
    offsets = torch.randn(size, 4, dtype=torch.float64, generator=rng)
    truth = total / 4 + offsets - offsets.mean(1, keepdim=True)
    noise = torch.randn(size, 4, dtype=torch.float64, generator=rng)
    forecasts = truth + noise * truth.new_tensor([0.1, 0.25, 0.6, 1.2])
    return forecasts.to(device), total.to(device), truth.to(device)


def study(seed=42, device="cpu", method="auto"):
    forecasts, total, truth = data(seed, 512, device)
    project = QuadraticLayer(
        torch.tensor([0, 4]),
        torch.arange(4),
        torch.ones(4),
        nn.Parameter(torch.zeros(4)),
        torch.zeros(1),
        method=method,
    ).to(device=device, dtype=truth.dtype)
    # Softplus keeps every learned penalty positive throughout training.
    parametrize.register_parametrization(project, "curvature", nn.Softplus())

    def reconcile(raw, known_total):
        # Minimize 1/2 sum_j D_j (x_j - raw_j)^2 subject to sum(x) = known_total.
        return project(-project.curvature * raw, known_total)

    def loss():
        return (reconcile(forecasts, total) - truth).square().mean()

    # Check one derivative through both the costs and the shared curvature.
    logits = project.parametrizations.curvature.original
    derivative = torch.autograd.grad(loss(), logits)[0][-1]
    with torch.no_grad():
        step = 1e-5
        initial = logits[-1].clone()
        logits[-1] = initial + step
        plus = loss()
        logits[-1] = initial - step
        minus = loss()
        logits[-1] = initial
        numerical = (plus - minus) / (2 * step)
        torch.testing.assert_close(derivative, numerical, atol=1e-7, rtol=1e-5)

    optimizer = torch.optim.Adam(project.parameters(), lr=0.1)
    for _ in range(80):
        optimizer.zero_grad()
        loss().backward()
        optimizer.step()

    project.eval()
    raw, known, labels = data(seed + 1, 256, device)
    with torch.no_grad():
        learned = reconcile(raw, known)
        uniform = raw + (known - raw.sum(1, keepdim=True)) / 4
        torch.testing.assert_close(
            learned.sum(1, keepdim=True), known, atol=1e-8, rtol=0
        )
        metrics = {}
        for name, x in (("raw", raw), ("uniform", uniform), ("learned", learned)):
            rmse = (x - labels).square().mean().sqrt()
            violation = (x.sum(1, keepdim=True) - known).abs().max()
            metrics[name] = (rmse.item(), violation.item())
        # Normalized inverse penalties give each estimate's share of the correction.
        shares = project.curvature.reciprocal()
        return (
            metrics,
            (shares / shares.sum()).tolist(),
            (derivative - numerical).abs().item(),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    parser.add_argument(
        "--method", choices=("auto", "sparse", "cholesky"), default="auto"
    )
    parser.add_argument("--seed", type=int, default=42)
    scores, weights, error = study(**vars(parser.parse_args()))
    print(f"Gradient check absolute error {error:.2e}")
    print("Correction shares", " ".join(f"{w:.1%}" for w in weights))
    print("Held out       RMSE    Max total error")
    for label, (rmse, violation) in scores.items():
        print(f"{label:<12} {rmse:.4f}    {violation:.2e}")
