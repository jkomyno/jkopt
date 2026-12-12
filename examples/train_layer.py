"""Fit the same constrained predictor as train_layer.rs with PyTorch SGD."""

import argparse

import torch
from jkopt import QuadraticLayer
from torch import nn


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--compile",
        action="store_true",
        help="Compile the predictor, solve and loss as one graph",
    )
    args = parser.parse_args()
    signal = torch.tensor([[-1.0], [-0.5], [0.5], [1.0]], dtype=torch.float64)
    demand = signal.new_tensor([[3.0], [1.5], [2.25], [3.75]])
    labels = signal.new_tensor(
        [
            [0.5, 1.25, 1.25],
            [0.25, 0.625, 0.625],
            [1.0, 0.625, 0.625],
            [1.75, 1.0, 1.0],
        ]
    )
    predictor = nn.Linear(1, 3, bias=False, dtype=signal.dtype)
    nn.init.zeros_(predictor.weight)
    optimizer = torch.optim.SGD(predictor.parameters(), lr=1.0)
    project = QuadraticLayer(
        torch.tensor([0, 3]),
        torch.arange(3),
        signal.new_ones(3),
        signal.new_ones(3),
        signal.new_zeros(1),
    )

    def objective(features, total, target):
        # The sites must share the observed net demand. Negative shares allow export.
        allocation = project(-predictor(features), total)
        return allocation, 0.5 * (allocation - target).square().sum(1).mean()

    train = torch.compile(objective, fullgraph=True) if args.compile else objective
    for epoch in range(21):
        optimizer.zero_grad()
        allocation, loss = train(signal, demand, labels)
        torch.testing.assert_close(allocation.sum(1, keepdim=True), demand)
        if epoch % 5 == 0:
            print(f"epoch {epoch:2}  loss {loss.item():.3e}")
        if epoch == 20:
            assert loss.item() < 1e-12
            break
        loss.backward()
        optimizer.step()


if __name__ == "__main__":
    main()
