"""Project predictions onto a fixed total with lower and upper bounds."""

import argparse

import torch
from jkopt import QuadraticLayer


def main(device):
    # Row 0 fixes the total. Rows 1–3 impose x <= capacity.
    # Rows 4–6 impose -x <= 0, so allocations cannot be negative.
    allocate = QuadraticLayer(
        row_ptr=torch.tensor([0, 3, 4, 5, 6, 7, 8, 9]),
        col_idx=torch.arange(3).repeat(3),
        values=torch.tensor([1.0] * 6 + [-1.0] * 3),
        curvature=torch.ones(3),
        compliance=torch.zeros(7),
        inequalities=torch.tensor([False] + [True] * 6),
    ).to(device=device, dtype=torch.float64)

    predictions = torch.tensor(
        [[9.0, 3.0, -2.0], [2.0, 3.0, 4.0], [1.0, 11.0, 3.0]],
        dtype=torch.float64,
        device=device,
        requires_grad=True,
    )
    totals = predictions.new_tensor([[10.0], [12.0], [10.0]], requires_grad=True)
    capacity = predictions.new_tensor(
        [[6.0, 8.0, 8.0], [6.0, 8.0, 8.0], [6.0, 7.0, 8.0]], requires_grad=True
    )
    targets = torch.cat((totals, capacity, torch.zeros_like(capacity)), dim=1)
    x = allocate(-predictions, targets)
    expected = x.new_tensor([[6.0, 4.0, 0.0], [3.0, 4.0, 5.0], [0.5, 7.0, 2.5]])
    torch.testing.assert_close(x, expected, rtol=0, atol=1e-10)
    torch.testing.assert_close(x.sum(1, keepdim=True), totals, rtol=0, atol=1e-10)

    # How does site 0 respond to one extra unit of supply or capacity?
    x[:, 0].sum().backward()
    torch.testing.assert_close(totals.grad[:, 0], x.new_tensor([0.0, 1 / 3, 0.5]))
    torch.testing.assert_close(capacity.grad[:, 0], x.new_tensor([1.0, 0.0, 0.0]))
    print("Allocations", x.detach().round(decimals=6))
    print("Site 0 sensitivity to total", totals.grad[:, 0])
    print("Site 0 sensitivity to its capacity", capacity.grad[:, 0])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cpu")
    main(parser.parse_args().device)
