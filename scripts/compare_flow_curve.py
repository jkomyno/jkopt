"""Recompute paired held-out results, stratifying bootstrap samples by trained model."""

import csv
from pathlib import Path

import numpy as np

ROOT = Path("benchmarks/results/flow-curve")


def read(label):
    with (ROOT / f"{label}.tsv").open() as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def block(rows, arm, rounded, field):
    found = {
        (int(r["seed"]), int(r["query"])): int(r[field])
        for r in rows
        if r["loss"] == arm and (int(r["phase"]) >= 0) == rounded
    }
    if set(found) != {(i, j) for i in range(3) for j in range(128)}:
        raise ValueError("coverage")
    return np.array([found[k] for k in sorted(found)]).reshape(3, 128)


def ratio(x, y):
    rng = np.random.default_rng(8551)
    ids = rng.integers(128, size=(3000, 3, 128))

    def sums(a):
        return a[np.arange(3)[None, :, None], ids].sum(axis=(1, 2))

    bounds = np.quantile(sums(x) / sums(y), [0.025, 0.975])
    return np.round([x.sum() / y.sum(), *bounds], 4)


if __name__ == "__main__":
    rows = read("held")
    if len(rows) != 2304:
        raise ValueError("count")
    for rounded in (False, True):
        for loss in ("gap", "area", "distance"):
            fields = (
                "gap16",
                "area2_256",
                "radius16",
                "events",
                "remain2_16",
                "remain4_16",
                "curve_ns",
                "bank_ns",
                "ref_ns",
            )
            print(
                loss,
                rounded,
                np.round(
                    [
                        block(rows, loss, rounded, k).mean() / d
                        for k, d in zip(
                            fields, [16, 512, 16, 1, 16, 16, 1e6, 1e6, 1e6], strict=True
                        )
                    ],
                    3,
                ),
            )
        for field in ("area2_256", "remain2_16", "remain4_16"):
            print(
                field,
                "area/gap",
                ratio(
                    block(rows, "area", rounded, field),
                    block(rows, "gap", rounded, field),
                ),
            )
    print(
        "raw/rounded",
        ratio(
            block(rows, "area", False, "curve_ns"),
            block(rows, "area", True, "curve_ns"),
        ),
    )
    print(
        "including bank",
        ratio(
            block(rows, "area", True, "ref_ns"),
            block(rows, "area", True, "curve_ns")
            + block(rows, "area", True, "bank_ns"),
        ),
    )
    controls = read("control")
    for name in ("independent", "cold", "floor", "nearest", "shared"):
        group = sorted(
            (r for r in controls if r["arm"] == name),
            key=lambda r: (int(r["seed"]), int(r["query"])),
        )
        if len(group) != 384:
            raise ValueError("control")
        good = [r for r in group if int(r["gap"]) >= 0]
        if name == "shared" and not np.array_equal(
            np.array([int(r["area2"]) for r in good]) * 256,
            block(rows, "area", True, "area2_256").ravel(),
        ):
            raise ValueError("phase drift")
        print(
            name,
            len(good),
            np.round(
                [
                    np.mean([int(r[k]) for r in good]) / d
                    for k, d in zip(
                        ("area2", "remain2", "curve_ns"), (2, 1, 1e6), strict=True
                    )
                ],
                3,
            )
            if good
            else "",
        )
