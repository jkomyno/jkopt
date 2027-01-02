"""Lot counts and continuous throughput in a production network.

A stage must cover its local demand and the lots already scheduled
at its inputs. Nonnegative physical costs and resource coefficients
make the componentwise least production plan optimal. The signed
layouts reverse selected variable directions after building the network.
"""

from random import Random
from typing import NamedTuple

from mps_order import binary_mps

SUITES = ("serial", "assembly", "shared", "capped", "long", "signed", "bounded")


class Stage(NamedTuple):
    # Quantities in quarter units
    demand: int
    batch: int
    inputs: tuple[tuple[int, int], ...]
    fixed: int
    usage: int
    resource: int
    reverse_lot: bool = False
    reverse_flow: bool = False


class Network(NamedTuple):
    stages: tuple[Stage, ...]
    limit: int
    bounded: bool = False


def minimum(stages):
    # Every feasible plan dominates these values by induction on the
    # dependency order. The plan attains every lower bound at once.
    counts = []
    cost = used = 0
    for s in stages:
        q = s.demand + sum(units * counts[j] for j, units in s.inputs)
        count = (q + s.batch - 1) // s.batch
        counts.append(count)
        cost += count * s.fixed * 4 + s.usage * q
        used += count * s.resource
    return cost, used


def generate(seed, suite):
    rng = Random(52347 * SUITES.index(suite) + seed)
    n = rng.randint(8, 15) if suite != "long" else rng.randint(28, 54)
    stages = []
    for i in range(n):
        if suite in ("serial", "long"):
            neighbors = [i - 1] if i else []
        else:
            width = 3 if suite == "assembly" else 7
            neighbors = rng.sample(range(i), min(i, rng.randint(1, width)))
        inputs = tuple((j, rng.randint(2, 13)) for j in neighbors)
        demand = rng.randint(3, 80)
        batch = sum(w for _, w in inputs) + rng.randint(0, 9) if inputs else rng.randint(5, 23)
        usage = 0 if suite == "serial" else rng.randint(0, 3)
        stages.append(Stage(demand, batch, inputs, rng.randint(1, 13), usage, rng.randint(1, 7)))
    if suite in ("signed", "bounded"):
        stages = [
            s._replace(
                reverse_lot=rng.random() < 0.6,
                reverse_flow=i > 0 and rng.random() < 0.6,
            )
            for i, s in enumerate(stages)
        ]
    _, used = minimum(stages)
    extra = -1 if suite == "capped" else rng.randint(0, used)
    return Network(tuple(stages), used + extra, suite == "bounded")


def optimum(network):
    cost, used = minimum(network.stages)
    # Replacing y with H - y drops a constant from the rendered objective.
    for stage in network.stages:
        if stage.reverse_flow:
            cost -= stage.usage * stage.batch * (network.limit // stage.resource)
    return cost / 4 if used <= network.limit else None


def mps(network):
    rows = {"resource": ("L", network.limit)}
    columns, bounds = {}, {}
    for i, stage in enumerate(network.stages):
        demand, capacity = f"need{i}", f"cap{i}"
        x, y = f"lot{i}", f"q{i}"
        lots = network.limit // stage.resource
        sign = -1 if stage.reverse_lot else 1
        columns[x] = {
            "obj": sign * stage.fixed,
            "resource": sign * stage.resource,
            capacity: -sign * stage.batch,
        }
        bounds[x] = (-lots, 0) if stage.reverse_lot else (0, lots)
        for j, units in stage.inputs:
            columns[f"lot{j}"][demand] = units if network.stages[j].reverse_lot else -units
        scale = -1 if stage.reverse_flow else 1
        columns[y] = {demand: 4 * scale, capacity: 4 * scale}
        if stage.usage:
            columns[y]["obj"] = scale * stage.usage
        if stage.reverse_flow or network.bounded:
            bounds[y] = stage.batch * lots / 4
        shift = stage.batch * lots if stage.reverse_flow else 0
        rows[demand] = ("G", stage.demand - shift)
        rows[capacity] = ("L", -shift)
    return binary_mps("stages", rows, columns, bounds, None)
