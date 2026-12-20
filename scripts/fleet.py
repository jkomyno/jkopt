# /// script
# requires-python = ">=3.12"
# dependencies = ["highspy==1.16.1", "numpy==2.5.5", "pyscipopt==6.3.0"]
# ///
"""Benchmark time-indexed fleet schedules on identical free-format MPS files."""

import argparse
import json
import math
import shutil
from itertools import product
from pathlib import Path
from random import Random
from statistics import median
from tempfile import TemporaryDirectory
from time import perf_counter
from typing import NamedTuple

import highspy
import pyscipopt
from run_stress import ROOT, measure

TOL = 1e-8


class Job(NamedTuple):
    release: int
    deadline: int
    duration: int
    energy: int
    penalty: int | None


class Vehicle(NamedTuple):
    charge: int
    activation: int
    rate: int


class Fleet(NamedTuple):
    vehicles: list[Vehicle]
    jobs: list[Job]

    def options(self, j):
        job = self.jobs[j]
        for v in range(len(self.vehicles)):
            for t in range(job.release, job.deadline - job.duration + 1):
                yield f"x{j}_{v}_{t}", v, t
        if job.penalty is not None:
            yield f"skip{j}", None, None


def generate(seed, vehicles, count, horizon):
    rng = Random(seed)
    units = [
        Vehicle(rng.randint(10, 16), rng.randint(8, 24), rng.randint(1, 4))
        for _ in range(vehicles)
    ]
    jobs = []
    for j in range(count):
        duration = rng.randint(1, 3)
        release = rng.randint(0, horizon - duration)
        deadline = min(horizon, release + duration + rng.randint(0, 3))
        # One required job per vehicle always admits a schedule.
        penalty = None if j < vehicles else rng.randint(12, 45)
        jobs.append(Job(release, deadline, duration, rng.randint(2, 6), penalty))
    return Fleet(units, jobs)


def mps(fleet):
    rows = {}
    columns = {}
    for v, unit in enumerate(fleet.vehicles):
        rows[f"b{v}"] = ("L", 0)
        columns[f"on{v}"] = {"cost": unit.activation, f"b{v}": -unit.charge}
    for j, job in enumerate(fleet.jobs):
        rows[f"j{j}"] = ("E", 1)
        for name, v, t in fleet.options(j):
            col = columns[name] = {f"j{j}": 1}
            if v is None:
                col["cost"] = job.penalty
                continue
            col["cost"] = fleet.vehicles[v].rate * job.energy
            col[f"b{v}"] = job.energy
            for slot in range(t, t + job.duration):
                key = f"s{v}_{slot}"
                rows[key] = ("L", 1)
                col[key] = 1
    lines = ["NAME fleet", "ROWS", " N cost"]
    lines.extend(f" {sense} {name}" for name, (sense, _) in rows.items())
    lines.append("COLUMNS")
    for name, col in columns.items():
        lines.extend(f" {name} {row} {val}" for row, val in col.items())
    lines.append("RHS")
    lines.extend(f" rhs {name} {rhs}" for name, (_, rhs) in rows.items())
    lines.append("BOUNDS")
    lines.extend(f" BV b {name}" for name in columns)
    return "\n".join([*lines, "ENDATA", ""])


def cost(fleet, schedule, active):
    """Check physical constraints and recompute cost without reading MPS rows."""
    if len(set(active)) != len(active) or any(
        v not in range(len(fleet.vehicles)) for v in active
    ):
        return None
    total = sum(fleet.vehicles[v].activation for v in active)
    battery = [unit.charge for unit in fleet.vehicles]
    occupied = set()
    for job, (v, t) in zip(fleet.jobs, schedule, strict=True):
        if v is None:
            if job.penalty is None or t is not None:
                return None
            total += job.penalty
            continue
        if (
            v not in active
            or not isinstance(t, int)
            or t < job.release
            or t + job.duration > job.deadline
        ):
            return None
        battery[v] -= job.energy
        if battery[v] < 0:
            return None
        for slot in range(t, t + job.duration):
            if (v, slot) in occupied:
                return None
            occupied.add((v, slot))
        total += fleet.vehicles[v].rate * job.energy
    return total


def exhaustive(fleet):
    choices = []
    for job in fleet.jobs:
        starts = range(job.release, job.deadline - job.duration + 1)
        options = list(product(range(len(fleet.vehicles)), starts))
        if job.penalty is not None:
            options.append((None, None))
        choices.append(options)
    best = math.inf
    for schedule in product(*choices):
        active = {v for v, _ in schedule if v is not None}
        value = cost(fleet, schedule, active)
        if value is not None:
            best = min(best, value)
    return best


def audit(fleet, point, objective):
    if any(not min(abs(x), abs(x - 1)) <= TOL for x in point.values()):
        raise ValueError("nonbinary point")
    active = [v for v in range(len(fleet.vehicles)) if point[f"on{v}"] > 0.5]
    schedule = []
    for j in range(len(fleet.jobs)):
        [assignment] = [(v, t) for name, v, t in fleet.options(j) if point[name] > 0.5]
        schedule.append(assignment)
    value = cost(fleet, schedule, active)
    if value is None or not abs(value - objective) <= 1e-5:
        raise ValueError(f"invalid schedule or objective: {value}, {objective}")
    return value, active, schedule


class Run(NamedTuple):
    status: str
    seconds: float
    first: float | None
    bound: float | None
    objective: float | None
    point: dict


def jkopt(path, seconds, nodes):
    point = path.with_suffix(".tsv")
    point.unlink(missing_ok=True)
    data = measure(
        [
            path.parent / "jkopt",
            "solve",
            path,
            "--method",
            "milp",
            "--node-limit",
            str(nodes),
            "--time-limit",
            str(seconds),
            "--solution",
            point,
            "--tolerance",
            str(TOL),
        ],
        seconds + 5,
    )
    values = {}
    if point.exists():
        for line in point.read_text().splitlines():
            name, x = line.split()
            values[name] = float(x)
    return Run(
        data["status"],
        float(data["solve_s"]),
        *(
            float(data[k]) if k in data else None
            for k in ("first_incumbent_s", "bound", "objective")
        ),
        values,
    )


def highs(path, seconds, nodes):
    model = highspy.Highs()
    model.silent()
    if model.readModel(str(path)) == highspy.HighsStatus.kError:
        raise ValueError("HiGHS rejected model")
    for key, value in {
        "threads": 1,
        "mip_rel_gap": TOL,
        "mip_abs_gap": TOL,
        "mip_feasibility_tolerance": TOL,
        "primal_feasibility_tolerance": TOL,
        "dual_feasibility_tolerance": TOL,
        "mip_max_nodes": nodes,
        "time_limit": seconds,
    }.items():
        if model.setOptionValue(key, value) != highspy.HighsStatus.kOk:
            raise ValueError(key)
    times = []
    model.cbMipImprovingSolution.subscribe(
        lambda event: times.append(perf_counter() - start)
    )
    start = perf_counter()
    model.run()
    elapsed = perf_counter() - start
    info = model.getInfo()
    status = model.getModelStatus().name.removeprefix("k")
    point = {}
    if info.primal_solution_status == int(
        highspy.SolutionStatus.kSolutionStatusFeasible
    ):
        point = dict(
            zip(model.getLp().col_names_, model.getSolution().col_value, strict=True)
        )
    return Run(
        status,
        elapsed,
        times[0] if times else None,
        info.mip_dual_bound,
        info.objective_function_value if point else None,
        point,
    )


def scip(path, seconds, nodes):
    model = pyscipopt.Model()
    model.hideOutput()
    model.readProblem(str(path))
    for key, value in {
        "parallel/maxnthreads": 1,
        "lp/threads": 1,
        "limits/time": seconds,
        "limits/nodes": nodes,
        "limits/gap": TOL,
        "limits/absgap": TOL,
        "numerics/feastol": TOL,
    }.items():
        model.setParam(key, value)
    times = []
    model.attachEventHandlerCallback(
        lambda m, event: times.append(perf_counter() - start),
        [pyscipopt.SCIP_EVENTTYPE.BESTSOLFOUND],
    )
    start = perf_counter()
    model.optimize()
    elapsed = perf_counter() - start
    bound = model.getDualbound()
    point = (
        {v.name: model.getVal(v) for v in model.getVars()} if model.getNSols() else {}
    )
    return Run(
        model.getStatus(),
        elapsed,
        times[0] if times else None,
        bound if abs(bound) < model.infinity() else None,
        model.getObjVal() if point else None,
        point,
    )


def compare(path, fleet, seed, trial, seconds, tiny):
    path.write_text(mps(fleet))
    optimum = exhaustive(fleet) if tiny else None
    solvers = [jkopt, highs, scip]
    shift = (seed + trial) % len(solvers)
    results = []
    for phase, nodes in [("root", 1), ("search", 1_000_000)]:
        for solve in solvers[shift:] + solvers[:shift]:
            run = solve(path, seconds, nodes)
            row = {
                "seed": seed,
                "vehicles": len(fleet.vehicles),
                "jobs": len(fleet.jobs),
                "trial": trial,
                "solver": solve.__name__,
                "phase": phase,
                "limit_s": seconds,
                "status": run.status,
                "solve_s": run.seconds,
                "first_s": run.first,
                "oracle": optimum,
            }
            if run.bound is not None and math.isfinite(run.bound):
                row["bound"] = run.bound
            if run.first is not None and not 0 <= run.first <= run.seconds:
                raise ValueError(f"invalid first incumbent time: {row}")
            if run.objective is not None:
                value, active, schedule = audit(fleet, run.point, run.objective)
                row.update(cost=value, active=active, schedule=schedule)
                if "bound" in row:
                    row["gap"] = max(0.0, value - run.bound) / value
            if (
                tiny
                and phase == "search"
                and (run.status.lower() != "optimal" or row.get("cost") != optimum)
            ):
                raise ValueError(f"oracle disagreement: {row}")
            results.append(row)
    best = min((row["cost"] for row in results if "cost" in row), default=math.inf)
    for row in results:
        if row.get("bound", -math.inf) > best + 1e-5:
            raise ValueError(f"bound exceeds checked schedule: {row}")
        print(json.dumps(row, allow_nan=False, separators=(",", ":")), flush=True)


def replay(path, larger=False):
    """Check all saved schedules and compare bounds across trials and solvers."""
    with path.open() as file:
        rows = [json.loads(line) for line in file]
    keys = {(r["seed"], r["trial"], r["phase"], r["solver"]) for r in rows}
    solvers = ["jkopt", "highs", "scip"]
    expected = set(product(range(3), [0], ["root", "search"], solvers))
    expected.update(
        product(
            range(2001, 2007) if larger else range(1001, 1007),
            range(5),
            ["root", "search"],
            solvers,
        )
    )
    if keys != expected or len(keys) != len(rows):
        raise ValueError("incomplete or duplicated benchmark")
    for seed in sorted({r["seed"] for r in rows}):
        tiny = seed < 3
        fleet = (
            generate(seed, 2, 5, 6)
            if tiny
            else generate(seed, *((5, 24, 12) if larger else (4, 18, 10)))
        )
        group = [r for r in rows if r["seed"] == seed]
        best = min(r["cost"] for r in group if "cost" in r)
        if tiny and best != exhaustive(fleet):
            raise ValueError(f"oracle disagreement on {seed}")
        for row in group:
            if (
                row["vehicles"] != len(fleet.vehicles)
                or row["jobs"] != len(fleet.jobs)
                or row["limit_s"] != (1.0 if tiny else 0.25)
                or ("cost" in row) != ("schedule" in row)
            ):
                raise ValueError(f"inconsistent trial: {row}")
            if (
                "schedule" in row
                and cost(fleet, row["schedule"], row["active"]) != row["cost"]
            ):
                raise ValueError(f"invalid schedule: {row}")
            if row["status"].lower() == "optimal" and row.get("cost") != best:
                raise ValueError(f"optimal claim conflicts with schedule: {row}")
            if "gap" in row:
                gap = max(0.0, row["cost"] - row["bound"]) / row["cost"]
                if row["gap"] != gap:
                    raise ValueError(f"gap mismatch: {row}")
            if row.get("bound", -math.inf) > best + 1e-5:
                raise ValueError(f"bound exceeds checked schedule: {row}")
    for name in solvers:
        large = [r for r in rows if r["solver"] == name and r["seed"] >= 1001]
        search = [r for r in large if r["phase"] == "search"]
        root = [r for r in large if r["phase"] == "root"]
        on_time = [r for r in search if r["solve_s"] <= r["limit_s"]]
        print(
            name,
            "on-time optimal",
            sum(r["status"].lower() == "optimal" for r in on_time),
            "of",
            len(search),
            "overruns",
            len(search) - len(on_time),
        )
        for phase, group in [("root", root), ("search", search)]:
            for field in ("first_s", "bound", "cost", "gap"):
                values = [r[field] for r in group if r.get(field) is not None]
                if values:
                    print(
                        phase,
                        field,
                        len(values),
                        min(values),
                        median(values),
                        max(values),
                    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--smoke", action="store_true", help="use only development cases"
    )
    group.add_argument(
        "--replay", type=Path, help="check and summarize a full JSONL run"
    )
    parser.add_argument(
        "--larger", action="store_true", help="use fresh 5-vehicle, 24-job instances"
    )
    parser.add_argument("--binary", type=Path, default=ROOT / "target/release/jkopt")
    args = parser.parse_args()
    if args.replay:
        replay(args.replay, args.larger)
        return
    with TemporaryDirectory() as directory:
        path = Path(directory) / "fleet.mps"
        shutil.copy(args.binary, path.parent / "jkopt")
        for seed in range(3):
            compare(path, generate(seed, 2, 5, 6), seed, 0, 1.0, True)
        seeds = (
            [10]
            if args.smoke
            else (range(2001, 2007) if args.larger else range(1001, 1007))
        )
        size = (5, 24, 12) if args.larger else (4, 18, 10)
        for trial in range(1 if args.smoke else 5):
            for seed in seeds:
                compare(path, generate(seed, *size), seed, trial, 0.25, False)


if __name__ == "__main__":
    main()
