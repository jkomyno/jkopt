"""Generate consecutive-grid witnesses after finding a nonconstant projection."""

import json
from pathlib import Path

from grid_certificate import forced, require
from run_slabs import clock, setup, solve
from slab_certificate import face

with Path("benchmarks/results/slab-proofs.jsonl").open() as stream:
    for p in map(json.loads, stream):
        if p["dx"] != 3 or "projection" not in p:
            continue
        _, rows, boxes = face(p)
        for d in (4, 5):
            h = setup(rows, boxes, d, True)
            h.changeColCost(p["projection"][0], 1.0)
            require(solve(h, clock() + 1), "missing block witness")
            t = dict(p, dx=d, x=list(map(round, h.getSolution().col_value)))
            del t["projection"]
            forced(t)
            print(json.dumps(t, separators=(",", ":")))
