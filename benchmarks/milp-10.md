# Milestone 10. Early feasible solutions on MIPLIB

The [new repair pass](../docs/architecture.md#sparse-repair) targets
models where a general root LP can consume the whole time budget.
It found **29 additional feasible solutions** on the 120 inputs up to
512 KiB compressed. All 39 models with a point in the baseline run
still had one. Median time to the first point on the 29 additions was
1.58 ms, with a maximum of 12.93 ms.

## What changed in 250 ms

| Solver | Feasible points | Accepted proofs | Median RSS | Peak RSS |
| --- | ---: | ---: | ---: | ---: |
| [jkopt before](results/milp-10-before-m1-pro.tsv) | 39 | 7 | 19.1 MiB | 52.3 MiB |
| [jkopt after](results/milp-10-m1-pro.tsv) | 68 | 7 | 18.8 MiB | 52.3 MiB |
| HiGHS 1.16.1 paired with the new build | 61 | 2 | 67.1 MiB | 254.6 MiB |

The two HiGHS proofs include one infeasibility proof. HiGHS returned
62 points when paired with the earlier build. Each experiment used one
trial per solver per input. Short budgets make individual outcomes
sensitive to timing. Median first-incumbent time across the 68 new-build
successes was 1.16 ms. The runner records no first-point time for HiGHS.

Both solvers returned a point on 50 models in the new run. HiGHS had the
better objective on 28, jkopt on 20 and two tied within tolerance.
For example, jkopt reached −159 on `decomp2` against −145 for HiGHS,
while on `seymour` HiGHS reached 425 against 454 for jkopt. On `cod105`,
jkopt reached the published optimum of −12 without proving optimality.
On `neos-1445765` it returned a feasible zero objective against −9,083
for HiGHS. The numerical stop on `glass4` persists in both jkopt builds.

## Larger models and combined results

For the 58 inputs above 512 KiB and up to 2 MiB compressed, jkopt
went from [three points](results/milp-10-large-before-m1-pro.tsv)
to [16 points](results/milp-10-large-m1-pro.tsv). Both versions proved
the same three optima. HiGHS found four points in the new comparison
and five in the earlier one. Only one input yielded points from both
solvers in the new comparison.

| All 178 inputs | Points | Proofs | Shifted time | Median RSS |
| --- | ---: | ---: | ---: | ---: |
| jkopt before | 42 | 10 | 236.57 ms | 24.73 MiB |
| jkopt after | 84 | 10 | 236.60 ms | 24.55 MiB |
| HiGHS paired with the new build | 65 | 2 | 247.93 ms | 75.20 MiB |

Every original jkopt success remained feasible. The 42 additional
points arrived in a median of 2.68 ms, with the last at 19.68 ms.
All 712 solver runs passed the applicable reference and solution
checks. For the 51 common points in the new comparison, HiGHS won
28 objective comparisons and jkopt won 21, with two ties. The tie
tolerance is 1e-8 absolute or relative. The shifted geometric mean uses
a one-second shift and charges the full budget for unaccepted proofs.

Of the 42 points shared by both jkopt builds, one improved and five
worsened at 250 ms. In each regression the new run had reached fewer
LP nodes. In [fixed-node reruns](results/milp-10-nodes-m1-pro.tsv) both
builds returned identical costs and bounds on all five. Use the node
count from the first run as `--node-limit` for both binaries with
`--method milp --threads 1 --time-limit 3 --tolerance 1e-8` on the
unpacked MPS. This comparison isolates solution quality at equal node
counts. The time-budget regressions still matter.

## Reproduction

Follow the [MIPLIB setup](milp-9.md#reproduction) for the 240 pinned
archives. The benchmark used an M1 Pro with 32 GiB RAM, one CPU thread,
f64, tolerance 1e-8, a 250 ms solver budget and an eight-second process
deadline. The runner alternates solver order by manifest index. It
keeps timeouts and overruns. A point counts when returned and checked,
including on timeouts. A proof must finish within the solver limit.
The checker evaluates jkopt exports in original units through highspy.
HiGHS points rely on its own feasibility status. The runner checks both
solvers' claims against the MIPLIB v38 references.

The builds were `308e60a` and `ddad9cc`. The first 120-model baseline
predates the timing and objective-sense fields in the runner. Use the
current runner for either binary. The size split uses compressed file
length as a reproducible workload selector. It cannot measure difficulty.
These are regression measurements. The models have been used in prior
experiments.

```sh
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 - <<'PY'
import csv
from pathlib import Path
cache = Path(".cache/benchmarks/miplib")
with open("benchmarks/miplib.tsv") as source:
    groups = {"small": [], "large": []}
    for row in csv.DictReader(source, delimiter="\t"):
        name = row["name"]
        size = (cache / f"{name}.mps.gz").stat().st_size
        if size <= 2 * 1024**2:
            groups["small" if size <= 512 * 1024 else "large"].append(name)
    for group, names in groups.items():
        Path(f".cache/{group}.txt").write_text("\n".join(names))
PY
for group in small large; do
  uv run scripts/compare_miplib.py target/release/jkopt --seconds 0.25 --wall 8 \
    --names $(cat ".cache/$group.txt") > ".cache/$group.tsv"
  python3 scripts/report_miplib.py ".cache/$group.tsv" --names $(cat ".cache/$group.txt")
done
```
