# Where jkopt wins and where it trails

These CPU comparisons measure two separate outcomes. How many models pass
the independent checks within budget? Where both solvers pass every trial,
which has the lower median solve time? A lead on either aggregate can hide
losses on individual problems. Run `python3 scripts/pareto_report.py` to
recompute the paired counts from the [trial records](results/pareto/).

| Suite | Models | Peer | jkopt checked | Peer checked | jkopt faster on shared passes |
|---|---:|---|---:|---:|---:|
| Netlib | 91 | HiGHS 1.16.1 | 84 | 81 | 49/81 |
| Netlib | 64 | Gurobi 14 | 64 | 61 | 26/61 |
| Generated LP | 18 | HiGHS | 18 | 18 | 18/18 |
| Generated LP | 14 | Gurobi | 14 | 14 | 14/14 |
| Compact MILP | 72 | Gurobi | 17 | 21 | 10/13 |
| Compact MILP | 72 | HiGHS | 17 | 12 | 6/8 |
| Compact MILP | 72 | SCIP 10 | 17 | 13 | 9/10 |
| Timing networks including Iskar | 17 | Each of Gurobi, HiGHS and SCIP | 17 | 17 | 17/17 |
| Maros QP | 138 | PIQP | 114 | 119 | 29/108 |
| CBLIB | 41 | Clarabel | 2 | 6 | 0/2 |

## Timing networks

The [projection](../src/pdlp/milp/paths.rs) recognizes a forest of bounded
times with at most one outgoing arc per vertex. Each arc limits
`y[v] - y[u] <= rhs + gain * x[k]`, with an optional binary switch and a
common positive gain. The cost counts enabled switches plus a constant.
Adding the rows on a path cancels intermediate times. The lower bound at
the end, minus the upper bound at the start and the sum of right-hand
sides, gives the deficit. Divide by the gain and round up to get the
minimum number of switch occurrences required along the path.

Repeated switches retain their multiplicities. Outward rounding can
weaken these constraints. A projected optimum only closes the original
model if backward propagation produces a feasible point on the original
rows and bounds with the same objective. Otherwise the solver falls back
with the remaining budget. Up to 20 switches, a bounded subset search
tracks remaining slack as it turns off switches. Larger projections use
the existing MILP search.

The [generator](../scripts/generated_paths.py) independently enumerates
all assignments and propagates upper bounds forward. Each of two families
(chains and merging trees) has 12 or 16 switches and six times as many
vertices. Seeds 0–3 were for development. Seeds 100–103 gave 16 held-out
instances. This suite deliberately targets the recognized structure.

On the existing transfer model `neos-3610040-iskar`, the baseline found
37 but timed out after one second with a lower bound of 35.28146.
The projection closed the bound at 37 in two nodes. Across three trials,
median solve times were 2.02 ms for jkopt, 119.46 ms for Gurobi, 498.13 ms
for SCIP and 665.92 ms for HiGHS. Iskar also appears in the compact set.
All four solvers passed [every timing trial](results/pareto/paths.tsv).
jkopt had the lowest median on each of the 16 generated cases and Iskar.

## Broader comparisons

On [72 compact MILPs](results/pareto/compact.tsv), the new build retained
all 16 previous proofs and added Iskar. Both builds returned 60 incumbents
without an audit flag. Among comparable finite values, five objectives
improved and four worsened. Six bounds strengthened and 19 weakened.
These are single one-second runs, sensitive to how much search fits
before timeout. Both builds failed the reference check on
[`supportcase26`](milp-23.md). The table excludes that result.

In the [longer Netlib comparison](results/pareto/netlib-pairs.tsv),
both builds passed all 91 cases in all three rounds at ten seconds per
case, with identical iteration counts. The new build reuses a bitset to
collect nonzero prices when a dense transpose solve would otherwise
lead to a full scan. It retains the previous strategy for tall matrices.
Median solve time fell from 11.35 to 5.51 ms on `sctap2`, 18.94 to
8.02 ms on `sctap3`, and 10.65 to 4.80 ms on `sierra`. Across all models
69 medians fell and 22 rose. The largest increase was 1.02 ms on `fit2d`.
The sum of medians fell from 7.03 to 6.61 seconds. Some variation comes
from unchanged cases, so the full difference cannot be attributed to pricing.

Quadratic and conic solves remain behind the leaders in coverage. An
experiment skipping the initial ADMM steps on cold quadratic solves
exchanged one verified case for another in two rounds. The published
build retains the existing warmup.

## Measurement and reproduction

Apple M1 Pro, one CPU thread per solver, release builds with `direct`.
The baseline is `e013d95` and the solver changes end at `36ceab2`.
There was other activity on this machine, including builds. Small timing
differences and deadline crossings need repetition on an idle host.
The QP and conic runs used the unchanged solver paths during development.

- LPs use two rounds at 0.25 seconds, with original-unit primal, dual,
  gap and reference objective checks at 1e-8. Gurobi ran separately on
  models with at most 2,000 rows and 2,000 columns under the local license.
  Solver time excludes parsing and external model construction.
- MILPs use one second and 1e-8. The harness checks status, gap and
  reference consistency, and replays jkopt and Gurobi points. Solver
  time excludes process startup and input parsing. Wall times are also
  recorded. The compact set uses the five manifests and names in
  [choices-four.tsv](results/choices-four.tsv). Competitors ran alongside
  the baseline and jkopt was rerun on the same list after the changes.
- Maros and CBLIB use one round at 0.25 seconds and 1e-6. Their harnesses
  include solver setup and independently check residuals and gap.
  Solver claims past the deadline count as failures.

With the benchmark inputs cached, run these commands from the repository root.
Repeat the timing network commands three times. For the longer comparison
run the Netlib command with only `auto`, three rounds and a ten-second limit
on each build, alternating the starting build.

```sh
mise exec -- cargo build --locked --release --features direct --bin jkopt
uv run --no-project --with numpy==2.5.5 python scripts/generated_paths.py
mip() { uv run --with gurobipy==14.0.0 scripts/compare_miplib.py target/release/jkopt --seconds 1 --solvers highs scip gurobi "$@"; }
mip --manifest .cache/timing.tsv --names $(awk '$5=="0" {print $1}' .cache/timing.tsv)
mip --manifest benchmarks/transfer.tsv --names neos-3610040-iskar
for group in miplib holdout unseen transfer difficult; do
  mip --manifest "benchmarks/$group.tsv" --names $(awk -v g="$group" '$1==g {print $2}' benchmarks/results/choices-four.tsv | sort -u)
done
lp() { uv run --with gurobipy==14.0.0 scripts/compare_netlib.py --tier 2 --time-limit .25 --tolerance 1e-8 --rounds 2 "$@"; }
lp --solvers auto highs highs-default
lp --solvers gurobi --max-dimension 2000
lp --solvers auto highs --generated-seed 121731
lp --solvers gurobi --max-dimension 2000 --generated-seed 121731
uv run scripts/compare_maros.py --time-limit .25
uv run scripts/compare_cblib.py --time-limit .25
```
