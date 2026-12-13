# Time to a proved roster optimum on Apple M1 Pro

jkopt solved MIPLIB's `nursesched-medium-hint03` at **115**, matching
the [reference optimum](stress.tsv). It found a feasible schedule and
proved the same lower bound before starting the general simplex tree.
The [previous version](calendar-pricing.md) returned 128 with a lower
bound of 114 under a one-second limit.

This model guided development and parameter selection. The result
measures a specialized roster algorithm on one input. It gives no
general speed ratio for MILP, GPU or embedded execution. A
[follow-up study](roster-transfer.md) adds four MIPLIB rosters and
reports the initial holdout results separately from later tuning.

## Where the last point comes from

The earlier day-price calculation put the lower bound at
115,941 / 1,024, which rounds up to 114. A schedule costing 114
can spend at most 795 scaled units above the sum of the independently
priced worker minima. Every worker must individually meet that limit.

On the development run the solver enumerated 583 eligible calendars
across 30 workers. It proved that no combination within that budget
meets the daily staffing totals. That excludes 114. A separate search
found calendars for 115, then assigned shifts and checked the complete
integer solution against the original matrix. The solver reads no
reference solution, target cost or saved price vector.

The [algorithm description](../docs/architecture.md#integer-calendar-cover)
explains the integer arithmetic, parity test, limits and fallback.
The CLI reports zero LP nodes and iterations for this solve. The calendar
search does its own branching during preprocessing, and the solver
timer includes that work.

## Comparison with HiGHS

[Raw trials](results/calendar-cover-highs-m1-pro.tsv) use the same
pinned original MPS and one CPU thread per solver. Both use a 30-second
solver limit and a relative gap tolerance of 1e-8. HiGHS 1.16.1 also
uses 1e-8 absolute gap and integer feasibility tolerances. The runner
alternates order across three trials with new solver instances. The
jkopt binary is a release build with `direct,wgpu` enabled. Every
jkopt export goes through the [independent checker](../scripts/check_milp.py).

| Three trials per solver | Proved optimal | Median solve | Median wall | Cost | Lower bound |
|---|---:|---:|---:|---:|---:|
| jkopt | 3/3 | 0.205 s | 0.446 s | 115 | 115 |
| HiGHS | 0/3 | 30.040 s | 30.776 s | 42,171 | 60 to 64 |

HiGHS reached the limit in all three trials. Even dividing the
30-second limit by the slowest jkopt solve (0.21230 s) gives a lower
bound of **141×** on the solver time ratio for these runs. The same
calculation with the slowest wall time (0.47371 s) gives **63×**.

A single follow-up pair used a 60-second limit to test the wall
time ratio. jkopt proved optimality in 0.20381 s of solver time and
0.40618 s of wall time. HiGHS timed out with a cost of 42,171 and a
lower bound of 73. Dividing the limit by jkopt's wall time gives a
lower bound of **147×** for this pair. The exact time HiGHS would
need to prove optimality remains unknown.

Solver times exclude parsing. Wall times include reading the model.
The jkopt measurement includes CLI startup and solution export. The
HiGHS measurement starts in Python after imports and includes model
construction with no solution file. Verification runs outside both
timers.

## Comparison with the previous build

[All 54 trials](results/calendar-cover-m1-pro.tsv) compare `ee05ec8`
and `1a6e414` using the existing four-model protocol. The table shows
medians of three full searches per build on the nurse model with a
one-second limit.

| Metric | Before | With calendar cover |
|---|---:|---:|
| Status | Time limit | Optimal |
| Cost | 128 | 115 |
| Lower bound | 114 | 115 |
| Relative gap | 10.94% | 0% |
| First feasible point | 40.90 ms | 41.54 ms |
| Solver time | 1,001.18 ms | 204.80 ms |
| LP iterations | 11,686 | 0 |
| Peak process RSS | 164.61 MiB | 148.80 MiB |

The separate runs with a cap of 11,500 LP iterations and a three-second
limit ended at the iteration cap on the old build. All three new runs
proved the optimum before the first LP iteration. Neither build found
a feasible point within one second on `physiciansched3-3`, `supportcase22`
or `supportcase30`.

## Reproduce

```sh
python3 scripts/fetch_stress.py --names supportcase22 supportcase30 nursesched-medium-hint03 physiciansched3-3
work=$(mktemp -d)
for rev in ee05ec8 1a6e414; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
done
after="$work/1a6e414/target/release/jkopt"
uv run scripts/compare_roster.py "$after"
uv run scripts/compare_roster.py "$after" --limit 60 --trials 1
python3 scripts/compare_root.py "$work/ee05ec8/target/release/jkopt" "$after" --reopt
```
