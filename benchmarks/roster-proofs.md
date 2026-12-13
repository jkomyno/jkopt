# Five MIPLIB nurse rosters on Apple M1 Pro

jkopt proved the published optimum in all 15 one-second runs of the
new build. The [previous build](roster-transfer.md) closed three of the
five gaps. All five inputs have now influenced development. These are
regression measurements on one model family.

## Matched jkopt builds

[Raw trials](results/roster-proofs-m1-pro.tsv) compare `b04d4e7` with
`76eb88e`. Each time is the median of three fresh processes. The
solver order alternates. All 30 exported schedules passed the
[independent MPS checker](../scripts/check_milp.py) with zero violation.

| Model, without the nursesched- prefix | Previous bound to cost | New optimum | Previous solve | New solve | New wall |
|---|---:|---:|---:|---:|---:|
| sprint02 | 58 to 58 | 58 | 165 ms | 78 ms | 157 ms |
| sprint-hidden09 | 324 to 338 | 338 | Timeout | 239 ms | 323 ms |
| sprint-late03 | 48 to 48 | 48 | 243 ms | 271 ms | 359 ms |
| medium04 | 237 to 242 | 237 | Timeout | 158 ms | 371 ms |
| medium-hint03 | 115 to 115 | 115 | 213 ms | 209 ms | 442 ms |

The shifted geometric mean fell from **477 ms to 189 ms**. This score
charges a timeout one second, takes each model's median solver time,
adds a one-second shift, takes the geometric mean and subtracts the
shift. The new pricing pass costs time on `sprint-late03`, where the
median solve was 11.6% slower. On `medium-hint03` median wall time
rose from 421 to 442 ms.

## Comparison with HiGHS

[Raw trials](results/roster-proofs-highs-m1-pro.tsv) contain one pair
per model with a 30-second solver limit. jkopt proved five optima and
HiGHS proved two. Four solver time ratios exceeded 100×. Only one
wall time ratio demonstrably exceeded 100× within the time limit.

| Model | jkopt solve | HiGHS solve | Solve speedup | jkopt wall | HiGHS wall | Wall speedup |
|---|---:|---:|---:|---:|---:|---:|
| sprint02 | 74.6 ms | 17.38 s | 233.0× | 151 ms | 17.59 s | 116.5× |
| sprint-hidden09 | 244.6 ms | 18.75 s | 76.6× | 337 ms | 18.97 s | 56.3× |
| sprint-late03 | 272.3 ms | 30.02 s limit | >110× | 364 ms | 30.27 s | >82× |
| medium04 | 162.7 ms | 40.91 s limit | >184× | 414 ms | 41.57 s | >72× |
| medium-hint03 | 229.3 ms | 30.03 s limit | >130× | 476 ms | 30.80 s | >63× |

Speedups compare time to proof. For unfinished HiGHS runs, both
ratios use 30 seconds divided by the corresponding unrounded jkopt
time and round down. These are lower bounds. HiGHS overran its
configured limit by nearly 11 seconds on `medium04`. On
`sprint-late03` it found the optimum but still had a lower bound
of 47 when it stopped.

Both comparisons use one CPU thread, the [pinned original MPS
files](stress.tsv), and a relative gap tolerance of 1e-8. The jkopt
release builds enable `direct,wgpu` and use the CPU MILP solver.
HiGHS 1.16.1 also uses absolute gap and integer feasibility tolerances
of 1e-8. Solver times exclude parsing. The jkopt wall timer includes
process startup, reading the MPS and exporting a named solution.
The HiGHS wall timer starts in an already imported Python interpreter,
includes model construction and reading the MPS, and ends without a
file export. Verification is outside both timers.

## How the last two gaps closed

On `sprint-hidden09` the previous solver already found the best schedule.
The missing piece was a lower bound that included penalties for runs of
active weekends. The [suffix table](../docs/architecture.md#roster-lower-bound)
prices the remaining days, including the workload at the horizon.
Ignoring weekend charges gives a safe minimum for every partial calendar.
The search restores those charges at complete calendars. It prunes a
prefix only if even the cheaper completion cannot improve the best
calendar. Only completed worker searches can contribute to an exact
pricing round.

On `medium04` the solver already had a matching lower bound. The table
now finds low-cost calendars for each worker. The solver uses short
lists to look for a combination satisfying all 28 daily staffing totals.
For example, once all mandatory workers fill a day, every undecided
worker must be off that day. Removing conflicting calendars can force
other days. The resulting schedule still has to pass a shift assignment
and full verification. Failure on these short lists cannot raise the bound.

For an independent check, [the price checker](../scripts/check_roster_bound.py)
reads the original model with HiGHS, removes the staffing equalities
and solves each worker's remaining MILP to optimality. It adds the
staffing constant and divides the sum by 1,024. Integrality allows
rounding upward.

| Model | Workers | Scaled sum | Lower bound before rounding | Rounded |
|---|---:|---:|---:|---:|
| [sprint-hidden09](results/roster-sprint-hidden09-bound.tsv) | 10 | 345,331 | 337.2373046875 | 338 |
| [medium04](results/roster-medium04-bound.tsv) | 31 | 241,811 | 236.1435546875 | 237 |

The two checks use day prices saved during development. The solver
itself reads no stored prices, schedules or reference costs.

## Reproduce

```sh
set -- nursesched-sprint02 nursesched-sprint-hidden09 nursesched-sprint-late03 nursesched-medium04 nursesched-medium-hint03
python3 scripts/fetch_stress.py --names "$@"
work=$(mktemp -d)
for rev in b04d4e7 76eb88e; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
done
before="$work/b04d4e7/target/release/jkopt"
after="$work/76eb88e/target/release/jkopt"
uv run scripts/compare_roster.py "$after" --before "$before" --limit 1 --trials 3 --names "$@"
uv run scripts/compare_roster.py "$after" --limit 30 --trials 1 --names "$@"
uv run scripts/check_roster_bound.py --name nursesched-sprint-hidden09
uv run scripts/check_roster_bound.py --name nursesched-medium04
```
