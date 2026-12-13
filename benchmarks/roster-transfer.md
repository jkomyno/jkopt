# Calendar pricing across five MIPLIB nurse rosters

We used `nursesched-sprint02` to develop a [forward pricing algorithm](../docs/architecture.md#roster-lower-bound)
and retained `nursesched-medium-hint03` as a regression case. The other
three rosters were held out until commit `8939091`. Their first results
and the subsequent tuning runs are reported separately. All inputs
are [pinned MIPLIB 2017 models](stress.tsv).
The follow-up [proved all five optima](roster-proofs.md) after further tuning.

## One-second results on the M1 Pro

Each cell gives **lower bound to feasible cost**. Equal endpoints mean
jkopt proved optimality. Each column summarizes three trials per model.
Names omit the common `nursesched-` prefix.

| Model | Reference | Baseline | First evaluation | Follow-up |
|---|---:|---:|---:|---:|
| sprint02 | 58 | 0 to 59 | 58 to 58 | 58 to 58 |
| medium-hint03 | 115 | 115 to 115 | 115 to 115 | 115 to 115 |
| sprint-hidden09 | 338 | 151 to 342 | 114 to 339 | 324 to 338 |
| sprint-late03 | 48 | 0 to 48 | 0 to 48 | 48 to 48 |
| medium04 | 237 | 0 to 242 | 237 to 245 | 237 to 242 |

The [first 30 runs](results/roster-transfer-m1-pro.tsv) compare
`aaab0bb` and `8939091`. The first build change proved one more
optimum, on the development model. None of the three held-out models
closed its gap. Two regressions guided the next changes.

* On `sprint-hidden09`, the first change improved the schedule but
  weakened the bound. Some workers have charges for runs of active
  weekends. Exact pricing exhausted the work allowance before day
  prices converged. The follow-up drops these nonnegative charges
  when a single search becomes expensive. It still checks the original
  costs on every accepted schedule.
* On `medium04`, the bound reached 237 but the cost rose by three.
  The follow-up restores a long cooling cycle when the number of
  shift columns exceeds the proposal batch size. Small priced rosters
  try two independent cooling schedules within the same budget.

The [follow-up runs](results/roster-retest-m1-pro.tsv) compare the
same baseline with `ffd919b`. All five models had influenced development
by this point. Matching the published objective on `sprint-hidden09`
leaves a 14-point gap in jkopt's proof. On `medium04`, a schedule
five points cheaper would close the gap.

The number of models proved optimal within one second rose from
**one to three out of five**. Median solver times for the three proofs
were 154 ms on `sprint02`, 231 ms on `sprint-late03` and 202 ms on
`medium-hint03`. All three repetitions agreed on every cost, bound
and status within each build. The checker found zero violation in all
60 schedules from the two comparisons.

Across the five models, the shifted geometric mean fell from
**808 ms to 469 ms**. For this score, charge each unproved run the
one-second limit and take each model's median. Add one second to
each median, take the geometric mean and subtract one second.

## Time to proof against HiGHS

The [first comparison](results/roster-transfer-highs-m1-pro.tsv)
gave both solvers 25 seconds on `sprint02`. Both proved 58. Solver
time was 0.205 s for jkopt and 17.523 s for HiGHS, a ratio of 85.6×.
In separate five-second trials on the three held-out models neither
solver proved optimality. HiGHS returned a cost of 248 on
`sprint-late03` and no incumbent on the other two.

The [follow-up comparison](results/roster-retest-highs-m1-pro.tsv)
gave both solvers 25 seconds per model. Both proved cost 58 on
`sprint02` in all three trials. Comparing medians gives **106.6×**
on solver time (0.161 s versus 17.161 s) and **72.1×** on wall time
(0.241 s versus 17.365 s). The solver time ratio exceeded 100×
in each individual trial.

In one pair on `sprint-late03`, jkopt proved 48 in 0.233 s of
solver time and 0.306 s of wall time. HiGHS timed out with a cost
of 96 and a lower bound of 47. Dividing the 25-second limit by
jkopt's times gives conservative lower bounds of **107×** for solver
time and **81×** for wall time. HiGHS time to proof remains unknown.
These ratios apply to the individual models and settings above.

Solver times exclude parsing. Wall time includes CLI startup, MPS
parsing and named solution export for jkopt. HiGHS starts in an
already imported Python interpreter and reads the MPS without writing
a solution file. The verification pass runs outside both timers.
All runs use one CPU thread, tolerance 1e-8, fresh solver instances and
release builds with `direct,wgpu` enabled. The runner alternates order.
No GPU or embedded timing is inferred from these measurements.

## Independent checks

The [comparison script](../scripts/compare_roster.py) reads the pinned
MPS with HiGHS 1.16.1. It checks every jkopt export against all variable
bounds, integer columns and original rows and recomputes its cost. It
also checks reported bounds against the published optimum.

On `sprint02` the original search ran out of pricing work. At commit
`d507ce9`, the bound reached 58 but the schedule still cost 59.
Restarting interval exchanges at `8939091` found the matching schedule.
For a separate check, we saved one price vector from development.
The [checker](../scripts/check_roster_bound.py) deletes the staffing
equalities and solves ten independent worker MILPs with HiGHS. It
retains each worker's full shift constraints. Adding the staffing
constant and the [worker minima](results/roster-sprint02-bound.tsv)
gives 59,108 / 1,024 = 57.72265625. Since the cost is integral, this
independently supports a lower bound of 58. jkopt reads no saved
prices or known objectives.

## Reproduce

```sh
set -- nursesched-sprint02 nursesched-sprint-hidden09 nursesched-sprint-late03 nursesched-medium04 nursesched-medium-hint03
python3 scripts/fetch_stress.py --names "$@"
work=$(mktemp -d)
for rev in aaab0bb 8939091 ffd919b; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
done
before="$work/aaab0bb/target/release/jkopt"
first="$work/8939091/target/release/jkopt"
after="$work/ffd919b/target/release/jkopt"
for binary in "$first" "$after"; do
  uv run scripts/compare_roster.py "$binary" --before "$before" --limit 1 --trials 3 --names "$@"
done
uv run scripts/compare_roster.py "$first" --limit 25 --trials 1 --names nursesched-sprint02
uv run scripts/compare_roster.py "$first" --limit 5 --trials 1 --names nursesched-sprint-hidden09 nursesched-sprint-late03 nursesched-medium04
uv run scripts/compare_roster.py "$after" --limit 25 --trials 3 --names nursesched-sprint02
uv run scripts/compare_roster.py "$after" --limit 25 --trials 1 --names nursesched-sprint-late03
uv run scripts/check_roster_bound.py --name nursesched-sprint02
```
