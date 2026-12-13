# A stronger integer lower bound for nurse scheduling

On `nursesched-medium-hint03`, jkopt now proves that the optimal cost
lies in **[114, 128]** within one second on an Apple M1 Pro. The lower
endpoint comes from [calendar pricing](../docs/architecture.md#roster-lower-bound).
The upper endpoint comes from the [verified schedule](roster.md).
The [manifest](stress.tsv) lists the known optimum as 115. The solver
uses neither that value nor the saved prices in its search.

The [next experiment](calendar-cover.md) closes the remaining gap by
combining complete lists of low-cost calendars.

## Matched CPU runs

[All 54 measurements](results/calendar-pricing-m1-pro.tsv) compare
`e69468d` and `32814ad` on four MIPLIB models. Each measurement uses a
fresh process, one CPU thread, f64, tolerance 1e-8 and a release build
with `direct,wgpu`. Build order alternates. The table reports medians
of three trials per build on the nurse model. Timings exclude parsing.

| Metric | Previous | With pricing |
|---|---:|---:|
| Verified cost at one second | 128 | 128 |
| Lower bound | 0 | 114 |
| Relative gap | 100% | 10.94% |
| First feasible point | 41.36 ms | 40.95 ms |
| LP iterations at one second | 12,288 | 11,706 |
| Peak process RSS at one second | 164.78 MiB | 163.09 MiB |
| Time through 11,500 LP iterations | 868.66 ms | 973.18 ms |

The one-second searches timed out at the root. All three fixed-work
runs per build reached the iteration limit and returned the same costs
and bounds as the time-limited runs. Median fixed-work time rose by
104.52 ms. The new build completed 4.7% fewer LP iterations within
one second. Pricing uses preprocessing time outside the iteration count.

The other three models did not qualify for this bound. Neither build
found a feasible point on `physiciansched3-3`, `supportcase22` or
`supportcase30` in one second. The nurse model guided development and
parameter selection. Performance on other roster models is unknown.

## Independent check

The [checker](../scripts/check_roster_bound.py) reads the pinned MPS
with HiGHS 1.16.1. It applies a saved vector of 28 day prices, removes
the 112 staffing equalities and splits the remaining matrix by worker.
It checks that each remaining row belongs to a single worker and solves
all 30 integer problems to optimality with HiGHS. This retains the
original shift variables and private constraints. The checker reads no
jkopt search state and calls no jkopt pricing code.

The [worker results](results/calendar-pricing-highs.tsv) include
the constant from the staffing equalities. Summing their scaled values
gives 115,941. Dividing by 1,024 gives 113.2236328125. The original
objective is integer-valued, so the lower bound rounds up to 114.
The independent check validates this price vector on this input.
It does not establish optimality of the schedule.

Each worker's pricing problem is independent at fixed day prices.
The CPU implementation processes them serially and reuses identical
calendar rules in the first stage. Each search considers at most 31 runs
per calendar and uses fixed-width arrays for the cheapest remaining
costs and ordered transitions. The measurements cover CPU execution only.

## Reproduce

```sh
python3 scripts/fetch_stress.py --names supportcase22 supportcase30 nursesched-medium-hint03 physiciansched3-3
work=$(mktemp -d)
for rev in e69468d 32814ad; do
  mkdir "$work/$rev"
  git archive "$rev" | tar -xf - -C "$work/$rev"
  mise exec -- cargo build --manifest-path "$work/$rev/Cargo.toml" --locked --release --features direct,wgpu --bin jkopt
done
after="$work/32814ad/target/release/jkopt"
python3 scripts/compare_root.py "$work/e69468d/target/release/jkopt" "$after" --reopt
uv run scripts/check_milp.py --binary "$after" --incumbent nursesched-medium-hint03
uv run scripts/check_roster_bound.py
```
