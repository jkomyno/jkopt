# Cold assignment solves with estimated job prices

The [follow-up on new seeds](#follow-up-on-new-seeds) measures the current default.

On the paper's 320 assignments, rounded prices plus the tight-edge shortcut
cut median solve time by about 20% from jkopt at `0bf1c7f`. The shortcut
alone saved 7–9%. On 128×128 random costs, rounding added 36–42% compared
with the shortcut alone. Only the shortcut runs by default.

Median solve times in microseconds, forward / reverse. Each fresh or random
group through size 40 has 80 instances. The last row has 60.

| Costs | Size | Original | Shortcut | Shortcut + rounding | HiGHS 1.16.1 | Gurobi 14.0.0 |
|---|---:|---:|---:|---:|---:|---:|
| Paper | 12 | 13.62 / 14.04 | 12.38 / 13.04 | 10.92 / 11.25 | 326 / 398 | 160 / 152 |
| Fresh | 12 | 12.92 / 14.46 | 11.77 / 12.73 | 10.58 / 11.44 | 310 / 439 | 153 / 159 |
| Fresh | 24 | 47.52 / 54.06 | 41.69 / 46.52 | 37.38 / 40.02 | 1154 / 2091 | 518 / 553 |
| Fresh | 40 | 133 / 146 | 120 / 126 | 103 / 120 | 3231 / 3601 | 1550 / 1553 |
| Random | 12 | 12.04 / 13.12 | 10.19 / 11.06 | 10.12 / 11.04 | 253 / 334 | 116 / 122 |
| Random | 24 | 44.17 / 50.02 | 38.25 / 42.23 | 40.08 / 42.50 | 868 / 1345 | 324 / 347 |
| Random | 40 | 122 / 132 | 104 / 112 | 117 / 130 | 2420 / 2550 | 813 / 820 |
| Random | 128 | 1286 / 1301 | 1092 / 1144 | 1489 / 1624 | — | — |

All 800 objectives agreed in both orders. The original, shortcut and rounded
builds each beat both external solvers on all 800 forward cases. In reverse
they did so on 769, 760 and 786 cases respectively. Several calls took
milliseconds in reverse. For example, on random size 40, seed 10, query 1,
rounding took 4.11 ms. Total rounded solve time across 800 cases rose from
29.3 to 63.5 ms. Two runs cannot establish stable tail latency or general
Pareto optimality. The specialized matcher already led on median time.

See the [forward](results/assignment-prices-forward.tsv) and
[reverse](results/assignment-prices-reverse.tsv) runs and the large
[forward](results/assignment-prices-large-forward.tsv) and
[reverse](results/assignment-prices-large-reverse.tsv) controls.

## What changed

The assignment solver sets each worker's price to the smallest incident cost
minus the corresponding job price. When a job attaining that minimum is free,
the solver can match it immediately. This skips the heap search because all
reduced costs are nonnegative and the chosen edge has zero reduced cost.

The optional Cargo feature `assignment-prices` estimates each job's price
with its mean signed cost, floors after a shared shift of 1/2, then repairs
the matching as usual. This adapts the assignment experiment in *Rounding
Predictions Before the Repair Budget Is Known*. The solver sees only costs.
It gets neither the generator's hidden offsets nor a noisy forecast. The
fixed shift is deterministic. The paper's unbiased rounding guarantee
does not apply. The solver retains its original price initialization for
contracted supplies, fractional costs and costs too large for exact sums.

## Measurement

On an Apple M1 Pro each solver gets the same continuous assignment LP with
unit upper bounds, one thread and a fresh model per solve. One warmup precedes
each batch. Reverse runs reverse both cases and solver order. The timers cover
Rust `solve`, highspy `run` and gurobipy `optimize`. They include binding
overhead and exclude model construction, process startup and independent
validation. These are cold solver calls, not end-to-end application times.
Small LPs can be sensitive to call overhead. HiGHS and Gurobi use their
default algorithm selection.

Each timed point must be a permutation with the reported cost. The Rust
harness also checks reduced-cost signs at both bounds and equal primal and
dual objectives. The Python driver requires identical objectives across
solvers. The archived TSVs report nanoseconds per instance.

The first 320 costs use the paper's generator and seeds 0–9. Fresh cases
use seeds 10–19 and eight queries per size and seed. Random controls draw
independent costs from 0 through 99. The 128×128 control compares only jkopt
variants because 16,384 variables exceed the local restricted Gurobi license.

## Reproduce

For the initial results, run from `c7bf479`. Set `original` to a separate checkout of
`0bf1c7f`. Use the same [driver](harnesses/dual_repair.rs) for each build.
The [comparison](../scripts/compare_assignment_prices.py) requires a Gurobi
license covering 1,600 variables.

```sh
out=$(mktemp -d)
driver="$PWD/benchmarks/harnesses/dual_repair.rs"
build_assignment() {
    name=$1
    shift
    mise exec -- cargo build --locked --release --lib "$@" &&
    mise exec -- rustc --edition 2024 -O "$driver" -L dependency=target/release/deps \
        --extern jkopt=target/release/libjkopt.rlib -o "$out/$name"
}
(cd "${original:?set original to the baseline checkout}" && build_assignment baseline)
build_assignment shortcut
build_assignment rounded --features assignment-prices
compare_assignment() {
    uv run --no-project --with numpy==2.5.5 --with highspy==1.16.1 --with gurobipy==14.0.0 \
        python scripts/compare_assignment_prices.py \
        "$out/baseline" "$out/shortcut" "$out/rounded" "$@"
}
compare_assignment > "$out/forward.tsv"
compare_assignment --reverse > "$out/reverse.tsv"
compare_assignment --large > "$out/large-forward.tsv"
compare_assignment --large --reverse > "$out/large-reverse.tsv"
```

## Follow-up on new seeds

The previous default initialized each job at the smaller of zero and its
cheapest cost. That left positive column offsets in the search. Starting
at the true minimum removes those offsets. During each search, the first
free job gives an upper bound on the shortest augmenting path. The solver
skips paths at or above that bound and finishes immediately when a free
job is reachable at the current distance. All remaining path lengths are
at least that large because reduced costs are nonnegative.

I compared two other starting prices during development. A worker update
followed by a job update improved rounded prices on random costs but still
lost to the previous default at size 128. Taking worker minima before job
minima helped random costs and gave up most of the gain on the paper cases.
The default now uses job minima and the search bound. The optional rounded
initializer shares the search bound.

I froze both variants before testing seeds 20–29 at sizes 12, 24 and 40
and seeds 60–119 at size 128. Each smaller group has 80 cases and each
large group has 60. In separate instrumented calls to the assignment kernel,
heap insertions dropped from 377,409 to 88,360 across the smaller cases
and from 1,927,184 to 278,151 across the large cases.

Median solve times in microseconds, forward / reverse.

| Costs | Size | Previous default | New default | New rounded | HiGHS | Gurobi |
|---|---:|---:|---:|---:|---:|---:|
| fresh | 12 | 12.8 / 12.0 | 10.7 / 10.4 | 10.1 / 10.2 | 321.0 / 305.5 | 148.9 / 147.1 |
| fresh | 24 | 43.1 / 44.3 | 35.5 / 34.8 | 32.5 / 32.7 | 1080.4 / 1102.9 | 489.2 / 496.0 |
| fresh | 40 | 117.2 / 118.2 | 91.8 / 91.1 | 85.5 / 84.1 | 3194.8 / 3205.4 | 1426.9 / 1438.1 |
| fresh | 128 | 1266.7 / 1280.3 | 986.8 / 986.4 | 919.3 / 918.7 | — | — |
| random | 12 | 11.4 / 10.5 | 8.8 / 8.6 | 9.9 / 9.8 | 259.2 / 248.6 | 114.2 / 113.9 |
| random | 24 | 36.7 / 38.2 | 28.1 / 27.8 | 31.7 / 32.4 | 831.5 / 835.7 | 294.4 / 295.7 |
| random | 40 | 100.4 / 101.4 | 71.4 / 70.5 | 84.3 / 83.6 | 2310.9 / 2326.7 | 760.8 / 768.8 |
| random | 128 | 1101.6 / 1093.6 | 733.6 / 731.1 | 966.9 / 977.0 | — | — |

All 600 objectives agreed across the participating builds in both orders.
On the 480 cases within the Gurobi license limit, both defaults and the
rounded build beat both external solvers on every timed call. The new
default beat the previous one on 453 cases forward and 445 in reverse.
Across groups, its median fell by 13–33%. Rounding still costs time on
random cases, so it remains optional.

See the [forward](results/assignment-search-forward.tsv) and
[reverse](results/assignment-search-reverse.tsv) runs and the large
[forward](results/assignment-search-large-forward.tsv) and
[reverse](results/assignment-search-large-reverse.tsv) controls.

To reproduce the follow-up, use the commands above from the current
checkout with `original` pointing to `c7bf479`. Pass `--holdout` to each
`compare_assignment` invocation. The TSV columns `baseline`, `shortcut`
and `rounded` now represent the previous default, the new default and
the new build with `assignment-prices`.
