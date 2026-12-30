# Production lot sizing

These six MILPs measure the cost of doubling the planning horizon from
4 to 128 periods. The [path solver](milp.md) closes all six without LP
nodes. Each instance extends the
same demand and cost sequence. The generator needs only Python 3.11+.

```sh
python3 scripts/generate_lots.py
mise exec -- cargo build --release --locked
model=.cache/benchmarks/lots/lots-8.mps
target/release/jkopt solve "$model" --method simplex --relax
target/release/jkopt solve "$model" --method milp --node-limit 1000 --tolerance 1e-8
```

For eight periods the relaxation costs about 692.63 and the integer optimum
is 777. Compare the incumbent with the [reference cost](lots.tsv) and the
reported dual bound. A solver may find the optimal plan before it can
prove optimality.

## Model and reference costs

The factory pays a fixed setup charge each period it produces anything.
It can produce ahead of demand and hold up to 32 units. Stock begins and
ends at zero. Shortages are forbidden. Each period has a binary setup
decision `Y`, continuous production `X` and continuous ending inventory `S`.

```text
minimize sum over t of (setup[t] Y[t] + unit[t] X[t] + holding[t] S[t])
S[t-1] + X[t] - S[t] = demand[t]
0 <= X[t] <= capacity[t] Y[t]
0 <= S[t] <= 32
```

The generator checks the MPS hash and independently recomputes the
reference cost by dynamic programming. It tracks the least cost of
finishing each period with each inventory from 0 through 32. For a fixed
setup schedule, production and storage form a minimum-cost flow with
integer capacities and demands, so an integral optimal flow exists.
Enumerating integer inventories therefore preserves an optimum even
though the MPS allows fractional production and stock.

HiGHS 1.16.1 read all six MPS files and matched every reference cost with
one thread and a zero relative MIP gap.

## Path solver limits

For direct balances in minimization, the solver recognizes up to 4,096 periods
across independent paths. Each period has one binary setup variable, one
production variable and, except at the end, one inventory carry. The only
rows are balance and a production upper bound controlled by setup.
All variables start at zero lower bounds. Demands, capacities, costs and
finite upper bounds must be nonnegative integers at most 65,535.
A conservative sum of maximum costs, excluding the constant objective
offset, must be below one billion.

Native GPU paths allow inventory up to 127 and use fixed-width rows.
The CPU accepts at most 4,194,304 cells when multiplying the number
of periods by the largest carry capacity plus one. At widths of at
least 32 it first tries an [interval bound](milp-inventory.md#pricing-before-the-stock-table).
If needed, the CPU then packs rows of viable levels into one table.
One additional row stores indices for a
[moving minimum](regressions.md#one-inventory-update-for-all-cpu-widths).

For demand `d` and ending stock `t`, a positive order requires previous
stock `s` in `[d+t−capacity, d+t)`. The cheapest such order minimizes
previous cost minus unit price times `s`. The alternative `s = d+t`
avoids the setup charge. Each stock level enters and leaves the queue
at most once per period. The CPU skips levels that full production
cannot reach or remaining demand cannot consume. Balance and setup
rows can be reversed independently. When a closed period has no
setup coefficient, the unused switch can stay off at no cost.

The CPU also recognizes a single path of 2 to 1,024 periods with
cumulative balances. Each equality sums a growing prefix of production
and subtracts a distinct nonnegative ending inventory. Consecutive
prefixes add exactly one period. Cumulative demand must never decrease
or exceed 65,535. The model may state redundant nonnegative inventory
bounds and include up to 16 unrestricted-above cost totals, each
defined as a nonnegative integer sum, with no cyclic definitions and
positive effective prices. The solver expands their prices before the
search and recomputes their values for the original feasibility check.
Terminal surplus can be removed from the last positive production,
repeating if needed, without increasing any charge. The
[public schedule and independent bound](hillclimb.md#independent-bound-on-300-periods)
use this form.

The CPU falls back to branch and bound for unsupported structures.
Explicit GPU requests on unsupported structures return an error. A path
launch runs as one dispatch and cannot be interrupted mid-kernel. Elapsed
time includes the host readback and construction of the feasible point.
