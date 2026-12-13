# Production lot sizing

Use these six MILPs to measure how much a node budget buys as the
planning horizon doubles from 4 to 128 periods. Each instance extends the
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
