# Solver experiments on December 26

All CPU trials use the Apple M5 Pro, Rust 1.100.0 and one solver thread.
The starting revision is `1c9a633`. Each experiment below names its own
settings and checks. Shared machine load can affect the deadlines.

## Mixed models with a minimum selection

[The new panel](results/climb/mixed-required.tsv) requires at least ten
of twenty jobs. The two capacity limits are 91 and 65. Each unit of
overtime costs 2 or 3. For each of 32 seeds, the independent check
enumerates all subsets of size at least ten and charges only the
necessary overtime. It checks each returned point and bound at 1e-8.

At one node the control found 32 feasible points, reached 18 optima
and proved 13. The objectives exceeded the exact costs by 285 in total.
The bounds fell short by 61.020974. All 32 closed by 2,500 nodes.
The original 16 optional selections still had 22 total excess and
75.572819 total shortfall at one node. Both panels use a one-second limit.

```sh
mise exec -- cargo bench --locked -p jkopt --features direct --bench known_optima -- mixed
mise exec -- cargo bench --locked -p jkopt --features direct --bench known_optima -- mixed-required
```
