Archived from an untracked scratch note, `m103/notes` (2026-12-16).

# Adaptive neighborhood effort and paired relaxations

All MILP runs used one CPU thread on an Apple M1 Pro, release builds with
`direct` and tolerance 1e-8. Other work shared the machine. The comparison
script verifies exported points against the input MPS files. Model selection
used prior development results. These are exploratory runs.

## Neighborhood effort

After two expensive unsuccessful RINS attempts the next node allowance
halves. An improvement doubles it again, up to 500. A local connected
search still gets at most 48 nodes. Every subproblem is also limited to
one twentieth of the remaining node and time budgets.

The [longer runs](../../../../benchmarks/results/neighborhood-work.tsv) compare solver sources
at `3ffb028` and `0651e58`. The two builds reached identical incumbent costs
on eight models. Six bounds tightened and two tied in the first run.
With a shorter cap of 5,000 nodes and 15,000 iterations, all 70
[compact cases](../../../../benchmarks/results/neighborhood-short.tsv) tied on both quantities.
The short set omits `supportcase26` because of a prior checker discrepancy
and `cod105` because it reached the time cap in the pilot.
Comparisons use absolute and relative tolerances of 1e-8.

The 120-second limit leaves room for internal time budgets. A shorter
deadline can affect the search even if the run ends at the iteration cap.
The node and iteration caps are shared with auxiliary LP solves.

```sh
uv run scripts/compare_miplib_root.py "$before" "$after" \
  --manifest benchmarks/miplib.tsv --seconds 120 --repeat 2 \
  --nodes 30000 --iterations 150000 --names gen-ip002 gen-ip054 \
  markshare2 mas76 mik-250-20-75-4 timtab1 neos17 tr12-30
```

For the short comparison, use the manifest and names in the table, the
lower caps above and one repetition.

## Early crossover

[Four Netlib LPs](../../../../benchmarks/results/early-crossover.tsv) each ran three times per
method with rotating order, a one-second soft deadline and tolerance 1e-8.
The early route asks PDHG for 1e-4 accuracy with up to 200 ms, then hands
its current iterate to crossover and simplex. The race starts the early
route and a separate full-accuracy PDHG solve together. The first optimal
result cancels its rival. Time includes setup and joining the workers.
Iteration counts in a race describe the selected route only.

Cold simplex had the lowest median elapsed time on every model. On
25FV47 full PDHG timed out in all three trials. Both early crossover
and the race reached optimality on all four LPs. This experiment leaves
the solver's automatic method selection unchanged.

```sh
mise exec -- cargo run --release --locked --example crossover -- --early \
  .cache/benchmarks/netlib/{afiro,blend,adlittle,25fv47}.mps
```
