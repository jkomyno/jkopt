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

The [longer runs](results/neighborhood-work.tsv) compare solver sources
at `3ffb028` and `0651e58`. The two builds reached identical incumbent costs
on eight models. Six bounds tightened and two tied in both repetitions with alternating build order.
With a shorter cap of 5,000 nodes and 15,000 iterations, all 70
[compact cases](results/neighborhood-short.tsv) tied on both quantities.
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

[Four Netlib LPs](results/early-crossover.tsv) each ran three times per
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

## Paired child relaxations

Build the CLI twice at `b944056`, keeping a separate copy of each executable.
The baseline uses `--features direct`. The experiment uses
`--features direct,sibling-probes`.

When the first root neighborhood search fails to find a point, the
experiment fixes the most fractional binary switch to zero and one in
two separate boxes. One CPU thread advances both sets of primal and
dual values through the same CSR rows, with two adjacent values per
coordinate. This avoids copying the sparse matrix for each child.
The search takes at most 32 paired sweeps, charges two nodes in total and
two iterations per paired sweep, and shares the 32-call
limit with the neighborhood and any simplex repairs. Only points
checked against the original problem can become incumbents. These
approximate relaxations cannot prune a child.

At the [short limits](results/sibling-probes-short.tsv) the feature
changed no incumbent cost. The bound on `neos-480878` fell by about
0.000115. The other 69 bounds tied. Run the same short comparison
as above with these two executables.

Across [88 development inputs](results/sibling-probes-time.tsv) at one
second, both builds returned 29 verified points and two accepted proofs.
One cost improved and two worsened. Six bounds improved and two weakened.
Other jobs shared the host, so this single timed run cannot establish
which differences came from the probe. On [96 generated assignments](results/sibling-probes-assign.tsv)
at 250 ms, both builds solved the same 67 cases. The feature remains
off by default.

For the timed runs, use the names in the table grouped by their input
manifest. In these two tables `jkopt` denotes the experimental build.

```sh
uv run scripts/compare_miplib.py "$after" --baseline "$before" \
  --manifest benchmarks/miplib.tsv --seconds 1 --names 30n20b8
uv run scripts/compare_assignment.py "$before" "$after"
```
