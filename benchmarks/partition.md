# MIPLIB set partitioning

The [manifest](stress.tsv) pins six MIPLIB 2017 models and their
reference costs. The development set contains `air03`, `nw04` and
`eil33-2`. Reserve `air04`, `air05` and `irp` for the first comparison
after committing the solver change. Keep all six in the results even
if a model misses the specialized path.

Use single-threaded release builds with `direct,wgpu`, CPU MILP,
a one-second solver limit, 100,000 LP nodes and tolerance 1e-8.
Report time to proof, the feasible cost and the bound on unfinished
runs. Validate exported solutions with the independent MPS reader.
