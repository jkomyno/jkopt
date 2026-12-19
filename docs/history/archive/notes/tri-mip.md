Archived from an untracked scratch note, `tri/mip.md` (2026-12-18).

### Mandatory integer costs

The [root proof](../../../architecture.md) in `61d3011` rules out a
zero value for every costly integer variable simultaneously. On
`neos-1396125`, this establishes a minimum integer cost of 1,000.
Pricing disjoint continuous demands adds about 0.03333.

At ten seconds, the [previous build](../../../../benchmarks/results/activation-before.tsv)
reported a lower bound of 388.5524. The new build reported 1,000.0333
in both comparisons. [HiGHS 1.16.1](../../../../benchmarks/results/activation-peers.tsv)
reported 1,000. All runs timed out without an incumbent. The reference
objective is 3,000.0453373. This improves the bound on one development
case and leaves a large gap to the reference. Each pair ran once
with the candidate first, so these runs cannot establish a speedup.

The [ten-second regression check](../../../../benchmarks/results/activation-proofs.tsv)
selected the 24 accepted cases from the [project replay](../../../../benchmarks/holdout.md#project-replay).
Both builds retained 21 optima and two infeasibility proofs. The
21 comparable objectives and 22 bounds tied, and no audits failed.
Both builds timed out on `neos-2626858-aoos`, which the historical
build had proved infeasible. This is a shared failure against the
older result. The remaining 35 cases of the 60-model set were not rerun.

A [30-second follow-up](../../../../benchmarks/results/activation-long.tsv) on the missing
proof also timed out for both builds. Compilation shared the host.
The candidate explored 119,518 nodes without closing the tree.
The [earlier replay](../../../../benchmarks/holdout.md#quota-replay) needed 23,157 nodes,
so elapsed time alone cannot explain this difference.

