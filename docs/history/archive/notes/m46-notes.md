Archived from an untracked scratch note, `m46/notes` (2026-12-15).


## Balanced league replay

The [10 s replay](../../../../benchmarks/results/balanced-holdout-10s.tsv) at `15acd76`
returned 13 optima, two infeasibility proofs and 45 time limits.
All 60 jkopt audits passed. Several models have guided solver changes
since the initial holdout. These results track progress on the same
models. Two single-threaded processes split the manifest at row 30,
sharing the host with builds and tests.

| Result | jkopt | HiGHS 1.16.1 |
| --- | ---: | ---: |
| Accepted proofs | 15 | 10 |
| Checked points | 36 | 35 |
| Finite bounds on audited results | 58 | 47 |
| Better objective among 29 pairs | 7 | 9 |
| Stronger bound among 47 pairs | 9 | 20 |
| Smaller gap among 29 pairs | 12 | 8 |

HiGHS had seven input errors. Its bound on `australia-abs-cta`
excluded the reference. The report flags that result and excludes
it from paired comparisons.

Against the [periodic search replay](../../../../benchmarks/results/periodic-holdout-10s.tsv),
`pw-myciel4` and `neos-503737` gained optimality proofs and better
incumbents. On `neos-2626858-aoos` the time limit interrupted the
proof at 20,403 nodes. Both builds found points on the same 36
models. One objective worsened on `neos-480878` and the other 33
tied. Six of 57 shared bounds improved, six worsened and 45 tied.

A [longer run](../../../../benchmarks/results/balanced-aoos.tsv) of `neos-2626858-aoos`
completed the proof in 23,157 nodes and 13.96 s. A
[9,000-node comparison](../../../../benchmarks/results/balanced-matched.tsv) of `neos-480878`
reversed the objective result, from 493.201 to 492.795, with a
slightly weaker bound (481.441 to 481.439). Matching the node limit
still leaves different wall times for the root heuristics.

```sh
uv run scripts/compare_miplib_root.py "$before" "$after" \
  --manifest benchmarks/holdout.tsv --seconds 35 --nodes 9000 \
  --iterations 10000000 --names neos-480878
```
