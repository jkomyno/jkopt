# Fresh MILP evaluation on December 16

On [20 previously unused inputs](unseen.tsv), jkopt proved two
optima and returned feasible points on 11 models. It hit the time
limit 17 times and stopped with a numerical error on the infeasible
model `neos-3135526-osun`. Both other solvers proved its infeasibility.

| Ten seconds per model | jkopt | HiGHS 1.16.1 | SCIP 10.0 |
| --- | ---: | ---: | ---: |
| Accepted proofs | 2 | 6 | 7 |
| Feasible objectives passing audit | 11 | 14 | 15 |
| Finite bounds passing audit | 20 | 18 | 18 |
| Audit flags | 0 | 1 | 1 |
| Median peak RSS in MiB | 14.4 | 114.7 | 134.2 |

The [raw results](results/unseen-10s.tsv) include every run.
On `app2-1` both other solvers reported an optimum of 19294.25,
which excludes the pinned 19294.125. The audit flags these results
and the report exits with status 1. jkopt returned the same feasible
cost with a bound of 19294.125 and made no optimality claim.
On the 19 unflagged inputs jkopt returned ten points. Among ten
shared objectives each competitor won six, tied three and lost one
against jkopt. HiGHS won nine of 18 bound comparisons to jkopt's
two. SCIP won eight to jkopt's three. Seven tied in each comparison.

## Scope and reproduction

The release binary used `direct` at `ee9dc19`. Each solver ran on
one thread in rotating order with a 10 s solve limit and a 40 s
process limit. Builds and tests shared the host. The harness independently
checks exported jkopt points and audits reported objectives and bounds
from all solvers against the pinned references.

Selection used the [original procedure](holdout.md#selection) with
salt `jkopt-unseen-2026-12-16`, a 256 KiB compressed cap, and 20 models.
The list excluded names in tracked text at selection and had no overlap
with existing model caches. The sample is small and favors compact
models. Keep the initial results separate from development replays.

```sh
uv run scripts/select_holdout.py --restore benchmarks/unseen.tsv
mise exec -- cargo build --release --locked --features direct
uv run scripts/compare_miplib.py target/release/jkopt --manifest benchmarks/unseen.tsv \
  --solvers highs scip --seconds 10 > .cache/unseen-10s.tsv
python3 scripts/report_miplib.py .cache/unseen-10s.tsv --manifest benchmarks/unseen.tsv
```

## Replay after diagnosing the numerical stop

The [jkopt replay](results/switch-replay-10s.tsv) at `c76f016`
covered all 20 models at 10 seconds each. It proved two optima
and one infeasibility, returned 11 checked points, and reached
17 time limits. No numerical stops or audit failures remained.
The [new proof](../docs/milestones.md#milestone-70-intersect-conditional-bounds-before-branching)
is on `neos-3135526-osun`, which guided the fix. Keep the original
two-proof result for the comparison on previously unseen inputs.
