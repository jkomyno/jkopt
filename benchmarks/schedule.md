# Closing the gap on neos-3046615-murg

In [three paired runs](results/milp-schedule-m1-pro.tsv) jkopt proved
**1,600** in a median **0.349 ms** of solver time and **11.042 ms**
including CLI startup, parsing and output. HiGHS 1.16.1 reached 1,639
with a lower bound of 1,548 in all three five-second trials.

| Stage | Best feasible cost | Lower bound | Gap |
| --- | ---: | ---: | ---: |
| [Previous jkopt](results/milp-domains-m1-pro.tsv), five seconds | 2,094 | 207.27 | 90.10% |
| Job insertion and root bound, one LP | 1,639 | 1,483 | 9.52% |
| HiGHS, five seconds | 1,639 | 1,548 | 5.55% |
| jkopt with permutation search | 1,600 | 1,600 | 0% |

The original root LP alone gave 192 with no incumbent. At `f3d4ba9`,
the insertion and root bound already gave the second row with
`--node-limit 1`. Increasing the time to five seconds left that gap
unchanged. At `9a1a007`, the [bounded search](../docs/architecture.md#single-machine-schedules)
finished in presolve before any LP solve.

Dividing the five-second timeout by the median jkopt times gives lower
bounds of **14,340×** for solver time and **452×** for process time to
proof. The exact ratios are unknown because HiGHS timed out. This is
one development model with a recognizable scheduling structure. These
ratios do not measure general MILP performance or time to first solution.

## Independent verification

The [Python checker](../scripts/check_schedule.py) reads the pinned MPS
through highspy. It checks the 16 jobs' release dates, due dates, pair
constraints and two objective totals. For starts s and due dates d,
the cost is bounded below by `sum(s) + sum(max(0, s−d)) − 203`.

The checker evaluates all 65,536 subsets of jobs. Within each subset
it discards a partial schedule only when another finishes no later at
no greater cost. Every continuation of the discarded schedule can be
matched or improved. This independent dynamic program gives a lower
bound of 1,600. A verified feasible point costing 1,600 proves equality.

The [original and 32 shuffled inputs](results/milp-schedule-order-m1-pro.tsv)
all attained this bound with zero measured violation. Median solver
time was 0.355 ms (range 0.280–0.399 ms). Reordering checks sensitivity
to row and column order on the same instance. Separate Rust tests compare
the root bound and complete search with exhaustive permutations on 84
generated models of two through eight jobs.

## Reproduction

Use the [MIPLIB setup](milp-9.md#reproduction). The paired runs used
an M1 Pro with 32 GiB RAM, one CPU thread, f64 and tolerance 1e-8.
The runner launched HiGHS first in each pair. Each solver had five
seconds for solving and a separate 35-second process limit.

```sh
mise exec -- cargo build --locked --release --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for trial in 1 2 3; do
  uv run scripts/compare_miplib.py target/release/jkopt --seconds 5 --wall 35 \
    --max-mib 1500 --names neos-3046615-murg > ".cache/murg-$trial.tsv"
done
uv run scripts/check_schedule.py target/release/jkopt
mise exec -- cargo test --locked --lib milp::schedule
```
