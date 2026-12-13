# A capacity proof and nine finite-domain retries

On `neos-1171448`, jkopt proved the minimum of **−309 in 1.974 ms**
without simplex or branching. The [earlier jkopt run](results/miplib-sample-m1-pro.tsv)
had the same lower bound but no feasible point after five seconds.
In the [new paired trial](results/milp-domains-m1-pro.tsv), HiGHS reached
−308 with a bound of −309 at the five-second limit.

Dividing the limit by jkopt's 0.00197425 seconds gives a lower bound
of **2,532×** on the time-to-proof ratio in that trial. Even including
startup, parsing and output, jkopt took 39.084 ms, giving a lower bound
of **127×**. The timeouts leave the exact ratios unknown. These numbers
apply to one model and say nothing about time to first feasible point.

## Independent check

The objective is the negative sum of 2,457 quantities, each linked to
a binary switch. The [checker](../scripts/check_activation.py) reads
the original MPS through highspy and finds disjoint unit rows covering
each objective column exactly once.

| Rows | Quantities per row | Maximum per row | Total capacity |
| ---: | ---: | ---: | ---: |
| 63 | 24 | 3 | 189 |
| 15 | 63 | 8 | 120 |

Adding these inequalities gives a total of at most 309. A feasible
point with cost −309 therefore proves optimality. The checker uses
these specific row sizes. The [solver](../docs/architecture.md#switched-quantities)
works from incidence, coefficients and bounds without consulting model
names or reference objectives.

The [original and 32 row and column permutations](results/milp-activation-order-m1-pro.tsv)
all returned −309 with zero gap and zero measured violation when the
checker evaluated each exported point. Median solve time was 2.056 ms
(range 1.885–2.252 ms) and median process time was 41.692 ms. Seeds
1–16 informed development. The 16 additional seeds took a median of
2.047 ms. Reordering tests sensitivity to input order on the same model.

## Previously rejected models

[Finite-domain reductions](../docs/architecture.md#finite-integer-domains)
let jkopt search seven of the nine models rejected in the
[240-model sweep](results/miplib-240-m1-pro.tsv). All seven searches hit
the time limit. Four returned feasible points. HiGHS found better costs
on all four. A dash means the solver returned no point.

| Model | jkopt cost | HiGHS cost | jkopt outcome |
| --- | ---: | ---: | --- |
| gen-ip002 | −4740.098 | −4758.835 | Positive row combination |
| gen-ip054 | 6932.277 | 6871.710 | Repaired incumbent and cost cutoff |
| neos-3046615-murg | 2094 | 1639 | Integer differences |
| nu25-pr12 | 55345 | 53905 | Covering constraints |
| brazil3 | — | 640 | Time limit |
| highschool1-aigio | — | — | Time limit |
| neos-2746589-doon | — | — | Time limit |
| buildingenergy | — | — | Unsupported coupled continuous activity |
| supportcase42 | — | 40 | Unsupported free integers |

Including `neos-1171448`, jkopt proved one optimum and found five
feasible points. HiGHS proved none and found seven. The largest gap
among jkopt's feasible results was 90.1% on `neos-3046615-murg`,
compared with 5.55% for HiGHS. All ten models informed development.
The TSV's development flag comes from the earlier manifest split.

The [single-machine follow-up](schedule.md) closes the gap on
`neos-3046615-murg` and independently checks the optimum.

## Reproduction

The [runner](../scripts/compare_miplib.py) alternated solver order,
with one trial per model on an M1 Pro with 32 GiB RAM. It used jkopt
at `1b3ebcf` and HiGHS 1.16.1 via highspy, one CPU thread, f64,
tolerance 1e-8, five seconds per solve and a 35-second process deadline.
It checked exported jkopt points against the original models via
highspy and used HiGHS' own feasibility status for HiGHS. Both solvers'
results passed the checks against the pinned MIPLIB v38 references.

Follow the [MIPLIB setup](milp-9.md#reproduction) and run from the repo root.

```sh
mise exec -- cargo build --locked --release --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/compare_miplib.py target/release/jkopt --seconds 5 --wall 35 --max-mib 1500 \
  --names neos-1171448 brazil3 buildingenergy gen-ip002 gen-ip054 highschool1-aigio \
  neos-2746589-doon neos-3046615-murg nu25-pr12 supportcase42
uv run scripts/check_activation.py target/release/jkopt
```
