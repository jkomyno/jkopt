Archived from an untracked scratch note, `next5/gpu.md` (2026-12-19).

### H100 paired layer runs

On an NVIDIA H100 80 GB HBM3, jkopt CUDA improved both time and error
on four of five shapes against the same Rust layer on one CPU thread in
f64. The smallest problem was much slower on CUDA. Device choice remains
explicit. These are forward and backward passes on planted sparse QPs,
so the CPU comparison does not measure a general LP or SOCP solver.

| Rows | Batch | f32 time Δ | f32 error Δ | f64 time Δ | f64 error Δ |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 256 | 1 | +1,213.23% | −50.40% | +1,213.93% | −50.43% |
| 256 | 33 | −28.08% | −68.75% | −28.23% | −68.84% |
| 256 | 256 | −60.04% | −69.78% | −54.98% | −69.94% |
| 65,536 | 1 | −64.96% | −90.42% | −60.17% | −90.41% |
| 131,072 | 1 | −65.27% | −92.82% | −61.52% | −92.84% |

Each delta is 100 × (CUDA median / CPU median − 1). The error for one
pass is the largest absolute difference from the planted primal, dual,
cost gradient or target gradient. Both devices used tolerance 1e-8 and
128 iterations at most. Each matrix has three columns per row on average
in its dimensions (3m columns for m rows) and 9m nonzeros before merging
duplicates. The largest has 393,216 variables. The [120 raw passes](../../../../benchmarks/results/traces/families/layer-trials.tsv)
include round zero for each device and shape, which is excluded from
the [seven-round medians and ranges](../../../../benchmarks/results/traces/families/layer.tsv).
Only the first shape necessarily includes cold kernel compilation.
The harness rotates method order, changes the sine phase by 0.13 per
round and resets warm starts. The timer includes host transfers and gradient
assembly. Setup, generation and comparison to planted answers are excluded.
The experiment used solver revision `7827c0e` with the paired harness.
The H100 also passed the mixed-cone and quadratic CUDA smoke test.

```sh
mise exec -- cargo bench --locked --bench layer --features cuda -- cuda --paired > layer-trials.tsv
mise exec -- python3 scripts/report_layer.py < layer-trials.tsv > layer.tsv
```

