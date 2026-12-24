# Layer benchmarks

[All benchmarks](README.md)

## PyTorch layers

The [Python benchmark](torch_layers.py) times a full forward pass and the
vector-Jacobian product for costs and targets. It models training a network
behind a fixed equality projection. The shared diagonal Hessian and constraint
matrix stay constant. Costs, targets and upstream gradients change each step.
Groups have disjoint support. Coupled rows share variables with nearby rows.

Each entry is the median wall time in milliseconds across 21 passes after
three warm-ups. Input generation, setup, initial factorization and independent
validation are outside the timer. The order rotates each pass. CUDA timings
include synchronization before and after the measured work. All solvers use
float64. Every solution and both gradients are checked against an independent
full KKT solve on CPU. Any maximum absolute error above `1e-7` disqualifies
the timing. All methods passed, with worst error below `4.3e-11`.

**NVIDIA H100 80 GB**, PyTorch 2.9.1+cu128, CUDA 12.8.
[Raw times and source hashes](results/torch-h100.json)

| Case | Rows × columns | Batch | jkopt b61067e | jkopt 6920529 | qpth | Cached PyTorch |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Groups | 16 × 96 | 64 | 6.596 | 1.595 | 12.893 | 0.515 |
| Coupled | 32 × 96 | 64 | 16.388 | 1.648 | 12.972 | 0.556 |
| Coupled | 64 × 192 | 256 | 17.792 | 1.646 | 21.973 | 0.599 |

**Apple M1 Pro CPU**, PyTorch 2.15.0, one PyTorch thread.
[Raw times](results/torch-m1-pro.json)

| Case | Rows × columns | Batch | jkopt default Rust | jkopt Cholesky | qpth | Cached PyTorch |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Groups | 16 × 96 | 64 | 0.348 | 0.413 | 11.990 | 0.252 |
| Coupled | 32 × 96 | 64 | 1.977 | 0.415 | 14.551 | 0.243 |
| Coupled | 64 × 192 | 256 | 15.589 | 1.293 | 204.770 | 0.488 |

The CUDA default now reuses a checked Cholesky factor on these sizes.
The CPU default retains the Rust solver. Try `method="cholesky"` for repeated
coupled systems. The specialized PyTorch baseline was fastest throughout.
It precomputes the weighted matrix and factor, uses ordinary autograd and
omits runtime validation and residual checks. qpth 0.0.18 uses its batched
interior-point solver with the redundant inequality `0 x ≤ 1` because its
empty inequality path failed. Its extra positive-definiteness check is off.
These small synthetic workloads do not establish performance on general QPs,
larger sparse systems or workloads that update the matrix each step.

To reproduce in a separate Python 3.12 environment with PyTorch installed,
run the commands from the repository root with that environment active.
The comparison dependencies are optional. Use the CUDA command only on
an NVIDIA host. It loads the previous version from a local Git snapshot.

```sh
mise exec -- python -m pip install . 'qpth==0.0.18' 'cvxpy==1.7.5' 'numpy==1.26.4'
OPENBLAS_NUM_THREADS=1 python benchmarks/torch_layers.py --repeats 21

mkdir -p .cache/previous/jkopt_previous
for file in __init__ layer _device; do
  git show "b61067e:python/jkopt/$file.py" > ".cache/previous/jkopt_previous/$file.py"
done
PYTHONPATH=.cache/previous OPENBLAS_NUM_THREADS=1 python benchmarks/torch_layers.py --device cuda --previous --repeats 21
```

### Fixed projections

For frozen coefficients and changing costs and targets, `layer.fixed()`
precomputes a dense linear map. The following run at `12ce5ac` uses the
same workloads, validation, 21 measured passes and three warm-ups as
above. Both the linear map and cached PyTorch Cholesky factor are built
outside the timer. The benchmark includes packing the costs and targets,
one forward pass and gradients for both inputs. Neither fixed method
checks residuals in the timed region. The full jkopt layer does.

The GPU reported **NVIDIA H200** for this run. The H100 table above is
from an earlier run. Each speedup below uses the baseline on the same
device in the same run.

| Device | Case | Batch | Full jkopt (ms) | Cached PyTorch (ms) | jkopt fixed (ms) | Cached / fixed |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| M1 Pro | Groups | 64 | 0.298 | 0.206 | 0.061 | 3.37× |
| M1 Pro | Coupled | 64 | 1.971 | 0.218 | 0.083 | 2.63× |
| M1 Pro | Coupled | 256 | 14.728 | 0.465 | 0.253 | 1.84× |
| H200 | Groups | 64 | 1.726 | 0.551 | 0.287 | 1.92× |
| H200 | Coupled | 64 | 1.579 | 0.554 | 0.270 | 2.05× |
| H200 | Coupled | 256 | 1.639 | 0.596 | 0.262 | 2.27× |

Maximum absolute error for the fixed map and its two gradients was below
`6.3e-15` on these float64 batches. These are steady-state timings for
small equality projections. The map costs extra storage and setup, and
cannot represent changing coefficients or inequalities. To repeat the
current comparison, use the CPU command above or run
`python benchmarks/torch_layers.py --device cuda --repeats 21` on CUDA.
See the raw [M1 Pro](results/fixed-m1-pro.json) and
[H200](results/fixed-h200.json) samples.

### Inequality projections

The [mixed QP benchmark](torch_inequalities.py) measures one forward pass
and the gradients of a scalar loss with respect to costs and targets.
Every sample has 16 variables, one fixed-total equality and 32 bounds.
Allocation uses nonnegative variables and changing capacities. Coupled
bounds apply to linear combinations of neighboring variables. The interior
control leaves every inequality slack. Costs, targets and upstream gradients
change on each pass. The matrix and positive diagonal curvature stay fixed.

**Apple M1 Pro CPU**, PyTorch 2.15.0, one thread, nine measured passes.
[Raw timings and errors](results/inequalities-m1-pro.json)

| Case | Batch | jkopt 055cf43 (ms) | jkopt d3e4fbc (ms) | qpth (ms) | CVXPYLayers (ms) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Allocation | 32 | 5.114 | 1.433 | 10.632 | 52.311 |
| Allocation | 1,024 | 101.232 | 7.210 | 193.690 | 1,275.004 |
| Coupled | 1,024 | 102.669 | 8.416 | 205.513 | 1,352.944 |
| Interior | 256 | 3.360 | 1.162 | 43.572 | 310.576 |

**NVIDIA H100 80 GB**, PyTorch 2.9.1+cu128, CUDA 12.8, eleven measured passes.
[Raw timings, errors and source hashes](results/inequalities-h100.json)

| Case | Batch | jkopt 055cf43 (ms) | jkopt d3e4fbc (ms) | qpth (ms) |
| --- | ---: | ---: | ---: | ---: |
| Allocation | 32 | 10.415 | 4.326 | 19.424 |
| Allocation | 1,024 | 20.844 | 7.200 | 35.219 |
| Coupled | 1,024 | 20.547 | 8.391 | 34.703 |
| Interior | 256 | 3.087 | 3.102 | 20.012 |

At batch 1,024 the [active-set changes](../docs/architecture.md#differentiable-inequalities)
cut median time by 12.2–14.0× on the Mac and 2.45–2.89× on the H100.
The H100 interior median increased by 0.5% with overlapping timing ranges.
These small synthetic problems have up to 14 strictly binding inequalities
per sample. Results may differ near switching boundaries, with larger
matrices, or when training through matrix coefficients.

Each entry is the median wall time after two warm-ups. Method order rotates
each step. Inputs are already on the target device. Setup, data generation
and reference checks are outside the timer. CUDA timings include a final
synchronization. All methods use float64. qpth 0.0.18 uses its batched
interior-point method with `eps=1e-10` and the extra curvature check off.
CVXPYLayers 0.1.9 uses SCS with `eps=1e-9` and dense diffcp derivatives,
one job in each direction. This backend runs on CPU, so the CUDA comparison
excludes it.

The generator plants the optimum and multipliers. An independent CPU solve
of the full saddle system on the known binding rows supplies both reference
gradients. A maximum absolute error above `1e-5` in any output on any pass
disqualifies that timing. All passed. Worst errors across the two runs
were below `7.8e-15` for both jkopt versions, `1.5e-7` for qpth and
`4.1e-8` for CVXPYLayers. The H100 also passed 48 randomized mixed-constraint
cases checking gradients for all five input families on a separate CUDA stream.

To reproduce, use a Python 3.12 environment with the corresponding PyTorch
build. Run the CUDA command on an NVIDIA host. The optional comparison
packages are separate from jkopt's runtime dependencies.

```sh
python -m pip install 'qpth==0.0.18' 'numpy==1.26.4' 'cvxpy==1.7.5'
# CPU comparison only
python -m pip install 'cvxpylayers==0.1.9' 'diffcp==1.1.4' 'scs==3.3.2'
mkdir -p .cache/inequality-base/jkopt_previous
for file in __init__ layer _device _inequality; do
  git show "055cf43:python/jkopt/$file.py" > ".cache/inequality-base/jkopt_previous/$file.py"
done
export PYTHONPATH=python:.cache/inequality-base
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python benchmarks/torch_inequalities.py --previous --repeats 9
python benchmarks/torch_inequalities.py --device cuda --previous --repeats 11
```

#### Fused inequality solves on H100

A second run compared `0d903c7` with the [fused pivot implementation](../docs/architecture.md#fused-cuda-pivots)
at `259f61b`. Both revisions and qpth 0.0.18 ran together on an **NVIDIA
H100 80 GB** with PyTorch 2.9.1+cu128, CUDA 12.8 and Triton 3.5.1.
The four cases, seed and checks match the inequality study above. The table
uses medians of 21 synchronized forward and backward passes after two warm-ups.
The first compilation falls outside these steady-state timings.

| Case | Batch | Previous (ms) | Fused (ms) | qpth (ms) | Previous / fused | qpth / fused |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Allocation | 32 | 5.139 | 3.037 | 23.793 | 1.69× | 7.83× |
| Allocation | 1,024 | 8.127 | 3.654 | 40.162 | 2.22× | 10.99× |
| Coupled | 1,024 | 9.308 | 3.477 | 39.844 | 2.68× | 11.46× |
| Interior | 256 | 3.778 | 3.036 | 24.603 | 1.24× | 8.10× |

Fused and previous timing ranges were disjoint in all four cases. The
maximum absolute error across solutions and both gradients was below
`1.1e-14` for fused jkopt and `8.8e-15` for the previous version. All
methods passed the shared `1e-5` gate. These results cover one GPU and
small synthetic QPs with 33 rows. They exclude one-time setup costs.

The [raw report](results/fused-h100.json) includes source hashes, individual
times, CUDA tests and dispatch counters. Counting warm-ups, all 184 forward
and adjoint calls used the kernel. Three of 107,456 individual sample solves
retried with packed Cholesky. Retry time is included. The CUDA suite checked
48 mixed problems on a separate stream, strided inputs, 33 and 64 rows, and
a singular adjoint that must request recovery.

To reproduce the timings, use the CUDA environment above with a C compiler
available for Triton. In the inequality reproduction commands, extract the
previous files from `0d903c7` and use `--repeats 21`. The standalone command
prints timings and errors. The recorded run also counted nonempty returns
from `_fused_duals` and calls and sample counts in `_torch_duals`.

## Higher derivatives and replay

On an NVIDIA H100 80 GB, [eight CUDA checks](results/torch-higher-h100.json)
passed with PyTorch 2.15.0+cu132. They included an eager Hessian product
on three distinct faces, a compiled forward and first derivative with
`aot_eager`, and five replays of a captured compact projection and its
cost and target gradients. The [training example](../examples/sensitivity.py)
checked a mixed derivative and reduced held-out mean squared error from
0.05305 to 0.00000831. The measurement is a correctness run. It does
not establish throughput or a speedup over a dense solve.

On the Mac, seeds 0 through 2047 also checked compact and full projections
and double-precision Hessian products against independent dense solves.
Run the installed package with

```sh
mise run check-python
PYTHONPATH=python/tests JKOPT_FUZZ_CASES=2048 .cache/pytorch/bin/python -m unittest test_higher test_fuzz
```

## Quadratic layer

The [layer benchmark](harnesses/layer.rs) times a complete forward pass
and a vector-Jacobian product. Each sample has 768 variables and 256
soft rows. The batch shares one sparse matrix and unit diagonals. The
harness chooses primal, dual and adjoint vectors first, then constructs
inputs that make them solutions. It checks all four vectors after each
timed pass, including the warm-up. This is a synthetic workload.

```sh
mise exec -- cargo bench --locked --bench layer
mise exec -- cargo bench --locked --bench layer --features wgpu -- wgpu
mise exec -- cargo bench --locked --bench layer --features cuda -- cuda
```

On an Apple M1 Pro, each run used one untimed warm-up and seven timed
passes. The table reports the median of three run medians. Setup and
shader compilation were outside the timer. Each pass cleared the warm
start and included input packing, transfers, iteration, verification and
gradient assembly. Both paths used tolerance `1e-8`, check interval 16
and a 128-iteration budget. The GPU used double-precision refinement on
the host. Across all runs the maximum absolute error against the planted
vectors was below `1.3e-9`.

| Batch | CPU, one thread, f64 | Mac GPU, f32 | GPU samples/s |
| ---: | ---: | ---: | ---: |
| 1 | 0.169 ms | 8.011 ms | 125 |
| 32 | 5.583 ms | 11.234 ms | 2,849 |
| 256 | 44.665 ms | 25.359 ms | 10,095 |

At batch 256 the GPU achieved 1.76× the throughput of one CPU thread.
The CPU was faster at both smaller batch sizes. The separate PyTorch CUDA
experiment above uses different inputs and a different implementation.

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
128 iterations at most. Each matrix has m rows, 3m columns and 9m nonzeros before
merging duplicates. The largest has 393,216 variables. The [120 raw passes](results/traces/families/layer-trials.tsv)
include round zero for each device and shape, which is excluded from
the [seven-round medians and ranges](results/traces/families/layer.tsv).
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
