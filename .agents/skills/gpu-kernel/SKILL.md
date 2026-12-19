---
name: gpu-kernel
description: Optimize or validate jkopt CUDA and Triton kernels with local compilation, differential tests and matched forward and backward benchmarks. Use for GPU performance claims or changes to kernel dispatch.
---

# GPU experiments in jkopt

1. Record the baseline revision, proposed mechanism, shapes, seeds, tolerance,
   metric and compute budget with the results you commit. Keep the benchmark and
   numerical oracle fixed. Count host scalar reads and dynamic indexing as well
   as matrix work. Dispatch counts alone cannot establish GPU time.
2. Keep imports lazy on CPU. Specify device, dtype, strides and workspace limits,
   including padding. Launch on the input device and current stream. Preserve
   a checked tensor path for unsupported shapes and numerical failures.
3. Check locally first. For the pivot kernel, use a Linux environment with
   Triton 3.5.1 and run `python .agents/skills/gpu-kernel/scripts/compile_pivot.py`
   from the root. This generates NVIDIA binaries offline. The interpreter and
   compiler cannot establish CUDA correctness, register occupancy or speed.
4. On authorized hardware, confirm which implementation ran. Compare a mixed
   batch, partial blocks, a non-default stream, and a forced retry against
   independent answers. Check solutions and gradients before accepting times.
   Keep cold compilation separate from warm executions. For paid runs confirm
   the workspace, upload scope, timeout, retries, cost cap and final task count.
5. Use `benchmarks/torch_inequalities.py` or `benchmarks/torch_layers.py` as
   appropriate. Load the old package as `jkopt_previous` per `benchmarks/README.md`.
   Rotate methods on identical changing samples, synchronize the device around
   timing, and retain raw samples, package versions, GPU model and source hashes.
   Report medians, spread, failures, regressions and the scope of any speedup.
   Keep the previous default when evidence is inconclusive.
