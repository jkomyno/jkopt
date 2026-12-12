---
name: pytorch-layer
description: Implement or review jkopt PyTorch layers, implicit gradients and training examples. Use for tensor contracts, autograd or a mismatch between a native solve and its PyTorch wrapper.
---

# Differentiable optimization in jkopt

Trace the actual dispatch in `python/jkopt/layer.py` before changing a solver.
CPU inequalities and explicit Cholesky can run through tensor operations too.
Use `docs/architecture.md` for the sign convention and `examples/reconcile.py`
for training a positive curvature with an ordinary PyTorch optimizer.

- Specify shapes and shared versus per-sample inputs. Keep trainable tensors as
  parameters and constants as buffers. Test a strided input and moving the layer.
  Keep the solve in float64 and check the cast back to the input dtype.
- In a custom backward, save tensors on the individual autograd context so two
  outstanding graphs can coexist. Preserve version checks for in-place edits.
  Check cache invalidation on coefficient changes and CUDA stream changes.
- Verify derivatives with an independent dense KKT solve or central differences.
  For mixed rows, plant an active set with nonzero margins. Check inactive target
  gradients, bound release, and rejection at ambiguous switching points separately.
  Check the value, curvature and compliance gradients when those inputs can train.
- For an example, check feasibility per sample and compare the held-out metric
  with a simple baseline. Keep the optimizer and data split fixed across variants.

Run `mise run check-python` to rebuild the installed wheel and exercise examples.
Reproduce a failing seed with `JKOPT_FUZZ_SEED=42 JKOPT_FUZZ_CASES=1 mise run check-python`
using the observed seed. Distinguish skipped CUDA tests from executed ones.
Pair with `gpu-kernel` when changing CUDA dispatch or timing a kernel.
