# Using jkopt in courses

jkopt is MIT-licensed and requires no license server, account, or C/BLAS system
library. It runs on CPU, Apple Silicon (`wgpu`), CUDA, and in the browser.

## Five-minute student setup

Install the Python package (Python 3.11+):

```sh
pip install jkopt
```

Optional extras:

```sh
pip install "jkopt[cvxpy]"   # CVXPY conic solver backend (LP, QP via SOCP, SOCP)
pip install "jkopt[torch]"   # Differentiable PyTorch QuadraticLayer
pip install "jkopt[scipy]"   # SciPy sparse matrix interoperability
```

`direct` (sparse factorization and LP/QP `Sensitivity`) and `wgpu` (Apple
Silicon Metal, Vulkan, and DirectX 12 GPU acceleration) are compiled into the
default wheel. For NVIDIA CUDA GPUs, install `jkopt-cuda` instead of `jkopt`.
Confirm available backends with:

```python
import jkopt
print(jkopt.has_direct(), jkopt.has_wgpu(), jkopt.has_cuda())
```

## Syllabus snippet

> This course uses **jkopt** (MIT license) for linear, mixed-integer linear,
> quadratic, and second-order cone programming assignments. No academic license
> key is needed. Install it in your Python 3.11+ environment with
> `pip install "jkopt[cvxpy]"`.

## Ready-to-run notebooks

Short, self-contained notebooks live under `examples/notebooks/`:

1. `01_lp_certificates.ipynb` — Solve an LP, inspect an infeasible/unbounded
   certificate, and verify it independently against the original problem.
   See [verification/README.md](../verification/README.md) for Lean 4 proof
   replay.
2. `02_cvxpy_and_sensitivity.ipynb` — Model in CVXPY with `JKOPT`, then compute
   analytical JVP/VJP sensitivities with `solve_and_derivative` and check them
   against finite differences.
3. `03_milp_scheduling.ipynb` — Build a mixed-integer problem with indicator
   constraints using `jkopt.Model` and cancel/poll progress with `Control`.

## Citing

See [CITATION.cff](../CITATION.cff) at the repository root (or GitHub's
**Cite this repository** button).
