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

Run each notebook in a fresh Python kernel or a Colab CPU runtime. The first code cell installs its dependencies. Use **Play** to step through the solutions automatically or drag the slider to compare individual frames.

| Notebook | Topic | Colab |
| --- | --- | --- |
| [`01_lp_certificates.ipynb`](../examples/notebooks/01_lp_certificates.ipynb) | Animate the feasible region as capacity changes, inspect infeasible/unbounded certificates, verify against the original problem (see [verification/README.md](../verification/README.md) for Lean 4 replay). | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/01_lp_certificates.ipynb) |
| [`02_cvxpy_and_sensitivity.ipynb`](../examples/notebooks/02_cvxpy_and_sensitivity.ipynb) | Model in CVXPY with `JKOPT`, then compute analytical JVP/VJP sensitivities with `solve_and_derivative` and compare the local prediction with repeated QP solves as bounds become active. | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/02_cvxpy_and_sensitivity.ipynb) |
| [`03_milp_scheduling.ipynb`](../examples/notebooks/03_milp_scheduling.ipynb) | Vary the cost of expansion in an indicator MILP. Cancel and restart a solve with `Control`. | [![Open In Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/03_milp_scheduling.ipynb) |
| [`04_multi_agent_flight.ipynb`](../examples/notebooks/04_multi_agent_flight.ipynb) | Solve a one-step game and compare coordinated flight with coasting under two possible turns. | [![Open flight in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/04_multi_agent_flight.ipynb) |
| [`05_escape_games.ipynb`](../examples/notebooks/05_escape_games.ipynb) | Compare joint strategies for one-vs-many and team tag games. Animate a run to safety. | [![Open escape games in Colab](https://colab.research.google.com/assets/colab-badge.svg)](https://colab.research.google.com/github/jkomyno/jkopt/blob/main/examples/notebooks/05_escape_games.ipynb) |

The flight notebook calls the [native controller](python.md#plan-coordinated-flight) on each observation and checks assignments, costs and distances. Older wheels use saved plans from the [Rust simulation](flight.md). The [two-cart example](trajectory.md) introduces the modeling API with simpler dynamics.

## Citing

See [CITATION.cff](../CITATION.cff) at the repository root (or GitHub's
**Cite this repository** button).
