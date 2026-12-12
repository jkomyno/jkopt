# Project: jkopt — Multi-backend Linear / Conic / MILP Solver in Rust

You are working inside an empty Rust repository initialized from https://github.com/jkomyno/rust-template (mise, modern Cargo layout, library + binary targets, zero default crate dependencies). The project lives at ~/work/me/jkopt.

## Goal

Build `jkopt`, a high-performance open-source solver primarily for continuous linear and conic programs (LP, convex QP, SOCP, and later SDP), with a clear path to MILP via branch-and-bound / branch-and-cut on top of the continuous relaxations.

Primary targets (in rough priority order):
- WebGPU (browser + native via wgpu)
- CUDA (NVIDIA)
- MLX / Metal (Apple Silicon)
- High-performance CPU (including SIMD)

Start with **single-node** (CPU + multi-GPU on one machine, especially NVLink-class interconnects). Architect so multi-node distribution is possible later without a full rewrite, but do **not** implement multi-node as a first-class citizen yet.

Also keep an eye on the kernel stack (matmul, SpMV, attention-style ops) so the same infrastructure can later reduce the “BLAS + Hugging Face transformers bloat tax” for custom ML experiments. PyTorch bindings can come later via PyO3 or similar.

## Design principles (apply “potetomode” / practical potato-mode thinking)

- Prefer practical, high-leverage foundations over reinventing the wheel.
- Single-node multi-GPU first; multi-node is a later optional layer.
- Algorithms that partition cleanly (especially first-order / PDHG / PDLP-style methods) are preferred for GPU and future distribution; interior-point methods are excellent for moderate-to-large continuous problems needing high accuracy but harder to distribute.
- Lessons from a world-class single-threaded SIMD SAT solver are relevant: careful memory layouts, incremental data structures, low-overhead heuristics, and systems-level intensity. That solver lives at ~/work/me/jksat — study it for data-structure and performance patterns, but recognize that continuous optimization is more linear-algebra heavy.
- Pure-Rust + good WASM/WebGPU story is highly desirable. Minimize mandatory CMake / heavy C++ deps where possible.
- Design sparse matrix / vector abstractions and solver state so they can later be partitioned (row, column, or 2D block).

## Numeric precision

Support compile-time specialization for different numeric types where it provides real leverage (Rust generics + CubeCL-style kernels make this natural and zero-cost). Priorities:

- **f64**: Essential default for correctness. Required for high-accuracy interior-point methods and classical solvers.
- **f32**: High priority. Practical and widely used on GPUs for first-order methods (PDLP/PDHG). NVIDIA cuOpt supports single/mixed/double modes. Large memory and bandwidth wins. Often paired with higher-precision residual checks.
- **f16**: Experimental / optional. Rare in pure optimization; more relevant for ML kernels or carefully scaled GPU first-order experiments. Numerical range risks are significant.
- **int4 / int8**: Low priority for the optimization core (almost exclusively ML quantization). Defer to a separate ML/kernel module if needed.

Prefer mixed-precision strategies (e.g., store matrix in f32, accumulate or check residuals in f64) over pure low precision everywhere. WebGPU and some backends have weaker f64 support, so f32/mixed becomes the practical GPU path. Avoid combinatorial explosion of full specializations.

## Embedded considerations

The solver should work well on small, power-constrained chipsets (ARM CPUs, limited RAM, modest GPUs such as Jetson-class or weaker). Real-time or near-real-time solves inside guidance loops (MPC, sequential convex programming for evasion, multi-vehicle assignment) are relevant.

**Problem tiers to support and test**:
- Tiny (<100–500 vars): real-time loops on modest ARM.
- Small (500–5k vars): onboard trajectory / assignment.
- Medium (5k–50k vars): single-node embedded GPU stress.
- Larger: desktop/GPU ceiling for comparison.

**Recommended test problems** (build progressive suites):
- Filtered standard sets: smallest Netlib LPs, small Maros-Mészáros QPs, filtered MIPLIB 2017 “easy” instances with low nnz.
- Synthetic / application-relevant: receding-horizon MPC / trajectory optimization as QP or SOCP (discretized quadrotor or fixed-wing dynamics, varying horizons, warm starts critical); keep-out / collision-avoidance SOCPs; multi-drone interceptor assignment (MILP or LP relaxations); SCP-style evasion subproblems.
- Focus on warm-start efficiency, memory footprint, and latency under tight budgets (e.g., <10–50 ms for inner loops).

**Realistic testing without specialized hardware**:
- WebGPU path on phones, low-end laptops, or browsers (many mobile GPUs support it).
- Artificial resource limits on current machine (Docker/cgroups: limited memory 1–4 GB, restricted cores, optional frequency scaling).
- Prioritize relative metrics (memory peak, warm-start ratio, scaling) over absolute desktop times. Pure QEMU is poor for performance numbers.

## Reference implementations (clone uncommitted into ./references)

Clone these (do not commit them) so you can study code, data structures, kernels, and benchmarks:

**Multi-backend kernels / compute (strongly preferred foundation):**
- https://github.com/tracel-ai/cubecl (write kernels once in Rust, targets CUDA, Metal, WebGPU/Vulkan, ROCm, CPU)
- https://github.com/tracel-ai/cubek (high-performance multi-platform kernels built on CubeCL: matmul, attention, reductions, etc.)
- https://github.com/tracel-ai/burn (uses the above; good for seeing production kernel usage)

**Solvers / algorithms:**
- https://github.com/oxfordcontrol/Clarabel.rs (modern pure-Rust interior-point conic solver — excellent reference for IPM, data structures, and Rust style)
- https://github.com/MIT-Lu-Lab/cuPDLPx (high-quality CUDA first-order LP solver, restarted Halpern PDHG)
- https://github.com/HongpeiLi/D-PDLP (multi-GPU / distributed extension ideas on top of cuPDLPx-style methods)
- https://github.com/NVIDIA/cuopt (production GPU LP / routing; study mPDLP multi-GPU approach)
- https://github.com/ERGO-Code/HiGHS (strong open-source CPU LP/MILP; useful for presolve, simplex, and overall architecture ideas)
- Pure-Rust CPU LP options for comparison: microlp, ripsolve, einheit (search crates.io)

**WebGPU-specific inspiration:**
- sundial-lp (WebGPU PDHG/PDLP solver in Rust/WASM; search crates.io or GitHub for NMitchem/sundial-lp)

**Other useful:**
- wgpu (https://github.com/gfx-rs/wgpu) for WebGPU/Metal/Vulkan portability
- faer or similar pure-Rust linear algebra if you need CPU sparse/dense primitives that avoid full BLAS

## Tools for external reading

When you need to read arXiv papers, blog posts, GitHub repositories, or other web content for inspiration or verification, **use the `unfurl` tool from jkomyno/plugins**. Prefer it over relying solely on training data or partial snippets. Unfurl relevant papers on PDLP/cuPDLP, mixed-precision linear algebra, CubeCL documentation, Mittelmann/MIPLIB notes, or drone trajectory optimization literature as needed.

## What I need from you

1. **Double-check and refine the architecture** sketched above. Point out any realistic gaps, better algorithmic starting points (IPM vs first-order vs hybrid), or better multi-backend strategies for WebGPU + MLX + CUDA + CPU. Incorporate the precision and embedded considerations.

2. **Recommend concrete data structures and libraries** to build on top of. Explicitly avoid reinventing:
   - Multi-backend kernel execution (strongly prefer CubeCL or equivalent)
   - Sparse matrix formats (CSC/CSR + GPU-friendly variants)
   - Linear algebra primitives needed by IPM or first-order methods
   - Memory management / device abstraction
   Give specific crate names, versions if relevant, and short rationale. Mention any MLX Rust bindings that are mature enough. Address how to handle precision specialization cleanly.

3. **Propose a progressive benchmark suite** with increasingly challenging entries, grounded in modern standards **and** drone/embedded relevance:
   - Netlib (classic LPs, start small)
   - Maros-Meszaros (convex QP)
   - Mittelmann LP benchmarks
   - MIPLIB 2017 (filtered “easy”/small first)
   - Synthetic MPC/trajectory/assignment/evasion problems of increasing size
   Describe how to structure a reproducible harness (instance download or generation, shifted geometric mean, solved counts, gap tracking, time limits, warm-start measurement, memory tracking) that starts tiny and grows. Include notes on testing under resource constraints without specialized hardware.

4. **Suggest an initial milestone plan** (first 2–4 concrete deliverables) that gets a working single-node continuous LP solver on at least two backends (e.g. CPU + WebGPU or CPU + CUDA) while keeping the path open for multi-GPU, MILP, precision variants, and later multi-node. Emphasize early support for f32/f64 and warm starts.

5. Flag any high-risk areas (numerical stability on GPU with lower precision, WebGPU f32 limits, MLX maturity, distribution of factorizations, embedded memory/latency, etc.) and practical mitigations.

Be concrete, opinionated where evidence supports it, and prioritize leverage. Reference specific files or patterns from the cloned repositories when helpful. Use `unfurl` for deeper reading of external sources. The SAT solver at ~/work/me/jksat is available for study of high-performance Rust systems techniques.

Use subagents + forward your context and research in paralell to `pi`'s `openrouter/google/gemini-4-neon`, then discuss the risults together and come to a proposed plan or decision collaboratively. I'll be afk for the next few hour. 
Write the main Rust interfaces + abstractions + pull the relevant repos and benchmark already, and formulate our best implementation.
You can already start working towards it. Commit as you go, for each individual unit of work. Don't commit the `docs/plans` directory.
