Archived from the untracked design notes, `README.md` (2026-12-11).

# jkopt plan

Working notes, not committed. Written 2026-12-11 after the first build session.
Each claim is marked **measured** (run here, artifact named), **inferred**
(follows from code or a cited source), or **guess**.

| File | Answers |
| --- | --- |
| [01-architecture.md](01-architecture.md) | Is the sketched architecture right, and what changes |
| [02-libraries-and-data-structures.md](02-libraries-and-data-structures.md) | What to build on, with versions |
| [03-benchmarks.md](03-benchmarks.md) | The progressive suite and the harness |
| [04-milestones.md](04-milestones.md) | Four deliverables with done-predicates, and where milestone 1 stands |
| [05-risks.md](05-risks.md) | What can go wrong and what to do about it |
| [06-discussion-record.md](06-discussion-record.md) | What Claude and Gemini agreed, disagreed on, and how it was settled |
| [07-operator-theory.md](07-operator-theory.md) | What fixed-point and monotone-operator theory changes in milestones 3 and 4 |

## The short version

1. **Start first-order, and add a direct method for the tiny tier.** Restarted
   reflected Halpern PDHG is the one algorithm that runs on every target and
   partitions cleanly. It is a poor fit below a few thousand variables: a
   186-variable control LP takes about 2,300 iterations cold (measured).
2. **One engine interface, three methods.** The session on the host owns
   everything that needs `f64` or judgment. An engine owns the matrix and the
   iterates and advances batches of steps.
3. **Mixed precision by construction.** The engine iterates on a correction to
   an `f64` center. An `f32` engine then reaches `1e-8` on Netlib as often as
   an `f64` one (82 and 82 of 91, measured). This removes the need for `f64` on
   WebGPU and Metal.
4. **CubeCL for GPUs, own code for the CPU.** CubeCL 0.11.4 behind optional
   `wgpu` and `cuda` features. No MLX. No BLAS.
5. **Milestone 1 is built.** Netlib at `1e-4`: 87 of 91 in `f64` against a
   target of 86, and 86 in `f32` against 78. One predicate is missed: warm
   starts save 25 to 40 percent of iterations against a target of 50.
6. **Gemini reviewed the plan, the code and the decision log** in a third
   round. Its confirmed bug reports are fixed. See
   `06-discussion-record.md`.
