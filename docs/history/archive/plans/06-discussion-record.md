Archived from the untracked design notes, `06-discussion-record.md` (2026-12-11).

# Discussion record: Claude and Gemini

The brief asked for the research to be forwarded to Gemini
(`openrouter/google/gemini-4-neon`, through `pi`) and for a joint decision.
Three rounds ran in one `pi` session. The prompts were kept in a session
scratchpad and are not preserved.

## Round 1: independent proposals

Both sides were given the brief and the research digests and asked for a
design before seeing the other's.

Agreed in round 1:

- Restarted Halpern PDHG first. Interior point or ADMM later for small,
  accurate solves.
- No MLX.
- A coarse engine interface, with the host deciding restarts and termination.
- Residuals always verified in `f64` on the original problem.

Contested in round 1 and settled in round 2:

- CubeCL behind optional features with an own CPU engine, against raw wgpu.
- A non-generic public solver with precision chosen at run time.
- The bounded-form problem, with QP and cones appended later and LP bounds
  never converted to cones.

## Round 2: Gemini reviews the code

Gemini read `src/pdlp/` and returned six findings and a four-milestone plan.

| Finding | Outcome |
| --- | --- |
| Primal weight update lacks cuPDLPx's safeguards | **Taken.** Added the best-weight fallback and the residual-ratio guard. The guard needed a correction Gemini did not anticipate: a residual of exactly zero, or at rounding level, must not count as imbalance. `fit1d` regressed until that was fixed. |
| Power iteration starts from an all-positive vector | **Taken.** |
| A restart is forced on the first check of every solve, including warm ones | **Taken.** |
| An extra readback at the start of every epoch | **Taken.** |
| An iteration runs when the limit is zero | **Taken.** |
| `max`/`min` swallow NaN and the `f32` cast can overflow | **Deferred.** Recorded as risk 5. The host check prevents a wrong answer. |
| Scaling scalars frozen on data updates | **Deferred.** Recorded as risk 10. |
| Geometric-mean scaling before Ruiz | **Not yet tried.** Listed under risk 6. |

## Where measurement overruled an opinion

- **Check cadence.** Gemini argued for 200 iterations between checks, as
  cuPDLPx uses. Measured on 42 Netlib instances: 5,787 mean iterations at 64
  against 6,396 at 200. Kept 64, and later spaced the first checks of an
  epoch geometrically for a further gain to 5,463.
- **Why `f32` failed.** Gemini ranked missing safeguards and scaling as the
  cause. Claude's first fix, a reformulated dual update, was also wrong: 31 of
  42 before and after. A trace on `recipe` showed `f32` matching `f64` until
  the fixed-point error reached about `2e-5` and then stalling on noise. That
  pointed at cancellation in absolute coordinates, and the correction design
  followed. Neither side had proposed it in round 1.
- **Rounding the dual center.** Claude's first version of the correction
  design rounded the dual center to `f32` on the host. That capped `f32` at
  11 of 42 at `1e-8`. Keeping the center in `f64` and letting the engine
  round its own copy gave 42 of 42.

## Round 3: Gemini reviews the plan and the decision trail

Gemini was given the six plan files, the recorded results, the raw result
files, the code, and the decision log, and asked to find unsupported claims.
Every item was checked against the code before acting.

| Finding | Outcome |
| --- | --- |
| A NaN residual can pass as optimal, because `f64::max` drops NaN | **Confirmed and fixed** (`2ec4604`). The most serious finding of the three rounds. |
| An iteration limit that falls on the first step of an epoch returns the point before that step | **Confirmed and fixed** (`23c735b`). |
| `warm_start` accepts NaN and infinity | **Confirmed and fixed** (`23c735b`). |
| A check spacing below 8 is silently raised to 8 | **Confirmed and fixed** (`23c735b`). |
| The weight update still runs when a solve ends on a restart | **Tried and reverted.** Skipping it made the shifted warm start slower at two of three horizons. The update carries useful state into the next solve. |
| The `f32` cast can overflow | **Rejected with a reason.** See risk 5. |
| Tier sizes, the largest Netlib size, and "iteration counts differ by under 1 percent" were wrong or loose in the plan | **Corrected.** |
| The 60 s and control-loop numbers had no raw files | **Corrected.** Raw outputs were kept locally and are not preserved. |
| The worst objective error was defined and not reported | **Corrected** in `benchmarks/README.md`. |
| Round 1 agreements were overstated | **Corrected** above. |
| Check cadence was decided on iterations and small instances only | **Re-measured** on all 91: 84 solved at 200 against 85 at 64. Kept 64. Wall time on a GPU is still open and belongs to milestone 2. |
| Geometric-mean scaling was skipped while the milestone missed by one | **Tried and adopted** (`353a1d7`). Solved counts rose at both tolerances and both precisions. See risk 6b for the cost. |
| CubeCL costs 349 crates for four kernels, with a cuSPARSE fallback already budgeted | **Open disagreement.** Claude keeps CubeCL for the single kernel source across WebGPU and CUDA. The fallback to hand-written WGSL is recorded as risk 2. Decide after the milestone 2 kernels exist. |

Gemini's answer on milestone order: the GPU engine first, kept lean, because
every abstraction so far is a bet on GPU execution that has not run inside the
solver, and Metal's fast math could break the correction design. Claude
agrees. That is the recommendation in `04-milestones.md`.

Gemini's three plan changes, all taken: fix the confirmed bugs before
milestone 2, make `f32` at `1e-8` on Metal a milestone 2 predicate, and
compare the GPU engine against both one-thread and multi-thread CPU.
