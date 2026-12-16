# LP certificate repair experiment

## Frozen protocol

Use the CPU release example without optional features. Fit prices using
only the parsed minimization LP and its PDHG iterate. Do not feed solutions,
fold output or reference values into either repair. Relax integrality and
skip indicators and nonlinear models. Restrict exact replay to integral
finite data of absolute value below 1e9, including the offset. Infinity
is represented separately. An unsupported LP goes to the ordinary automatic
solver and is excluded from the integral cohort.

The calibration set consists of decomp2, neos-3004026-krka and the
development inputs listed in the reproduction section. Reserve every
cached model from the unseen, transfer and difficult manifests for the
first held-out measurement (64 files). These were outside the three
original signed-repair sweeps. Other solver experiments have used them.

Give each arm one second of wall time from parsing in-memory MPS text to
original-coordinate replay. Exclude file I/O and decompression. Rotate the
starting arm between inputs. Stop launching speculative work halfway
through the budget. Deadlines are cooperative. Count any result after
one second as a miss, including a late exact replay.

* Normal runs the automatic solver directly.
* Raw uses at most 256 CPU PDHG iterations, 250 ms and tolerance 1e-8.
  Try direct rational reconstruction, then verify the 1/30 primal and
  integer dual guess without edits.
* Fold groups at most eight classes of identical cost and bounds and
  32 row signatures, solves the small LP, lifts it and projects equality
  prices. The grouped solution is only a guess.
* Full and priority start with the same PDHG and direct reconstruction
  as raw. Freeze the primal guess at round(30x). For each price denominator
  in 1, 2, 3, 4, 5, 6, 8, 10, 12, 16, 24, 30, 48, 60 try rounded prices,
  up to four sweeps of equality correction, and an independent projection
  of equality prices with the other prices held fixed. Skip corrections
  identical to the rounded vector. Reject missing supported endpoints
  before moving. Full uses four unrestricted passes. Priority ranks the
  signed mask first and retries unrestricted moves on failure.
* Every failed arm can use the remaining time for a fresh automatic solve.
  A floating solver status alone never earns an exact solve. Direct
  reconstruction proposes common denominators up to one million per vector.
  Only checked integer replay of feasibility, endpoint support and equal
  primal and dual costs on the original parsed model accepts a result.

Compare priority with the union of raw, fold and full, both before fallback
and end to end. Also compare both repairs with the raw and fold union.
Record losses against normal and against the other arms. Union coverage is
a diagnostic upper envelope across independent runs.

## Reproduction

Development inputs include chromaticindex1024-7, chromaticindex512-7,
cod105, neos-1171737, neos-950242, neos859080, fhnw-binpack4-4 and
enlight_hard alongside the two calibration targets.
