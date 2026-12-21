# Netlib follow-up to the interrupted run

Two CPU changes address different losses. Automatic LP selection spent
845 simplex iterations on `scsd8`. Explicit HSD missed ten checks across
77 models at two tolerances. The archived run `20261220233620159-all`
at `6850463` remains unchanged.

## Automatic LP selection

The [dispatch rule](../src/pdlp/auto.rs) now considers a Newton trial
for wide equality systems in the existing 128–511 row range. It requires
at least four columns per row and retains the existing size and work
limits. For each column with degree d, count d(d−1)/2 row pairs. Summing
these counts bounds the number of possible off-diagonal entries in one
triangle of the normal matrix. The trial requires a sum at most one sixth
of all row pairs. Row permutations leave the decision unchanged.

The count can overestimate density when many columns share the same
rows. It cannot predict numerical conditioning or the exact cost of
factorization. A trial on every wide equality model
slowed `scsd6` and `d6cube`. The bound rejects both. On `scsd8` it counts
10,474 pairs against a budget of 13,101. The solver checks the recovered
point in the original coordinates and retains its simplex fallback.

[Paired measurements](results/netlib-wide.tsv) used the existing direct
worker and a new release worker on one Apple M5 Pro, one CPU thread,
f64, 60 seconds. Each trial alternated which worker ran first. The table
gives medians over nine runs per cell in milliseconds, including setup
and excluding parsing. All 236 points passed the independent residual,
gap and reference checks in `scripts/trace_solvers.py`.

| Model | Before 1e-4 | After 1e-4 | Before 1e-8 | After 1e-8 |
| --- | ---: | ---: | ---: | ---: |
| scsd8 | 9.131 | 5.165 | 9.115 | 6.137 |
| scsd6 | 1.449 | 1.466 | 1.468 | 1.459 |
| scsd1 | 0.323 | 0.323 | 0.319 | 0.323 |
| d6cube | 10.877 | 10.868 | 10.833 | 10.866 |
| ship04l | 1.375 | 1.415 | 1.396 | 1.382 |
| wood1p | 3.331 | 3.399 | 3.316 | 3.335 |

Only `scsd8` changed iteration counts. The new route used 11 and 12
Newton steps. Five more paired trials shuffled its constraint declarations
with Python's `Random(seed).shuffle` for seeds 0–4, keeping all other MPS
records intact. Median time fell from 11.59 to 5.18 ms at 1e-4 and from
11.67 to 6.01 ms at 1e-8. These are perturbations of one model. Repeat
on unrelated wide equalities before expanding this rule.

## Explicit HSD

The [HSD solver](../src/pdlp/hsd.rs) previously checked a simplex basis
only after passing its residual test with a tiny dual residual and a
remaining primal violation. That missed both the stalled primal residuals
on the three grow models and seven points that passed the internal test
but failed the independent objective comparison.

For m rows and n columns, the solver can now try simplex once after
at least 4(m + n) embedding steps, when the worst residual is above
0.01 and at most 8 times the requested tolerance. The original tiny-dual
trigger remains available. The trial shares the deadline and iteration
count. It spends at most four times the sum of rows and columns in pivots.
For an unconverged point the remaining allowance must cover twice this
many pivots. That reserve applies to iterations only. A costly trial
can still use the remaining wall time. A replacement must have strictly smaller worst residual
within tolerance or a certificate verified on the original LP. The solver
never reads a reference objective.

[Rechecking the same 154 pairs](results/netlib-hsd-refinement.tsv) gave
154 checked optima, up from 144 in trial zero. The new run used one cold
solve per pair, one CPU thread, f64, a 60-second limit and the same two
tolerances. The archived and new measurements were separate runs and
some new solves overlapped build work. Use this comparison for accuracy
and timeouts. Per-model timing differences need repeated paired trials.

- At 1e-4 the objective checks recovered on `lotfi`, `sc205` and `ganges`.
- At 1e-8 they recovered on `capri`, `forplan`, `bnl1` and `ganges`.
- The three former 60-second timeouts at 1e-8 finished in 18.2 ms
  (`grow7`), 133.9 ms (`grow15`) and 140.0 ms (`grow22`).
- `pilot4` still took 47.9 seconds at 1e-8. The extra basis work can
  increase costs on already accurate cases. At 1e-4, `25fv47` went
  from 20,800 to 22,027 combined iterations.

### Certificate controls

Both direct workers returned independently replayable infeasibility
certificates on `cplex2`, `neos-1354092_if` and `satellites2-25_if`,
and unboundedness certificates on `pb-grow22_ub` and `ns1690781_ub`.
The trace worker called `Certificate::verify` on each original relaxation
before writing a claim. These five targeted controls used 30 seconds,
tolerance 1e-4 and the pinned inputs in [Netlib](infeasible.tsv)
and [MIPLIB](miplib-infeas.tsv). The [60-model MIPLIB proof
study](miplib-infeas.md) remains a separate experiment.

## Reproduction

Use the first 77 rows of [the manifest](netlib.tsv), checking each
compressed file against its SHA-256. Build the worker at each revision
with `mise exec -- cargo build --locked --release --features direct --bench trace --message-format=json`.
Use the emitted executable for target `trace` with `JKOPT_METHOD=auto` or
`hsd`, `JKOPT_PRECISION=f64` and `JKOPT_DEVICE=cpu`. Pass
`lp MODEL.mps 60 TOLERANCE 0 POINT` for each fresh solve and run
`trace_solvers.verify` on the exported point and manifest row with
`kind="lp"`. The paired table records the worker order within each trial.
