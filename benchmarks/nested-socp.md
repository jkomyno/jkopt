# Nested squared losses in SOCP

At a tolerance of 1e-6, two CBLIB models cleared the 100× target for
both median time and maximum scaled error against Clarabel.
On `chainsing-1000-2` the deltas were **−99.032% time and −99.999980% error**.
On `chainsing-10000-3` they were **−99.122% time and −99.982846% error**.
Both models cleared both thresholds in all five individual rounds.
The paired time deltas
ranged from −99.040% to −99.004% and from −99.171% to −99.036%,
respectively. The error deltas were constant over the five rounds.
The time margins are small. A change of hardware or system load could
change that result.

Two qualifications matter. First, the worst error can improve while one
component gets worse. On the second model the dual residual increased
by 10,956.38% against Clarabel, from 3.38e-14 to 3.74e-12. Second, on
these CBLIB cases the previous jkopt build already achieved the same
precision. For `chainsing-10000-3` it also cleared the time threshold
in this replay. The new precision gains come from nested losses with
several residuals per cone.

## Why the nested cases changed

Each generated problem contains 32, 256 or 1,024 independent blocks.
A block minimizes $w u$ with $u ≥ t^2$, $t ≥ (x-a)^2 + (x-b)^2$ and
$x ≥ l$. Its minimizer is $x = \max(l, (a+b)/2)$. Coefficients and
solutions are small binary fractions. A [separate test](../scripts/test_compare_cblib.py)
constructs primal and dual witnesses from the generated matrix and checks
them in the original coordinates.

For a loss $t=\|r\|^2/(2s)$, the outer curvature multiplies
$(\partial t/\partial x_j)^2$. Squaring each residual's contribution
separately lost the cross terms whenever a variable occurred in several
residuals. At an interior minimum these contributions can cancel.
The [reverse pass](../src/pdlp/conic/epigraph.rs) now sums them by column
before squaring. It allocates scratch space only when a nested loss has
multiple residuals and nonzero outer curvature.

The trial also indexes the defining equalities in one row scan,
eliminating a full sparse transpose. It recovers the cone multipliers
once the projected Newton steps have converged. The [original KKT check](../src/pdlp/kkt.rs)
keeps the local feasibility test even on zero-offset cones. A failed
trial still consumes its iteration and time budgets before PDHG runs.
No solver tolerance or stopping threshold changed.

The [old profiles](results/traces/nested/profiles-before/cases.tsv) put
63–70% of the samples for the 1,024-block controls in the PDHG step.
In the [new profiles](results/traces/nested/profiles-final/cases.tsv),
65–68% were in the epigraph solve and 17–20% in verification.
These shares identify where time goes within each build. Timing trials
ran separately from sampling, compilation and verification jobs.

[Clarabel’s separate timers](results/traces/nested/clarabel.txt) put
79–81% of interior-point iteration time into KKT updates and solves
on the generated models. The linked-square trial skips that linear
system. [CBLIB phase timers](results/traces/families/clarabel.txt)
are available from the earlier experiment.

## Measurement

The comparison uses one thread on an Apple M1 Pro. Each model gets five
rounds, reversing order between rounds. Both builds use the same Clarabel
0.11.1 runs. Timers include construction, all attempted solves and the
solver's own checks. Parsing, process startup, point export and the
independent check are outside the timer. The time limit is three seconds
for the chainsing-10000 series and one second otherwise.

Each delta is 100 × (jkopt median / peer median − 1). Negative is better.
Error is the largest of the scaled primal linear and cone residuals,
dual residual and gap on the original instance. A pair needs checked
answers within budget, objective agreement, and, for the generated
models, agreement with the known optimum. The same tolerance applies
to the solve and the checks. A dash means at least one pair failed.
The 100× target requires both unrounded deltas to be at most −99%.

## Five-round results

The stricter CBLIB run put `chainsing-1000-3` just across the cutoff
at **−99.003% time and −99.999625% error** against Clarabel. Only three
individual trials cleared the time threshold, with paired time deltas
from −99.039% to −98.961%. The table uses the ratio of medians.
Omitted comparisons on CBLIB failed objective agreement even though
both solvers passed the residual checks.

For the generated controls, seeds 185 and 186 exposed the curvature
error. Seeds 817 and 818 were reserved until the fix was frozen.
Across both tolerances, jkopt matched every analytic objective in
all 120 trials and passed all residual checks. The old build passed
75 of 120. The fix took 8–10 iterations across these trials, avoiding
the previous fallback to PDHG.

At 1e-6 Clarabel missed the known objective tolerance on seven of
twelve models. At 1e-8 it missed on three. For the five comparable
reserved models at 1e-8, the median of per-model deltas against
Clarabel was **−97.555% time and −99.999209% error**. None of the
generated controls reached 100× on both measures against Clarabel.

### CBLIB against Clarabel

| Model | Time Δ at 1e-6 | Error Δ at 1e-6 | Time Δ at 1e-7 | Error Δ at 1e-7 |
| --- | ---: | ---: | ---: | ---: |
| `chainsing-1000-1` | −98.132% | −99.9999981% | −98.080% | −99.9999981% |
| `chainsing-1000-2` | −99.032% | −99.9999804% | — | — |
| `chainsing-1000-3` | −98.976% | −99.9999932% | −99.003% | −99.9996245% |
| `sambal` | — | — | −80.303% | −99.9998463% |
| `chainsing-10000-1` | −98.176% | −99.9998258% | −98.305% | −99.9998258% |
| `chainsing-10000-2` | — | — | — | — |
| `chainsing-10000-3` | −99.122% | −99.9828461% | — | — |

The full comparisons include timing ranges and individual error components in [cones](results/traces/nested/cones.tsv), [cones-tight](results/traces/nested/cones-tight.tsv), [large-cones](results/traces/nested/large-cones.tsv), [large-cones-tight](results/traces/nested/large-cones-tight.tsv).

### Generated controls against Clarabel

| Model | Time Δ at 1e-6 | Error Δ at 1e-6 | Time Δ at 1e-8 | Error Δ at 1e-8 |
| --- | ---: | ---: | ---: | ---: |
| `nested-32-185` | −95.398% | −99.9999918% | −96.027% | −99.9997636% |
| `nested-32-186` | — | — | — | — |
| `nested-32-817` | — | — | — | — |
| `nested-32-818` | −95.231% | −99.9999951% | −95.883% | −99.9997492% |
| `nested-256-185` | −97.223% | −99.9999959% | −97.580% | −99.9973925% |
| `nested-256-186` | −97.220% | −99.9999900% | — | — |
| `nested-256-817` | — | — | −97.555% | −99.9994366% |
| `nested-256-818` | — | — | −97.535% | −99.9988377% |
| `nested-1024-185` | −97.840% | −99.9999918% | −97.948% | −99.9997435% |
| `nested-1024-186` | — | — | −97.925% | −99.9986580% |
| `nested-1024-817` | — | — | −97.955% | −99.9992094% |
| `nested-1024-818` | — | — | −97.975% | −99.9987554% |

The full comparisons include timing ranges and individual error components in [nested](results/traces/nested/nested.tsv), [nested-tight](results/traces/nested/nested-tight.tsv).

## LP experiments

The [follow-up on forced zeros](propagation.md) revisits both LP losses
with automatic HiGHS and its interior-point method.

The [basis profiles](results/traces/families/profiles-deadline/cases.tsv)
suggested sharing the forward solve between the entering column and the
steepest-edge update. I discarded three experiments. In the
[probe summaries](results/traces/nested/lp-probes.tsv) and
[raw trials](results/traces/nested/lp-probes-trials.tsv), `after` labels
the discarded build for that experiment.

* `fused` shared a factor traversal on dense dual pivots without flips.
  It helped some models, slowed `stocfor2` and missed one `greenbea`
  deadline in seven rounds at 1.5 seconds.
* `dense` delayed rebuilding the violation mask after dense solves.
  It slowed the sparse `80bau3b` control.
* `row` zeroed basic prices inside the contiguous reduced-cost update.
  It slowed all three controls.

The last two probes used three rounds at one second and also contained
conic work in progress. These were exploratory runs. No change to
simplex survived. On the [final five-round replay](results/traces/nested/lp-recheck.tsv)
at 1e-8, `greenbeb` measured **+32.71% time and −83.82% error** against
HiGHS 1.16.1. On `woodw` the deltas were **+44.23% time and +65.95%
error**. Both builds passed `greenbea` but the HiGHS primal residual
exceeded the threshold, so the replay omits peer deltas.

The [single-round screen](results/traces/nested/continuous-screen.tsv)
covered 91 Netlib LPs and 138 Maros QPs at 250 ms each. Both builds
passed the same 214 models and hit the limit on the same 15. All
214 checked pairs had unchanged maximum error. This screen compares
the builds directly and has no external timing baseline.

## Reproduction

Build the [direct trace worker](tracing.md#reproduce) at `cc03dae` and
`b50687f`. Use the scripts from `0e290a4` or later. Each comparison
records every attempt, including the rows omitted from percentage
comparisons.

```sh
for group in nested nested-tight cones cones-tight large-cones large-cones-tight lp-recheck continuous-screen; do
  mise exec -- uv run scripts/compare_workers.py "$before" "$after" "$group" \
    --summary "$group.tsv" > "$group-trials.tsv"
done
# Install each worker as .cache/trace/bin/jkopt and use fresh output directories.
mise exec -- uv run scripts/trace_solvers.py "$raw" --suite nested cblib \
  --limit 3 --window .15 --name nested-{32,256,1024}-{185,186,817,818} \
  sambal chainsing-1000-{1,2,3} chainsing-10000-{1,2,3}
mise exec -- python3 scripts/report_traces.py "$raw" "$out"
mise exec -- uv run scripts/trace_solvers.py "$timers" --suite nested \
  --limit 3 --window .15 --clarabel-timers > clarabel.txt
```
