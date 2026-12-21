# MILP reoptimization on Apple M5 Pro

Replaying the [29 timeouts](results/reoptimization-m5-pro.tsv) from the
[weighted branch rule](solver-follow-up.md#milp-search) reduced the sum of
median solver times from **36.27 s to 25.17 s** in the first comparison
(`9b223ab` versus `579024d`). Four cases accounted for
9.82 s of the 11.10 s saved. Across models the geometric mean of the
before/after ratios was 1.13×. The median ratio was 1.03×.

Each build used one CPU thread and release defaults. We ran four pairs
per model, alternating order. Times exclude process startup, MPS reading
and independent verification. Each process solved a fresh model.
Peak resident memory includes the whole process.

| Measure | Before `9b223ab` | After `579024d` |
| --- | ---: | ---: |
| Sum of 29 median solve times | 36.27 s | 25.17 s |
| Sum inside main tree LP calls | 4.14 s | 4.04 s |
| Largest median peak resident size | 135.35 MiB | 135.70 MiB |
| `neos-3627168-kasai` | 14.834 s | 9.893 s |
| `neos-3754480-nidda` | 4.322 s | 2.530 s |
| `csched007` | 4.568 s | 2.880 s |
| `csched008` | 3.793 s | 2.391 s |

## Where the savings came from

On `neos-3627168-kasai`, a separate five-node run took 12.69 s with just
0.04 s inside the measured tree LP calls. In a one-second profile, 738
of 761 stack observations included the feasibility pump projection.
Its four trajectories solve copies of the same LP with different targets.
When both the matrix and its transpose pass an exact check for four
interleaved copies after scaling, the [CPU engine](../src/pdlp/engine.rs)
reads one copy's coefficients and accumulates four independent products.
Each sum keeps the original addition order. Steps that measure movement,
other layouts and thread pools retain the ordinary loop.

Sampling `markshare2` also showed time in simplex pricing and small LP setup.
The [simplex session](../src/pdlp/simplex.rs) now retains pivot vectors,
their sparse index lists and some state and residual buffers. It rebuilds
bound-dependent masks on entry, including after an interruption. Consecutive
columns in long rows can update a slice in the original order. This retains
memory until the session is dropped. Across models the median change in
peak resident size was +0.20 MiB, with a largest increase of 0.59 MiB.

The next target is [basis factorization](../src/pdlp/simplex/factor.rs).
Separate one-second samples on the baseline put `Factor::rebuild` at
the top of the stack 530 times on `cod105`. On `assign1-5-8`,
`Factor::solve` and `PackedEtas::solve` had 179 and 172 observations
against 50 for pricing. Measure sparse forward and transpose solves
separately from rebuilds. A trial that duplicated dense update vectors
and another that specialized elimination on dense rows produced mixed
timings. Neither change is in these results.

## What the checks establish

Each pass through the panel processed 104,547 nodes and 92,082 main tree LPs.
All 232 exported points passed the independent original-row and objective
checker with a feasibility threshold of 1e-8. Both binaries agreed on the
solution file hash, objective, final bound, available root bounds, stop
reason, nodes, iterations, main LP count and mixed-integer rounding rounds
on every run. These counters omit some work, including nested solves and
probes. They cannot establish an identical sequence of pivots or branches.

The budgets left 28 models at a node limit and `cod105` at an iteration
limit. No additional optimum follows from these checks. The panel informed
development. It cannot estimate a win rate on new models.

In [six additional pairs](results/reoptimization-samples.tsv) on eight
selected models, `csched007` fell from 4.495 s (4.481–4.515) to 2.837 s
(2.818–2.860). On `markshare2` the median fell from 181.59 to 167.82 ms,
with ranges of 181.17–183.64 and 167.36–168.21 ms. Another six pairs on
each of the four initial slowdowns reproduced a 2% cost on `neos-860300`.
`neos17` also slowed by 1.7% at the median. The ranges overlapped on
`neos17`, `cod105` and `ran14x18-disj-8`.

## Ordinary PDHG and the final build

The first build (`579024d`) added a cost on ordinary, unbatched LPs.
Inlining the CSR row product through the trait wrapper in `69aa729`
removed it. Six alternating pairs per model compared this build with
`9b223ab` using CPU PDHG, f64, tolerance 1e-8 and a 1,024-iteration limit.
These are throughput checks. All stopped at the limit with matching
reported results. Each cell gives the median and range in milliseconds.

| Netlib LP | Before | Final |
| --- | ---: | ---: |
| 80bau3b | 41.51 (41.37–41.71) | 35.79 (35.70–36.02) |
| bnl1 | 7.60 (7.53–7.66) | 7.18 (6.90–7.20) |
| fit2p | 86.98 (86.47–87.63) | 76.21 (75.68–76.56) |
| pilot4 | 6.99 (6.91–7.06) | 6.31 (6.22–6.48) |
| scsd8 | 11.98 (11.96–12.09) | 10.66 (10.60–10.72) |
| ship12l | 24.92 (24.85–25.11) | 22.31 (22.26–22.35) |

On 77 Netlib LPs, the CPU auto trace worker with `direct` at 1e-8 passed all
independent residual and reference checks on both builds. Objectives,
reported residuals and iterations matched.

The [final replay](results/reoptimization-confirmation.tsv) matched all
29 sets of counters, objectives, bounds and exported points from the
first comparison. All 116 point checks passed. The sum of median times
went from 37.02 s to 26.10 s. These two pairs per model overlapped build
and test work. In particular, the two new `csched007` times were 2.81
and 4.74 s. Use the separate six-pair runs to assess individual changes.

The final six-pair check on four cases showed a clear gain on
`csched007` (4.551–4.598 s to 2.790–2.813 s) and `markshare2`
(183.51–185.41 ms to 169.30–171.52 ms). The median on `neos-860300`
rose from 127.79 to 130.48 ms, with five slower pairs. The ranges
overlapped on `neos17` and the median changed by less than 0.2%.

The scratch buffers belong to the solver session. In two pairs per
budget on `markshare2`, the change in median peak resident size was
+0.20 MiB at 500 nodes, +0.19 at 5,000, −0.10 at 50,000 and −0.01 at
150,000. Both builds used about 28.55 MiB at the highest budget.

## What changed at one second

On the [38-model comparison](results/reoptimization-1s.tsv) each build
had six accepted optima, 29 timeouts and two infeasibility claims that
matched the reference. Neither infeasibility claim had an independent
proof replay. Both builds still failed the bound check on
[`supportcase26`](milp-23.md#why-the-official-audit-fails). We exclude
that case from paired scores. The relative gap target was 1e-6.

Among 35 comparable models, `579024d` improved seven bounds and
weakened three. Incumbents tied on 33 and got worse on two. The relative
gap improved on eight and worsened on two. Ties use 1e-6 times the larger
magnitude or one, whichever is greater. On `neos-3754480-nidda` a larger
incumbent increased the denominator enough to shrink the relative gap
even as both the objective and bound worsened.

For `69aa729`, seven bounds improved and three weakened. Of the 34 pairs
with checked incumbents on both sides, 33 objectives tied and one got
worse. The final build missed an incumbent on `timtab1` in this pass.
We keep that miss separate from the 34 objective comparisons.

We [repeated the losses](results/reoptimization-deadline.tsv) with six
alternating pairs each. In the first comparison, `neos-4954672-berkel`
tied on median objective and bound. The bound on `neos17` weakened in
five of six pairs. On `neos-3754480-nidda`, all six pairs in each
comparison gave 13,360.95 on the baseline and 13,615.04 on the candidate
(lower is better). The median bound also weakened. Both builds returned
incumbents on all six `timtab1` repeats, but the final build lost five
objective comparisons and tied one. These are regressions for a user
who needs the best solution available after one second.

The [root search](../src/pdlp/milp.rs) can allocate a tenth of the
remaining time to the pump. The faster build can therefore complete
more projections and pass a different incumbent to the rest of search.
In a five-node diagnostic with a one-second limit on `neos-3754480-nidda`,
the new build found 16,027 versus 16,202. The advantage reversed in full
search. Changing the node budget can itself change the search, so the
next experiment should trace improvements within each run. Keep the
global deadline and vary the projection iteration budget separately.

## Replay

Save each binary built with `mise exec -- cargo build --locked --release --bin jkopt`.
Set `BASELINE` to the path for `9b223ab`, `CANDIDATE` to `579024d` and
`FINAL` to `69aa729`. The two one-second runs use the same command with
each candidate. The revision column identifies the candidate in a pair.
The inputs must be in the MIPLIB cache. Use one fifth of each previous node
count, rounded down with a minimum of one. Cap iterations at one billion
except on `cod105`, where 1,200 iterations sample the unfinished root LP.
There is no global solve deadline here. Internal limits still apply,
including 100 ms for price projection. The harness stops on a failed check,
a mismatched result or a process taking over 60 s.

```sh
mise exec -- uv run scripts/compare_reoptimization.py "$BASELINE" "$CANDIDATE" --pairs 4
mise exec -- uv run scripts/compare_reoptimization.py "$BASELINE" "$CANDIDATE" \
  --pairs 6 --samples --names assign1-5-8 cod105 csched007 gen-ip002 markshare2 mas76 neos-3754480-nidda pk1
mise exec -- uv run scripts/compare_reoptimization.py "$BASELINE" "$CANDIDATE" \
  --pairs 6 --samples --names cod105 neos-860300 neos17 ran14x18-disj-8
mise exec -- uv run scripts/compare_reoptimization.py "$BASELINE" "$FINAL" --pairs 2 --samples
mise exec -- uv run scripts/compare_reoptimization.py "$BASELINE" "$FINAL" \
  --pairs 6 --samples --names csched007 markshare2 neos-860300 neos17
mise exec -- uv run scripts/compare_miplib.py "$CANDIDATE" --baseline "$BASELINE" \
  --seconds 1 --gap 1e-6 \
  --names $(awk -F '\t' '$4=="weighted" {print $1}' benchmarks/results/branch-pricing.tsv)
```
