# Approaches tried

This file records what jkopt tried, kept, dropped or left open. It favors the rejected and inconclusive work, because that is the part a clone would otherwise lose.

Each row names an approach, its outcome, one reason with the measured number when the source gives one, and the evidence. Outcomes use five words.

- **adopted** means the approach is in the solver or its tools.
- **rejected** means it was tried or weighed and dropped.
- **inconclusive** means the measurements did not settle it.
- **superseded** means a later approach replaced it.
- **open** means the question is still unanswered.

Evidence links of the form `L123` point at that line of a tracked file as of commit `05b2321`. Later edits can move the line. Links into [archive/](archive/) point at verbatim snapshots of git-ignored notes. Links into [attempts/](attempts/) point at patches of unmerged research branches. A bare hash is a commit on `main` or on one of those branches.

## Areas

- [LP with PDHG](#lp-with-pdhg)
- [LP with simplex, interior point and presolve](#lp-with-simplex-interior-point-and-presolve)
- [QP](#qp)
- [SOCP and cones](#socp-and-cones)
- [MILP search, cuts, presolve and heuristics](#milp-search-cuts-presolve-and-heuristics)
- [Verification, certificates and Lean](#verification-certificates-and-lean)
- [GPU, WebGPU, CUDA and Metal](#gpu-webgpu-cuda-and-metal)
- [Precision](#precision)
- [PyTorch layers](#pytorch-layers)
- [Exploratory studies from the papers repository](#exploratory-studies-from-the-papers-repository)
- [Tooling and benchmark method](#tooling-and-benchmark-method)

## LP with PDHG

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| Reformulated dual update to fix `f32` failures | rejected | `f32` solved 31 of 42 before and after the change. | [archive plans/06-discussion-record](archive/plans/06-discussion-record.md) |
| Round the dual center to `f32` on the host | rejected | It capped `f32` at 11 of 42 at 1e-8. Keeping the center in `f64` gave 42 of 42. | [archive plans/06-discussion-record](archive/plans/06-discussion-record.md) |
| Check every 200 iterations, the cuPDLPx default | rejected | On 42 instances 64 took 5,787 mean iterations against 6,396 at 200. On all 91, 200 solved 84 and 64 solved 85. | [archive audit/jkopt-foundation](archive/audit/jkopt-foundation.tsv), [archive plans/06-discussion-record](archive/plans/06-discussion-record.md) |
| Tune the Ruiz pass count (2, 4, 8, 12) | rejected | The counts ranked the same instances in different orders, so the default of 12 stays untuned. | [archive plans/05-risks](archive/plans/05-risks.md) |
| Skip the primal-weight update when a solve ends on a restart | rejected | Shifted warm start p50 rose from 4,094 to 4,741 at N=20 and from 4,350 to 4,734 at N=50. | [archive audit/jkopt-foundation](archive/audit/jkopt-foundation.tsv) |
| Guard the `f32` cast against overflow | rejected | A bound above 3.4e38 saturating to infinity means no bound, and a guard would turn solvable models into errors. | [archive audit/jkopt-foundation](archive/audit/jkopt-foundation.tsv), [archive plans/05-risks](archive/plans/05-risks.md) |
| Reach half the cold iterations with warm starts inside PDHG | rejected | Warm starts saved 25 to 40 percent. The plan moved this workload to a direct engine. | [archive plans/04-milestones](archive/plans/04-milestones.md) |
| Anderson acceleration | rejected | It needs extra vectors and per-step dot products, which break one synchronization per batch on a GPU. Not tried. | [archive plans/07-operator-theory](archive/plans/07-operator-theory.md) |
| Ishikawa, multistep and implicit Mann variants | rejected | Halpern already has the optimal O(1/k) rate and none changes a kernel. Not tried. | [archive plans/07-operator-theory](archive/plans/07-operator-theory.md) |
| Newton boost before 256 iterations | rejected | Earlier intervention reversed the warm-start advantage on a small LP. | [archive/audit/m4.tsv](archive/audit/m4.tsv) |
| Bounded polishing before active bounds stabilize | inconclusive | `bnl1` fell from 402,070 PDHG steps to 431, but `greenbea` and `greenbeb` still timed out. | [archive audit/m5](archive/audit/m5.tsv) |
| Early crossover from a 1e-4 PDHG iterate, alone or raced against full PDHG | inconclusive | Cold simplex had the lowest median on all four Netlib LPs. Automatic method selection was left unchanged. | [archive notes/m103-notes](archive/notes/m103-notes.md) |
| Restart when the fixed-point error reaches the rounding floor | open | Proposed from inexact fixed-point theory. The plan marks its effect as a guess. | [archive plans/07-operator-theory](archive/plans/07-operator-theory.md) |
| 20x speedup over HiGHS IPM on general LPs | open | Reached on structured families only. | [milestones.md L40](../../docs/milestones.md?plain=1#L40) |
| Raw restart displacement as the infeasibility certificate | superseded | It certified 8 of 29 at 0.25 s because rounding at unbounded endpoints spoils the ray. A bounded Phase I solve certified 29 of 29. | [archive/audit/m4.tsv](archive/audit/m4.tsv), [architecture.md L2333](../../docs/architecture.md?plain=1#L2333) |
| Restarted reflected Halpern PDHG as the first method | adopted | It runs on every target and partitions cleanly, but a 186-variable control LP needs about 2,300 iterations cold. | [archive plans/README](archive/plans/README.md), [archive plans/01-architecture](archive/plans/01-architecture.md) |
| Iterate on a correction to an `f64` center, so each restart refines | adopted | `f32` at 1e-8 on tiers 0 and 1 went from 11 of 42 to 42 of 42. | [archive audit/jkopt-foundation](archive/audit/jkopt-foundation.tsv), [archive plans/01-architecture](archive/plans/01-architecture.md) |
| Space the first checks of an epoch geometrically | adopted | Shifted geometric mean iterations fell from 5,783 to 5,463 at 1e-4. | `61f9f4f` |
| Geometric-mean scaling before 12 Ruiz passes | adopted | Solved counts rose (`f64` 1e-4 from 85 to 87), but `ganges` went from 1,292 to 63,448 iterations and `tuff` from 130k to 1.03M. | `353a1d7`, [archive plans/05-risks](archive/plans/05-risks.md) |

## LP with simplex, interior point and presolve

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| Sample inverse defect increments to trigger refactorization | rejected | The monitor finds off-diagonal errors, but the extra work and changed pivot paths hurt aggregate time. | [attempt](attempts/research-basis-defect.patch), `3518d37` |
| Probe an alternate dual edge after repeated zero-price pivots | rejected | It improves `dfl001` but regresses the full Netlib suite at 5e-9. | [attempt](attempts/research-dual-gain.patch), `7f9a3a9` |
| Sort reduced rows of `dfl001` by length or by last column | rejected | 2.276 s and 2.195 s against 2.110 s for the default order. | [pareto.md L624](../../benchmarks/pareto.md?plain=1#L624) |
| More aggressive supernode merging on `dfl001` | rejected | Factor entries grew from 2,232,992 to 2,482,899 and time was 2.223 s against 2.198 s. | [pareto.md L628](../../benchmarks/pareto.md?plain=1#L628) |
| Early cost perturbation, row sorting by length and interior solve of the reduced `greenbeb` | rejected | Perturbation and sorting gave inconsistent results. The interior method gave up too much precision. | [archive notes/lp8-report](archive/notes/lp8-report.md) |
| Early cost perturbation in the general simplex | rejected | It helped some seeds and slowed others. | [pareto.md L2665](../../benchmarks/pareto.md?plain=1#L2665) |
| Approximate dual weights applied to every reduced LP | rejected | It slowed `degen3`, so its use was restricted. | [pareto.md L2822](../../benchmarks/pareto.md?plain=1#L2822) |
| Drop the lower density limit in the 512 to 1,024 row trial | rejected | A postsolve and bound-edit test failed its iteration check. | [pareto.md L2914](../../benchmarks/pareto.md?plain=1#L2914) |
| Simplex on the reduced `perold` | rejected | It more than doubled solve time. | [pareto.md L2989](../../benchmarks/pareto.md?plain=1#L2989) |
| Temporary bounds on improving rays on `maros` | rejected | Fewer pivots but more elapsed time. | [pareto.md L3003](../../benchmarks/pareto.md?plain=1#L3003) |
| Two extra centrality corrections on `perold` | rejected | Little timing benefit. | [pareto.md L3005](../../benchmarks/pareto.md?plain=1#L3005) |
| Euclidean scaling without the size guard | rejected | `greenbea` went from 4,731 to 14,911 iterations. | [pareto.md L3158](../../benchmarks/pareto.md?plain=1#L3158) |
| Cheaper approximate edge weights, and merging the two forward solves | rejected | Both caused slowdowns. | [pareto.md L3166](../../benchmarks/pareto.md?plain=1#L3166) |
| Require every eliminated bound to be redundant | rejected | It slowed `maros` and `cycle`. | [pareto.md L3260](../../benchmarks/pareto.md?plain=1#L3260) |
| Dual-feasible cold start applied unconditionally | rejected | `grow22` went from 1,105 to 11,236 iterations. The adopted version is gated. | [pareto.md L3346](../../benchmarks/pareto.md?plain=1#L3346) |
| Force interior solves on all four development models | rejected | Runtime rose on `degen3` and `maros`. | [pareto.md L3363](../../benchmarks/pareto.md?plain=1#L3363) |
| Skip the initial feasibility phase and extend update chains | rejected | Timeouts or numerical failures. | [pareto.md L3365](../../benchmarks/pareto.md?plain=1#L3365) |
| Larger index lists, block maxima and other pricing policies in the dual ratio test | rejected | None improved both large target LPs. | [archive notes/gains-notes](archive/notes/gains-notes.md) |
| Packed triangular factors and wider update loops | rejected | Gains were inconsistent. | [archive notes/next5-draft](archive/notes/next5-draft.md) |
| Restart, disable scaling or suppress zero-price flips to escape dual-tie stalls | rejected | None cleared the stall on the `bienst2` child LP. | [milestones.md L1334](../../docs/milestones.md?plain=1#L1334) |
| Sparse auxiliary pricing on `greenbeb` | inconclusive | 6,770 against 7,672 pivots and 648.583 ms to 606.245 ms, with overlapping ranges. | [pareto.md L806](../../benchmarks/pareto.md?plain=1#L806), [archive notes/tri-lp](archive/notes/tri-lp.md) |
| Reachability skipping in sparse transpose solves | inconclusive | 6.355 s to 6.338 s with 46 models faster and 45 slower. | [pareto.md L3545](../../benchmarks/pareto.md?plain=1#L3545), `667f08f` |
| Cyclic projection repair with `k/(k+3)` momentum | inconclusive | The design calls it an experimental choice with no assumed contraction rate. | [architecture.md L613](../../docs/architecture.md?plain=1#L613) |
| Cut `dfl001` factorization work | open | Numerical refactorization took 581 of 757 profile samples, and `dfl001` still times out at one second. | [pareto.md L21](../../benchmarks/pareto.md?plain=1#L21), [archive notes/tri-lp](archive/notes/tri-lp.md) |
| Close the `greenbeb` and `woodw` gaps to HiGHS | open | A recheck confirmed +34.35% time on `greenbeb` and +43.48% on `woodw`. HiGHS IPM took 177 ms against 616 ms. | [archive notes/next5-screen](archive/notes/next5-screen.md), [pareto.md L24](../../benchmarks/pareto.md?plain=1#L24) |
| Root cause of the simplex failure on the `neos-3135526-osun` family | open | Presolve sidesteps it, and the simplex cause is still unknown. | [milestones.md L1298](../../docs/milestones.md?plain=1#L1298) |
| 8-wide ratio test | superseded | It slowed several wide models. The final build scans 8 wide only to collect nonzeros. | [pareto.md L3069](../../benchmarks/pareto.md?plain=1#L3069), `f4960e8` |
| Shift nonbasic costs after 128 negligible dual pivots | superseded | A planted test fell from 1,345 to 695 iterations, but two MIPLIB models lost early incumbents. | [milestones.md L1337](../../docs/milestones.md?plain=1#L1337), `c64a4bd` |
| Short equalities eliminating variables in several rows, plus least-squares row correction | adopted | The reduced `greenbeb` went from 1,522 x 3,564 to 944 x 2,994 and from 6,539 to 5,070 iterations. | [archive notes/lp8-report](archive/notes/lp8-report.md), `cdaa744` |
| Two movability masks per eight columns in the dual ratio test | adopted | The dual step share on `woodw` fell from 30.1% to 14.2%. | [archive notes/next5-draft](archive/notes/next5-draft.md) |
| Forced-zero propagation | adopted | `maros` went from 1,844 to 1,365 iterations, while `etamacro` rose from 3.410 to 4.021 ms. | [pareto.md L2236](../../benchmarks/pareto.md?plain=1#L2236), `a8abe74` |
| Larger Newton deadline for wide LPs and bounds kept as rows | adopted | It lost 50 of 89 medians to the previous build but recovered `pilot87`. | [pareto.md L768](../../benchmarks/pareto.md?plain=1#L768), [archive notes/tri-lp](archive/notes/tri-lp.md), `c737068` |
| Prefer simplex below 1.75 columns per row | adopted | `maros` went from 70.98 to 40.44 ms although iterations rose from 46 to 2,479. | [pareto.md L3579](../../benchmarks/pareto.md?plain=1#L3579), `33a85b2` |
| Count violated basic bounds every 64 tie pivots and shift once | adopted | The boundary family went from 15 of 18 to 18 of 18 optimal. The interior family rose from 11,771 to 12,562 iterations. | [milestones.md L1365](../../docs/milestones.md?plain=1#L1365), `e8178c1` |
| CPU direct engine with a cached sparse ordering | adopted | Netlib went to 91 of 91 verified at 0.142 s shifted geometric mean. | [archive audit/m5](archive/audit/m5.tsv) |
| Head-to-head time against default HiGHS on Netlib | adopted | First 2.8% slower, then 6.5% less time by median paired SGM10 over five rounds. | [archive audit/m6](archive/audit/m6.tsv) |
| Transpose write cursors one slot right of the CSR offset | adopted | 1,000 x 30,000 went from 89.38 to 27.92 us. The 40,000 x 5,000 case was slightly slower. | [archive notes/tri-micro](archive/notes/tri-micro.md), `06d48c0` |

## QP

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| Alternative centering and step-length parameters with bound elimination | rejected | The previous parameters were kept after tries on the development cases. | [pareto.md L62](../../benchmarks/pareto.md?plain=1#L62) |
| Shorter active-set scans with an inlined small dense elimination | rejected | It did not recover the prior timings (`hs76` 14.08 to 15.62 us). | [pareto.md L95](../../benchmarks/pareto.md?plain=1#L95) |
| Skip scratch updates for a prefix of each factor row | rejected | 1.003x in 13 rounds with overlapping ranges, so the branch was dropped. | [pareto.md L141](../../benchmarks/pareto.md?plain=1#L141) |
| AMD density parameter lowered from 10 to 1 | rejected | `qship04l` factor storage grew from 17,486 to 31,848 values. | [pareto.md L194](../../benchmarks/pareto.md?plain=1#L194) |
| Order trailing single-variable rows before the rest | rejected | All ten medians improved, but the `qgrow7` gap rose from 2.4e-10 to 8.4e-9. | [pareto.md L196](../../benchmarks/pareto.md?plain=1#L196) |
| Triangular solve with cached reciprocal pivots | rejected | It slowed eight of ten medians, and a second attempt lost time again. | [pareto.md L282](../../benchmarks/pareto.md?plain=1#L282), [pareto.md L949](../../benchmarks/pareto.md?plain=1#L949) |
| Reuse pivot reciprocals during sparse factorization | rejected | No gain on the seven-run median on `qbeaconf`. | [archive notes/gains-notes](archive/notes/gains-notes.md) |
| Single-predecessor shortcut in the numeric update | rejected | Ranges overlapped on all ten cases, and it added a second path. | [pareto.md L283](../../benchmarks/pareto.md?plain=1#L283) |
| Replace faer triangular solves | rejected | It slowed 13 of 21 cases. | [pareto.md L1500](../../benchmarks/pareto.md?plain=1#L1500) |
| Relax centering on small complementarity alone | rejected | `qrecipe` went from 11 to 604 iterations. | [pareto.md L455](../../benchmarks/pareto.md?plain=1#L455) |
| A 16-iteration warmup on every problem | rejected | It hurt problems that ADMM solved quickly. | [pareto.md L456](../../benchmarks/pareto.md?plain=1#L456) |
| Skip the initial ADMM steps on cold QP solves | rejected | It traded one verified case for another in two rounds. | [pareto.md L3998](../../benchmarks/pareto.md?plain=1#L3998) |
| Delay the unshifted Newton check all the way to sqrt of machine epsilon | rejected | It hurt `qrecipe` and `powell20`. The adopted rule stops at mean complementarity below 1e-6. | [pareto.md L716](../../benchmarks/pareto.md?plain=1#L716), [archive notes/tri-qp](archive/notes/tri-qp.md) |
| Filter extra ratios out of the step-length calculation | rejected | Gains were inconsistent. | [pareto.md L951](../../benchmarks/pareto.md?plain=1#L951) |
| Global centering floor from 0.02 to 0.005 | rejected | `qadlittl` went from 28 to 66 iterations, so the floor applies only to small QP trials. | [pareto.md L962](../../benchmarks/pareto.md?plain=1#L962) |
| The new centering floor on the sparse-Hessian group | rejected | Five models had higher residuals at the same step count. | [pareto.md L979](../../benchmarks/pareto.md?plain=1#L979) |
| Wider starting margin on distant bounds without coupling checks | rejected | `qrecipe` went from 11 to 592 iterations. | [pareto.md L1008](../../benchmarks/pareto.md?plain=1#L1008) |
| Eliminate only the bound rows for coupled Hessians | rejected | 1.156 s to 1.158 s with 6 of 12 faster. | [pareto.md L3747](../../benchmarks/pareto.md?plain=1#L3747) |
| Fix the active face during coupled Newton iterations | rejected | It hurt `qbeaconf`. | [archive notes/next5-draft](archive/notes/next5-draft.md) |
| Factor plan storage with cached diagonals and write cursors | inconclusive | Median ratio 1.004x, and a 25-round repeat was 0.4 to 1.0% slower on the targets. | [pareto.md L120](../../benchmarks/pareto.md?plain=1#L120), [pareto.md L158](../../benchmarks/pareto.md?plain=1#L158) |
| Inline sparse row access in the Newton loops | inconclusive | 1.014x with overlapping ranges. Kept because it leaves one implementation. | [pareto.md L309](../../benchmarks/pareto.md?plain=1#L309) |
| Defer sparse refinement on `qsctap` and `qscsd8` | inconclusive | Medians fell 11 to 16% with overlapping ranges, and PIQP stayed faster on all four. | [archive notes/tri-qp](archive/notes/tri-qp.md), `ccd231a` |
| Close the remaining gaps to PIQP | open | PIQP still won 28 of 121 shared timings, `qship04l` and `qship04s` among them. | [pareto.md L17](../../benchmarks/pareto.md?plain=1#L17) |
| Stack KKT active-set trial for 8 or fewer variables and rows | adopted | 2.94x median focused speedup. `hs21` went from 68.50 to 14.12 us. | [pareto.md L359](../../benchmarks/pareto.md?plain=1#L359) |
| Dual active-set projection for tall dense QPs | adopted | `ksip` went from 447.6259 to 0.3300 ms (1356.3x). The `dualc8` gap rose from 3.79e-11 to 9.29e-9. | [pareto.md L1794](../../benchmarks/pareto.md?plain=1#L1794), [archive notes/kfast-notes](archive/notes/kfast-notes.md), `c9a306e` |
| Row-price solve for separable equality QPs | adopted | `cont-050` went from 74.460 to 5.146 ms. | [pareto.md L1221](../../benchmarks/pareto.md?plain=1#L1221), `08bb9d0` |
| Flow-network disposal-arc trial | adopted | `aug2dqp` went from 188.47 to 18.24 ms, but primal residuals were above the previous build on all eight. | [pareto.md L1427](../../benchmarks/pareto.md?plain=1#L1427), `07319e1` |
| Eliminate one dual per bound and give Newton up to 90% of the budget | adopted | SGM10 fell from 59.7 to 51.3 ms. The largest regression was 20.1 ms on `qscfxm2`. | [pareto.md L3849](../../benchmarks/pareto.md?plain=1#L3849), `f92d118` |
| Direct Newton on sparse coupled QPs with many equalities | adopted | Median deltas of -65.26% time and -97.83% error against HiGHS on 24 new coupled QPs. | [archive notes/next5-draft](archive/notes/next5-draft.md) |
| Tridiagonal bounded-slope convex regression | adopted | `stadat1` went from 69.830 to 0.379 ms. | [pareto.md L1725](../../benchmarks/pareto.md?plain=1#L1725) |

## SOCP and cones

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| 100x on both time and error against an external solver | open | No comparison reached both thresholds. Several `chainsing` rows failed objective agreement at 1e-7. | [archive notes/next5-draft](archive/notes/next5-draft.md) |
| CBLIB coverage | open | 38 cases still miss the deadline, some spending the whole budget in setup. | [pareto.md L3893](../../benchmarks/pareto.md?plain=1#L3893) |
| SDP through eigendecomposition projections | open | Deferred because it does not fit the SpMV and elementwise kernel set. | [archive plans/01-architecture](archive/plans/01-architecture.md) |
| Derivatives of conic solutions | open | Not implemented. | [architecture.md L2430](../../docs/architecture.md?plain=1#L2430) |
| Eliminate linked square epigraphs and reduce sums of squares to one KKT system | adopted | -98.97% time against Clarabel on `chainsing-1000-2`. General SOCPs still use PDHG. | [archive notes/next5-draft](archive/notes/next5-draft.md) |
| Cap power iterations at 32 with a unit norm fallback | adopted | `chainsing-1000-3` went from 334 to 133 ms. | [pareto.md L3886](../../benchmarks/pareto.md?plain=1#L3886) |
| Fixed array for small Lorentz cones | adopted | Other cone sizes keep the general loop. No isolated number is given. | [archive notes/gains-notes](archive/notes/gains-notes.md) |

## MILP search, cuts, presolve and heuristics

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| Branch and bound on PDLP alone | rejected | Node relaxations need vertex solutions, duals and Farkas rays, which dual simplex gives. | [archive plans/01-architecture](archive/plans/01-architecture.md), [archive plans/05-risks](archive/plans/05-risks.md) |
| Implied-bound cuts in every root round | rejected | On `timtab1` they lowered the bound about 20%, so they run only when flow covers and MIR find nothing. | [conflict-cuts.md L15](../../benchmarks/conflict-cuts.md?plain=1#L15) |
| Cold restart of a failed child relaxation | rejected | On `traininstance6` it repeated the same check failure. Propagation plus a refactored parent basis replaced it. | [conflict-cuts.md L126](../../benchmarks/conflict-cuts.md?plain=1#L126) |
| Structural presolve as a general speedup | rejected | 250 ms shifted geometric mean was 221.70 against 221.71 ms. | [milp-presolve.md L66](../../benchmarks/milp-presolve.md?plain=1#L66) |
| Split 4M propagation work units equally between two row orders | rejected | It lost one early point on each sample. The retry uses 4M then 2M. | [feasibility.md L181](../../benchmarks/feasibility.md?plain=1#L181), [archive notes/m89-notes](archive/notes/m89-notes.md) |
| Initial greedy clique search | rejected | `gmu-35-40` worsened from -2,303,997.46 to -1,738,628.80. Extending violated triangles replaced it. | [milestones.md L328](../../docs/milestones.md?plain=1#L328), `851ad9f` |
| Budget-dominance cache grouped by unfinished and running tasks | rejected | It slowed the median proof from 408 to 643 ms. Exact 16-byte keys were used instead. | [milestones.md L1220](../../docs/milestones.md?plain=1#L1220) |
| Conflict learning and cardinality propagation on general MIPLIB | inconclusive | At 250 ms two objectives improved and seven worsened. `mad` went from 0.905 to 1.4108. | [conflict-cuts.md L86](../../benchmarks/conflict-cuts.md?plain=1#L86) |
| Coefficient strengthening | inconclusive | One bound rose slightly and `graphdraw-domain` worsened from 26,759 to 30,111. | [milp-presolve.md L40](../../benchmarks/milp-presolve.md?plain=1#L40) |
| Probe refresh in reliability branching | inconclusive | Four bounds improved and two worsened. `mas74` went from 15,750.06 to 18,098.03. | [milp-presolve.md L49](../../benchmarks/milp-presolve.md?plain=1#L49) |
| Graph search before RINS | inconclusive | At 1,200 nodes nine costs improved and seven worsened. `neos-911970` went from 73.41 to 126.54. | [compact.md L42](../../benchmarks/compact.md?plain=1#L42), [archive notes/m98-evidence](archive/notes/m98-evidence.md) |
| Adaptive RINS node allowance | inconclusive | Costs tied on eight models, and all 70 compact cases tied at the short cap. | [archive notes/m103-notes](archive/notes/m103-notes.md) |
| Up to eight reweighted fixed-charge relaxations | inconclusive | `b1c1s1` improved, but `tr12-30` beat one earlier result and lost to two. | [milestones.md L235](../../docs/milestones.md?plain=1#L235), `ec98a73` |
| Chain repair with up to 512 moves | inconclusive | Two models improved, but `binkar10_1` tied once and lost twice. | [milestones.md L646](../../docs/milestones.md?plain=1#L646), `baceec0` |
| Rank and fix the top k switches in quota rows | inconclusive | Three of four differences disappeared under matched budgets. | [milestones.md L1311](../../docs/milestones.md?plain=1#L1311), `f1a05d8` |
| Odd-cycle cuts from pairwise conflicts | inconclusive | Adopted, but the source points to the limits of the MIPLIB evidence. | [milestones.md L161](../../docs/milestones.md?plain=1#L161) |
| One-second development replay after cover work | inconclusive | Points went from 94 to 96, with 17 bounds better and 21 worse. | [milestones.md L997](../../docs/milestones.md?plain=1#L997) |
| Compact MILP reruns after LP and QP changes | inconclusive | One rerun had 6 bounds stronger and 19 weaker, another 13 and 12. | [pareto.md L3982](../../benchmarks/pareto.md?plain=1#L3982) |
| Column branching target of 0.51 | inconclusive | Tuned on `neos-820879` only. | [architecture.md L934](../../docs/architecture.md?plain=1#L934) |
| Batched direct-sum GPU relaxations | inconclusive | One infeasible lane can make the combined LP infeasible. General search still uses CPU simplex. | [architecture.md L2119](../../docs/architecture.md?plain=1#L2119) |
| Endpoint repair build | open | Bounds were weaker in all four repeats on `blp-ic98`, `leo2` and `unitcal_7`. | [feasibility.md L276](../../benchmarks/feasibility.md?plain=1#L276) |
| Infeasibility proof on `neos-2626858-aoos` | open | Later builds time out after 119,518 nodes, where an earlier build needed 23,157. | [pareto.md L831](../../benchmarks/pareto.md?plain=1#L831), [archive notes/tri-mip](archive/notes/tri-mip.md) |
| Broad MILP proof count against HiGHS and SCIP | open | At 60 s jkopt had 11 proofs, HiGHS 23 and SCIP 17. Gurobi proved 21 against 16 on the compact set. | [holdout.md L113](../../benchmarks/holdout.md?plain=1#L113), [compact.md L5](../../benchmarks/compact.md?plain=1#L5) |
| `supportcase26` reference dispute | open | Exact enumeration reproduced 1745.124182346033 and conflicts with the MIPLIB reference. | [milestones.md L212](../../docs/milestones.md?plain=1#L212), [pareto.md L32](../../benchmarks/pareto.md?plain=1#L32) |
| Parallel tree traversal | open | Only branch probes run concurrently. | [architecture.md L1303](../../docs/architecture.md?plain=1#L1303) |
| Single-pass propagation | superseded | Reversed and shuffled row orders found 9, 8, 7 and 7 points against 15. A short-row retry raised all-order successes from 7 to 12. | [feasibility.md L168](../../benchmarks/feasibility.md?plain=1#L168), [archive notes/m89-notes](archive/notes/m89-notes.md), `71a1ac7` |
| Annealed lateness search for critical chains | superseded | It found 30 but left the bound at 20. A later milestone proved the optimum. | [milestones.md L1099](../../docs/milestones.md?plain=1#L1099) |
| Conflict learning on the planted logic family | adopted | Median 92x over the baseline and 364x over HiGHS, on that family only. | [conflict-cuts.md L11](../../benchmarks/conflict-cuts.md?plain=1#L11) |
| Root proof of a mandatory integer cost | adopted | The `neos-1396125` bound went from 388.5524 to 1,000.0333, still far from the reference 3,000.0453373. | [archive notes/tri-mip](archive/notes/tri-mip.md), `61d3011` |
| Balanced league search | adopted | `neos-480878` worsened at ten seconds. A matched 9,000-node replay reversed it. | [holdout.md L372](../../benchmarks/holdout.md?plain=1#L372), [archive notes/m46-notes](archive/notes/m46-notes.md) |
| Binary fixing in both directions in presolve | adopted | `neos-3048764-nadi` now solves at the root. | [archive notes/gains-notes](archive/notes/gains-notes.md) |
| Group exchanges keeping one option per group | adopted | Generated assignments went from 67 of 96 to 96 of 96, against 89 for HiGHS. | [archive notes/gains-notes](archive/notes/gains-notes.md) |
| Retry the first LP without simplex scaling | adopted | No numerical stops in the 60-model replay at ten seconds. | [milestones.md L171](../../docs/milestones.md?plain=1#L171), [holdout.md L198](../../benchmarks/holdout.md?plain=1#L198), `ced27f0` |
| Dive limit of 32 dead ends | adopted | Median early time fell from 29.66 to 19.09 ms. | [feasibility.md L294](../../benchmarks/feasibility.md?plain=1#L294), `8be40d9` |
| Remove fixed columns to expose the capacity solver | adopted | 29.1x at 64 items and 13.9x at 128. | [milp-presolve.md L26](../../benchmarks/milp-presolve.md?plain=1#L26) |
| Switched-quantity capacity proof without simplex | adopted | `neos-1171448` proved -309 in 1.974 ms. | [activation.md L3](../../benchmarks/activation.md?plain=1#L3), `1b3ebcf` |
| Finite-domain reductions for previously rejected models | adopted | Seven of nine became searchable but all hit the time limit, and HiGHS had better costs. | [activation.md L42](../../benchmarks/activation.md?plain=1#L42) |

## Verification, certificates and Lean

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| Accept a residual whose worst measure is NaN | rejected | `f64::max` dropped the NaN, so an undefined point passed as optimal. Fixed to a numerical error. | `2ec4604`, [archive plans/06-discussion-record](archive/plans/06-discussion-record.md) |
| Fold repair for exact LP certificates | rejected | 21.51 ms against 537.85 ms on `decomp2`, but only one held-out exact result. Calibration gains did not generalize. | [certificate-repair.md L141](../../benchmarks/certificate-repair.md?plain=1#L141) |
| Raw PDHG plus direct rational reconstruction | rejected | Two exact results before fallback, at a median 59.36 ms against 11.24 ms for normal solving. | [certificate-repair.md L142](../../benchmarks/certificate-repair.md?plain=1#L142) |
| Full grid price repair | rejected | Three exact results before fallback at a median 61.56 ms. | [certificate-repair.md L144](../../benchmarks/certificate-repair.md?plain=1#L144) |
| Priority repair with the signed mask | rejected | It added zero beyond the union of other arms and rejected 215 of 665 price guesses. | [certificate-repair.md L151](../../benchmarks/certificate-repair.md?plain=1#L151) |
| Corrected and projected equality prices | rejected | Neither supplied a new held-out certificate. | [certificate-repair.md L157](../../benchmarks/certificate-repair.md?plain=1#L157) |
| `cf_strict`, `cf_scaled` and `cf_wide` reconstruction variants | rejected | Each added zero exact certificates on both suites. | [certificate-repair.md L183](../../benchmarks/certificate-repair.md?plain=1#L183) |
| `blocks` local-denominator diagnostic | rejected | No block-only success. | [certificate-repair.md L187](../../benchmarks/certificate-repair.md?plain=1#L187) |
| Dual recovery by grouped relaxation | rejected | Warm got 21 of 65 against 32 for normal solving with fractions and 34 for reuse. | [certificate-repair.md L294](../../benchmarks/certificate-repair.md?plain=1#L294) |
| Uniform power-of-two and slack-budget point moves | rejected | They won no selection. Per-model encoding gave most of the gain. | [certificate-repair.md L561](../../benchmarks/certificate-repair.md?plain=1#L561) |
| Ask for 1e-12 to avoid false LP optimal claims | rejected | It returned the same simplex answer. | [conflict-cuts.md L186](../../benchmarks/conflict-cuts.md?plain=1#L186) |
| Continued-fraction rational retry after normal solving | inconclusive | Development rose from 10 to 13 exact and stress stayed at 10. Kept as an opt-in flag. | [certificate-repair.md L174](../../benchmarks/certificate-repair.md?plain=1#L174), [archive papers/signed](archive/papers/signed.md) |
| Minimum primal denominator by face-divisor elimination and grid search | inconclusive | Grid hit 8 of 24 against 2, and no end-to-end speed claim follows. | [certificate-repair.md L383](../../benchmarks/certificate-repair.md?plain=1#L383) |
| Coordinate projections on faces, including a direct MIP | inconclusive | Direct found 10 checked scales, but no end-to-end speedup is established. | [certificate-repair.md L470](../../benchmarks/certificate-repair.md?plain=1#L470) |
| Checked i64 row-local replay against i128 global replay | inconclusive | Local was faster on 31 of 39, but the comparison does not isolate integer width. | [certificate-repair.md L593](../../benchmarks/certificate-repair.md?plain=1#L593) |
| Three independent recovery arms | superseded | 40 distinct successes in 13.54 s. A cascade found 44 in 7.57 s. | [certificate-repair.md L538](../../benchmarks/certificate-repair.md?plain=1#L538) |
| Three false optimal claims in 12,000 LP seeds | superseded | Fixed later by the Lean certificate work. | [conflict-cuts.md L171](../../benchmarks/conflict-cuts.md?plain=1#L171) |
| Replay Lean certificates and rejection controls in CI | adopted | The replay requires exact optima on four seeds and 37 recorded exceptions. | `995797c`, [archive notes/lean-fixes-skill](archive/notes/lean-fixes-skill.md) |
| Score solvers with one independent residual check | adopted | Native statuses disagree. Two PDLP optimal statuses failed the common gap test. | [archive audit/m5](archive/audit/m5.tsv), [archive audit/m6](archive/audit/m6.tsv) |

## GPU, WebGPU, CUDA and Metal

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| MLX as a backend | rejected | No sparse operations, a CMake and C++ build, and `f64` only on the CPU. Metal is reached through wgpu. | [archive plans/01-architecture](archive/plans/01-architecture.md), [archive plans/02-libraries-and-data-structures](archive/plans/02-libraries-and-data-structures.md) |
| `cubecl-cpu` as the CPU path | rejected | It pulls a 219 MB LLVM download. The own CPU engine is about 220 lines. | [archive plans/02-libraries-and-data-structures](archive/plans/02-libraries-and-data-structures.md) |
| Raw wgpu, sprs or nalgebra-sparse, BLAS or SuiteSparse | rejected | CubeCL already wraps wgpu, the CSR must match device buffers, and C toolchains break wasm. | [archive plans/02-libraries-and-data-structures](archive/plans/02-libraries-and-data-structures.md) |
| CubeK reduction API in place of custom reductions | rejected | CubeK reduces along a tensor dimension, and jkopt needs indexed gathers and variable segments. | [milestones.md L17](../../docs/milestones.md?plain=1#L17) |
| Explicit SIMD kernels before threads | rejected | SpMV is bound by memory traffic. Eight threads were 4.5x faster at 1M nonzeros. | [archive plans/01-architecture](archive/plans/01-architecture.md) |
| Per-iteration host round trips | rejected | One wgpu readback costs at least 0.24 ms. The engine advances batches. | [archive plans/01-architecture](archive/plans/01-architecture.md) |
| Row split threshold of 48 nonzeros | rejected | 6% slower than 128. Splitting at 128 raised wgpu Netlib from 86 to 89 solved. | [archive audit/jkopt-foundation](archive/audit/jkopt-foundation.tsv), `57c6c75` |
| Device-dependent check cadence | rejected | Worth about 10 to 20% and not an interface change. | [archive audit/jkopt-foundation](archive/audit/jkopt-foundation.tsv) |
| CUDA layer on small problems | rejected | The 256-row single problem was +1,213% slower than one CPU thread, so device choice stays explicit. | [archive notes/next5-gpu](archive/notes/next5-gpu.md) |
| GPU feasibility repair | inconclusive | Metal covers only batches of proposed points. The GPU does not run the search. | [feasibility.md L32](../../benchmarks/feasibility.md?plain=1#L32) |
| cuSPARSE or cuDSS behind the CUDA engine | open | Kept possible if CubeCL SpMV trails on real hardware. | [archive plans/02-libraries-and-data-structures](archive/plans/02-libraries-and-data-structures.md) |
| WebGPU speed on a hardware adapter | open | The headless browser run cannot establish it. | [milestones.md L14](../../docs/milestones.md?plain=1#L14) |
| Multi-GPU QPs and cones | open | Multi-GPU is LP only. | [milestones.md L30](../../docs/milestones.md?plain=1#L30) |
| Three readbacks per check | superseded | One synchronization cut `kb2` from 0.619 to 0.487 s. | `968de0a`, [archive audit/jkopt-foundation](archive/audit/jkopt-foundation.tsv) |
| Metal fast math breaking the correction design | superseded | `f32` on Metal reached 1e-8 on 41 of 42. `tuff` also fails on the CPU. | [archive audit/jkopt-foundation](archive/audit/jkopt-foundation.tsv), [archive plans/05-risks](archive/plans/05-risks.md) |
| CubeCL at 349 crates for four kernels | adopted | A contested choice. Hand-written WGSL stays the recorded fallback. | [archive plans/06-discussion-record](archive/plans/06-discussion-record.md), [archive plans/05-risks](archive/plans/05-risks.md) |
| Two H100 GPUs on one LP | adopted | Median 11.379 s against 6.567 s (1.73x), or 1.38x including setup. | [archive/audit/m4.tsv](archive/audit/m4.tsv) |

## Precision

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| `f16` for the solver | rejected | A matrix stored with three significant digits bounds how much each refinement pass contracts. Not measured. | [archive plans/02-libraries-and-data-structures](archive/plans/02-libraries-and-data-structures.md) |
| Precision allocation by bit budget on PDHG iterates | inconclusive | Value-dependent widths passed 86 of 91, but shared widths with metadata charged passed 49. It does not show low precision speeds up PDHG. | [archive papers/decode](archive/papers/decode.md) |
| cuOpt mixed mode with an `f32` matrix and `f64` vectors | open | To revisit with CUDA hardware. | [archive plans/02-libraries-and-data-structures](archive/plans/02-libraries-and-data-structures.md) |
| Solver tolerance as a bound on reference objective error | open | Relative error 1.054e-6 passed a gap of 9.55e-7. | [pareto.md L556](../../benchmarks/pareto.md?plain=1#L556) |
| Compensated dot products that keep the row side | adopted | A `2e-8` violation that rounding hid is now rejected. | [conflict-cuts.md L157](../../benchmarks/conflict-cuts.md?plain=1#L157) |

## PyTorch layers

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| Absolute adjoint stopping test | rejected | A small upstream gradient passed with no iterations and came back wrong. Samples are now solved near unit size. | `69b13c0` |
| Leave `Csr::row_dot` inlining to the compiler | rejected | Adding the sensitivity module made the quadratic layer 19% slower. | `5a8e282` |
| CUDA graph capture on the sparse path, and double backward under AOTAutograd | open | Not supported. | [architecture.md L462](../../docs/architecture.md?plain=1#L462), [milestones.md L51](../../docs/milestones.md?plain=1#L51) |

## Exploratory studies from the papers repository

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| A common binary grid to round LP iterates | rejected | Only `enlight_hard` passed the scan on MIPLIB. | [archive papers/decode](archive/papers/decode.md) |
| Decode, erase and face reconstruction from early PDHG iterates | inconclusive | The union raised MIPLIB coverage from 32 to 36 of 198. No speedup is inferred. | [archive papers/decode](archive/papers/decode.md) |
| LP folding by equal-cost column groups with price repair | inconclusive | Nine of 198 MIPLIB relaxations succeeded and 176 returned no candidate. | [archive papers/discount](archive/papers/discount.md) |
| Policy evaluation for discounted flow LPs | inconclusive | 22 policy evaluations against 82,433 PDHG iterations on one input. The pilot is not a general LP result. | [archive papers/discount](archive/papers/discount.md) |
| Signed packing for minimum edits to a certified optimum | inconclusive | Two objective rescues on 106 eligible models, with no increase over the prior portfolio. | [archive papers/signed](archive/papers/signed.md), [archive papers/signed-jkopt](archive/papers/signed-jkopt.md) |

## Tooling and benchmark method

| Approach | Outcome | Why | Evidence |
| --- | --- | --- | --- |
| Trust single timing runs on a shared machine | rejected | Load averages ranged from 2 to 37. Counts are trusted and speeds need paired runs. | [archive plans/05-risks](archive/plans/05-risks.md) |
| Cooperative timer | open | Some calls exceeded 0.5 s. | [pareto.md L1300](../../benchmarks/pareto.md?plain=1#L1300) |
| Held-out MIPLIB set chosen by salted hash | superseded | Several models later guided development, so the set now measures regressions. | [holdout.md L3](../../benchmarks/holdout.md?plain=1#L3) |
| Point checker that rounded each product before summing | superseded | It reported 1.269e-8 where the rational maximum was 8.529e-9. | [holdout.md L153](../../benchmarks/holdout.md?plain=1#L153) |
| Gurobi adapter from a second MPS parse | superseded | The parse read 422 columns on `forplan` where the reference has 421. | [pareto.md L3705](../../benchmarks/pareto.md?plain=1#L3705) |
| Cross-model design reviews with Gemini | adopted | Round 3 found a NaN residual that could pass as optimal. | [archive plans/06-discussion-record](archive/plans/06-discussion-record.md) |

## Counts

| Outcome | Rows |
| --- | ---: |
| rejected | 81 |
| inconclusive | 31 |
| open | 22 |
| superseded | 12 |
| adopted | 39 |
| total | 185 |
