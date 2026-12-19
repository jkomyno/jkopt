Archived from papers/experiments/throwaway/discount/README.md (2026-12-16).

# Discounted flow LP pilot

Mathematical Programming Computation, initial submission research. No manuscript yet.

- [x] Read the Principles section of poteto-mode.
- [x] Phase A. Frame. Test for 100x lower median cold solve time at relative KKT 1e-8 on one CPU thread.
- [x] Phase B. Design. Freeze the generator and residual test. Time CSR recognition, solve and checking. Exclude file I/O and common LP construction. Five alternating trials, 3 s per solve. Discard no failures. Require separation beyond the full observed ranges.
- [x] Phase C. Compare pure jkopt and hybrid with policy evaluation. Use cycles of 32 to 2048 nodes and three TNTP networks, deterministic unit supply, node 1 terminal, discount 0.99.
- [x] Phase D. Retain all rows and failures.
- [x] Phase E. Audit proofs and coverage.

One worker measures serially. Independent readers checked jkopt and the local propagation argument. No paid compute. The flow comparison was fixed. The later MIPLIB study was exploratory.

## The more useful result came from MIPLIB

The graph test in `coverage.sh` screened out all 91 Netlib and 240 MIPLIB files in their input form. It checks row senses and column entries, without presolve. That motivated an independent shortcut for bounded LPs. Like jksat's structural proposals, it can abstain. A rejection says nothing about infeasibility.

In `fold.rs`, group columns with equal costs and bounds. Assign each member the same value. Sum each row within each group. Merge rows with identical sums and bounds. Solve this restricted LP with jkopt simplex. Return the group values to all columns. Divide each row price among its copies. The pilot allows eight column groups and 32 row types. A small specialization first tries two column groups. The quotient may exclude all original optima or even be infeasible. A caller must fall back on any rejection or failed check.

The first ten probes failed (`fold-screen.txt`). Splitting groups by reduced-cost sign did not fix the two chromatic-index cases within six passes. Both already had feasible objective 3. Uniform prices gave relative gaps 0.0003721 and 0.0001860. Holding inequality prices fixed and recomputing equality prices by one sweep of orthogonal projections cut both below 2e-13. `screen.txt` records this alternative on the same ten files. `comparison.txt` records the first five-run comparison including simplex, which timed out on both. The slow implementation allocated a sparse key per row. The timed version uses fixed-size arrays and combines price repair with verification.

### What the proof buys

Write the original model as a linear cost c, bounded rows A, equalities E and variable bounds. Let x be the lifted feasible point. Let y be prices supporting the active sides of A and q reduced costs supporting x's box. If

    c - Aᵀy - q = Eᵀw,

then x is optimal. Every feasible displacement cancels the last term. The row and box terms each have nonnegative inner product with that displacement. This gives a test for a specific solution even if the partition fails to preserve other feasible points. When equality rows have disjoint support and the residual on each block is proportional to its row, one dot product divided by the squared row norm recovers each multiplier. Overlapping rows can defeat a single sweep. A successful probe with fixed group caps costs O(nnz + rows + columns) plus a bounded-size LP in the arithmetic model. There is no bound here on the fraction of LPs that pass or an improved worst-case PDHG rate.

`Shortcut.lean` proves quotientRepair, recoverPrice and liftOptimal over real finite sums. The other three lemmas concern label order, approximate prices and a path with an unreached endpoint. The path result alone does not establish an iteration lower bound. This standalone exploratory file is separate from the paper library. Lean does not verify the Rust implementation or floating-point arithmetic. `exact.rs` independently rounds to a common denominator and checks every bound, row, multiplier sign and complementary slackness with checked integers on the parsed integer models. The check is outside the timings. It validates all nine candidate optima, including both chromatic-index instances. It trusts jkopt's MPS parsing.

### Scope and timing

December 16, 2026. One Apple M1 Pro CPU thread, Rust 1.100, release jkopt from the working tree at 5aa46a7 with unrelated MILP edits. The checkout advanced during the study. Both timing binaries used the original builds. No GPU. Each invocation started a fresh solver. Pure and direct-feature hybrid use Solver::new with f64 defaults and 1e-8 tolerance. The hybrid can invoke CPU refinement. Methods ran serially in alternating order on a shared machine.

The MIPLIB models are continuous relaxations of the local source files. They need not equal the paper's processed root LPs. Of 240 files, 42 exceeded 32 MiB uncompressed. Of 198 screened, 176 returned no candidate and 13 failed verification. Nine succeeded. The timings condition on these nine. No full-suite speedup follows. Two baseline outputs had infinite support-function terms under the strict checker, so their ratios are omitted. This can happen from tiny sign errors on unbounded variables. The check is stricter there than a tolerance-based stationarity test. On the other seven the median shortcut exceeded 100x four times. Only decomp2 and fhnw-binpack4-4 stayed above 100x comparing fastest baseline to slowest shortcut. Uniform lifting alone succeeded on both. Projection made the difference on the two chromatic-index models. Averaging over all models would need actual fallback runs.

`accepted.txt` gives file, method, passes or iterations, columns, rows, nanoseconds, pass, objective, maximum scaled feasibility violation, relative gap and nanoseconds including reading and parsing. The check uses each violation divided by 1 plus the absolute activity and gap divided by 1 plus both absolute objectives. It forms the dual objective from row prices and reduced costs at their minimizing bounds. Both errors must be at most 1e-8. A second check replays the final prices outside timing. `report.txt` gives fold and PDHG medians [min,max] in ms, median ratio, conservative ratio, hybrid ratio, parsing-inclusive PDHG ratio and counts of PDHG, hybrid and uniform failures. See `exact.txt` for rational objectives.

### Flow pilot

The networks use free-flow time as cost, unit supply at each numbered node, nonnegative arc flows and a received fraction of 0.99. Node 1 and every node without outgoing roads have free disposal. This corrects the infeasible Barcelona preflight in `preflight.txt` with 90 unused IDs and one incoming-only node. These are constructed LPs. The discount variant guesses paths using discounted labels, the probe variant ignores discount in the first guess and cold chooses cheap outgoing arcs. Policy evaluation peels trees and solves remaining cycles. A 64-pass cap triggers PDHG fallback. In `trials.txt` the fields are input, method, rows, columns, status, iterations or passes, ns, pass, objective, relative primal error, dual error and gap. The external test includes nonnegativity and uses Euclidean norms. `summary.txt` gives median, min, max in microseconds and failures. A separate one-second macOS sample on the 2048-node PDHG run recorded 482 top frames in row_dot and 291 in CpuEngine::step. The shortcut took 22 policy evaluations against 82433 PDHG iterations on that input.

### Reproduce

Run from the papers root with the sibling jkopt data cache populated. The scripts use a separate temporary directory. The broad screen decompresses each model serially. The exact replay uses only the accepted set.

```bash
src="$PWD/experiments/throwaway/discount"
jk="$HOME/work/me/jkopt"
out=$(mktemp -d)
lake env lean -DwarningAsError=true "$src/Shortcut.lean"
bash "$src/build.sh" "$jk" "$out"
cd "$out"
bash "$src/coverage.sh" "$jk/.cache/benchmarks" > coverage.txt
bash "$src/broad.sh" "$jk/.cache/benchmarks" > broad.txt
bash "$src/accepted.sh" broad.txt "$jk/.cache/benchmarks" > accepted.txt
awk -f "$src/report.awk" accepted.txt
./exact $(awk '$8=="true"{sub(/.gz$/,"",$1);print $1}' broad.txt)
bash "$src/compare.sh" > comparison.txt
for city in SiouxFalls Anaheim Barcelona; do
  curl -fsSL "https://raw.githubusercontent.com/bstabler/TransportationNetworks/master/$city/${city}_net.tntp" -o "$city"
done
mv SiouxFalls road
bash "$src/trials.sh" > trials.txt
awk -f "$src/summary.awk" trials.txt
```

### Reading

- [Lu and Yang, sections 4 and 6](https://arxiv.org/html/2407.16144v2) analyze identification, local convergence and reflection. The proposed probe can run before identification.
- [Lu, Peng and Yang, sections 3 and 4](https://arxiv.org/html/2507.14051v2) describe cuPDLPx and the H100 comparison. The CPU measurements here do not replicate that experiment.
- [Grohe, Kersting, Mladenov and Selman](https://arxiv.org/abs/1307.5697) already establish LP compression through colour refinement. The contribution worth investigating is when a coarser guess can be certified by repairing equality multipliers. Novelty is open.

See the refinement study (in the papers repository, not archived) for the later coverage results and Pareto guarantees.
