Archived from papers/experiments/throwaway/decode/README.md (2026-12-16).

# Decoding an LP solution from an early iterate

Mathematical Programming Computation exploratory study, initial submission. The objective is original linear cost. Count only candidates passing the previous primal and dual check at 1e-8, per input, after parsing. One CPU thread. Start from the old frozen pure jkopt library. Keep separate outcomes for raw PDHG, binary and rational reconstruction, and local repairs. Use the same 198 MIPLIB relaxations, 91 Netlib cases and 54 eligible holdout models as the last study. Cap a trial at 250 ms. No tuning on holdout. Compare representation accuracy independently on converged points. No paid compute.

## Precision allocation and bitsets

The strongest result from this exploration concerns the precision schedule. It does not show that low precision accelerates PDHG. All tests are exploratory. Files in this directory use the same local M1 Pro CPU, pure jkopt rlib and MPS cache as the previous refinement study (in the papers repository, not archived). The rlib was rebuilt during the earlier study while that checkout was changing. No edits to jkopt or knotkit.

For a clamped iterate x, append the objective as one extra row. Divide each row by one plus the absolute value of its activity at x, including the offset in the objective denominator. Write v for one normalized column. Rounding its coordinate down by a or up by b moves the accumulated error e to either e−av or e+bv. Their weighted mean squared error, with probabilities b/(a+b) and a/(a+b), is

    ‖e‖² + ab ‖v‖².

Choose the smaller error deterministically. The final squared norm cannot exceed the sum of those charges. This is a conditional-expectation argument related to [Raghavan and Thompson](https://www.cs.cornell.edu/courses/cs6820/2022fa/Handouts/RandomRounding1987.pdf). It controls changes from the input iterate. An infeasible iterate can remain infeasible. A zero-slack equality requires exact cancellation for exact feasibility.

One more bit bisects the interval. Its saving in this upper bound is min(a,b)(a+b)‖v‖²/2. The next saving is at most half as large. Consequently the largest remaining marginal savings form a prefix per coordinate with ties resolved in prefix order. The top-budget argument in Frontier.lean (in the papers repository, not archived) applies to these increments. This gives minimum bound at a fixed integer bit budget, and Pareto efficiency for bits versus this bound when zero gains are skipped. The result is a special case of [greedy resource allocation](https://pubsonline.informs.org/doi/10.1287/opre.34.6.909). It does not minimize actual maximum error, total bytes of a complete codec, or time to solve. Balance.lean (in the papers repository, not archived) proves six statements about the rounding choice, accumulated energy, normalized slack and marginal gains. It does not verify Rust or the floating-point conversions.

### A schedule that needs no mantissas

For the shared variant the scheduler uses the input row bounds and costs as scales, replacing each actual distance product by its worst case, interval width squared divided by four. Both parties must know the matrix, eligible indices and exponents. The measured errors still use the original activity-based scales. The per-coordinate gains now form a geometric sequence with ratio 1/4.

For each positive normal initial gain, group its biased IEEE exponent E by floor(E/2). Each added bit drops exactly one band. A coordinate contributes to 44 consecutive bands, recorded by two histogram updates. Count from the top until the budget crosses a band. Every higher band is selected, and only the crossing band needs a partial selection on the low 53 bits of the original key, then index descending for ties. Reject subnormals, exponent underflow or overflow before using this shortcut. schedule.rs tests the exponent domain on every key. An implementation outside that domain needs a fallback.

On the 91 Netlib inputs all 64,712 eligible coordinates reached the boundary band. The reduction is in increments processed, not the number of eligible coordinates. At 32 bits the heap performs 1,553,088 increments from a common eight-bit start. The histogram performs one partial selection. Seven alternating release runs over the same precomputed keys, including label allocation and comparison to every reference label, gave 52.441 ms [52.248, 52.898] for the binary heap and 0.400 ms [0.365, 0.432] for the histogram. A separate macOS sample put 100 top frames in the heap. This 131× ratio excludes computing gains, packing, decoding, rounding, input parsing and solving. It compares two Rust schedules, not two LP solvers or TypeScript against Rust.

knot.sh (in the papers repository, not archived) uses the local knotkit source entrypoints for dense and Roaring bitsets, serialization and sparse selection. It uses a full sort inside the boundary as an independent reference. The selected extra bit for each coordinate is represented by one mask. The bit offset at j equals the sum of base widths below j plus the rank of j−1 in that mask. A directory stores the base prefix every 256 entries, leaving at most 255 base widths to sum. The test restores the mask, checks membership and verifies every offset against an explicit scan. The working tree at 061d737 had uncommitted sparse-selection work.

The standard serialized formats each occupied 75,064 bytes in aggregate. The custom packed bitmap occupied 8,125 bytes plus 1,224 bytes of directory, compared with 48,568 bytes for packed six-bit widths. These are schedule sizes. They exclude the common eligibility, sign, exponent, special-value and framing data, reconstructed in-memory rank structures and any cost of accessing the matrix. The raw layout stores mask bytes and accounts for four bytes per directory entry. A complete random-access vector codec has not been built.

### What changes in the numerical result

On 91 Netlib models we ran up to 256 PDHG iterations, clamped the primal and rounded the same vector within each comparison. Precision is the number of fractional bits in units of 2 raised to floor(log2(max(1,|x|))). Coordinates exact at eight bits or whose first interval crosses a box bound stay unchanged in both arms. At most 52 bits are assigned. The reported metric is maximum absolute movement of a row or objective divided by one plus its original absolute activity. We recomputed all activities from the reconstructed vector.

| Rule at 32 bits per eligible coordinate on average | Inputs at or below 1e-8 |
| --- | ---: |
| Fixed widths with balanced rounding | 29/91 |
| Value-dependent widths, metadata excluded | 86/91 |
| Shared widths, metadata excluded | 63/91 |
| Shared widths, mask and directory charged | 49/91 |

The last comparison deducts the byte-rounded mask and directory before assigning any extra bits. Uniform rounding uses the full budget. The value-dependent schedule would need width metadata or additional information at decode. When charged a flat six bits per width, the 26-bit row gives only 22 passes. This shows why counting metadata changes the decision. Column sums for the energy guarantee and maximum errors from explicit replay are distinct metrics.

### LP coverage

All three variants started independently with at most 256 pure CPU PDHG steps. Wall limits are cooperative, and late answers are excluded. The initial hypothesis that a common binary grid could solve many LPs failed. The grid scan tests signed multiples of 1/d with d in 1,2,3,4,7,15,31,255. Only enlight_hard passed this scan on MIPLIB after failing the raw check. The next attempt independently rounds each primal and dual coordinate to its closest fraction of denominator at most 16. A local repair then fixes violated rows and stationarity equations one coordinate at a time. This is related to [rational reconstruction for LP](https://soplex.zib.de/doc-3.0.1/html/EXACT.php).

The second variant infers binding rows and free variables, then solves for missing coordinates and prices through one pivoted factorization. The original implementation interleaved permutations with triangular solves incorrectly. The retained erase logs are reruns after correction. The third variant fixes only high-confidence endpoints, omits apparently slack rows and solves a smaller LP by simplex. The prior original-space checker filters all variants. An independent checked i128 replay in dyadic.rs handles integer matrices and bounds and exactly scaled binary objective coefficients. It trusts parsing. Reconstruction can abstain.

| Suite | Prior coverage | Prior plus raw | Union with decoding |
| --- | ---: | ---: | ---: |
| MIPLIB relaxations | 30/198 | 32/198 | 36/198 |
| Netlib | 15/91 | 15/91 | 17/91 |
| Holdout relaxations | 7/54 | 8/54 | 10/54 |

These are unions of separate searches. They do not measure a single fixed-budget portfolio. Some sweeps overlapped on the host. No solve speedup is inferred. The four additional MIPLIB instances beyond raw PDHG all passed exact replay. See dyadic.txt. The earlier, integer-only replay is in replay.txt. The two added Netlib objectives agree with the local reference. Other newly accepted points have floating-point checks only.

### Reproduce

From the papers root, build the dependency in a temporary directory, or use the earlier build output. The scripts write experimental results into that directory. The knotkit checkout must expose its sparse-selection package. The saved outputs are from the local checkout. Time-limited runs can differ.

```bash
src="$PWD/experiments/throwaway/decode"
out=$(mktemp -d)
lake env lean -DwarningAsError=true "$src/Balance.lean"
bash "$src/../discount/build.sh" "$HOME/work/me/jkopt" "$out"
bash "$src/run.sh" "$out" decode erase face
bash "$src/precision.sh" "$out"
bash "$src/report.sh" "$out"
bash "$src/audit.sh" "$out" > "$out/dyadic.txt"
```

The audit script selects cases from the stored study for reproducibility. The raw decode columns are file, cap, iterations, raw success, grid denominator or zero, fraction success, repair success, raw and total microseconds, deadline met, objective, raw feasibility and gap. Erase and face replace the three method fields with success, columns, rows and rank or simplex iterations. Precision logs contain name, average bit budget, eligible count, total columns, allocated fractional bits, two energy radii, two maximum accumulated changes and two maximum recomputed changes. Each pair is fixed then adaptive. The knot logs list name, eligible count, extra bits, boundary size, selected count, dense and Roaring serialized bytes, six-bit label bytes, raw mask bytes and directory bytes.
