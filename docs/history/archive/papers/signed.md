Archived from papers/experiments/throwaway/signed/README.md (2026-12-16).

# Minimum edits to a certified LP optimum

Exploratory work for Mathematical Programming Computation, initial submission.
The objective pair is original LP cost and count of coordinates changed from a
specified rounded guess. No bound on runtime or iteration count follows.

## Certificate

Stack the original rows and variable bounds as B = [A; I]. Set row prices to y
and box prices to c − Aᵀy. For positive prices require the lower endpoint, for
negative prices require the upper endpoint, and for zero prices keep the interval.
An infinite required endpoint rules out these prices. A point satisfying the
resulting intervals is globally optimal. Every other optimum satisfies them too.
Indeed the objective difference equals a sum of nonnegative price times activity
differences from this point. Equality forces each term to vanish.

For each failed interval at x, orient the violated side as aᵢ z ≥ bᵢ. Mark bit
2j+1 when aᵢⱼ is positive and j can increase within the target box, or bit 2j
when aᵢⱼ is negative and j can decrease. Select rows whose masks are pairwise
disjoint. Each selected row requires a strictly helpful edit. Opposite directions
of the same variable cannot both occur in z−x. Thus k selected rows prove a lower
bound of k distinct edits, even for real-valued competitors outside our grid.
An exact optimum with k edits is closest in Hamming distance among **all** optima.
This establishes Pareto optimality. No claim is made for an unmatched bound.
A failed price guess can leave the target empty. Never prune the original LP on
the strength of that failure. For feasibility alone use all zero prices and costs.

An example with x = 0 and free variables is z₁ + z₂ ≥ 1 and −z₁ + z₃ ≥ 1.
Unsigned packing gives one. Signed packing gives two, attained by (0,1,1).

## Measurements

We scanned 91 Netlib, 240 MIPLIB and 60 holdout files. The size cap excluded 42,
six had indicators and 211 had nonintegral or out-of-range coefficients or costs.
Of 132 remaining models, 127 supported the feasibility probe and 106 supported
integer prices. These are LP relaxations. Each probe uses the pure CPU jkopt
solver for at most 256 iterations with a cooperative 250 ms limit. No solution
file or fold output enters the blind or probe runs. The 1/30 grid was chosen
after observing a denominator of 30 in the separate oracle run. It is exploratory.

Both searches try four passes, prioritizing signed incidences helping many failed
rows, then large coefficients. A move must exactly reach the target endpoint on
the chosen grid. Masked search permits directions in the signed packing union.
Full search permits either direction. Both replay all constraints. This is a
heuristic even when a minimum repair exists. The comparison measures coverage
under equal pass caps. Preprocessing, support counting and scans have different costs.

| Target and primal grid | Eligible | Already pass | Masked rescues | Full rescues | Tight full rescues |
| --- | ---: | ---: | ---: | ---: | ---: |
| Feasibility 1/16 | 127 | 12 | 6 | 7 | 2 |
| Prices 1/16, primal 1/16 | 101 | 4 | 0 | 0 | 0 |
| Integer prices, integer primal | 106 | 0 | 0 | 0 | 0 |
| Integer prices, primal 1/30 | 106 | 3 | 2 | 2 | 2 |

Signed greedy packing improved the feasibility lower bound on 82 of 127 and
weakened it on two. Use the maximum of both bounds. On the 1/30 probe it improved
61 of 106. Both objective rescues had equally strong unsigned bounds. The separate
checked integer replay in ../discount/rational.rs confirmed decomp2 at −160 with
691 edits and neos-3004026-krka at 0 with 2,145 edits. Both were already solved
by folding. The latter also passed on the 1/16 grid. These are repairs relative
to the specified guesses, with no increase over the prior portfolio demonstrated.

Control experiment on nine selected LPs with exact fold prices and denominators,
five deterministic seeds each, changing 1, 8 or 64 distinct numerators by ±1.
Ten of 135 perturbed points were still optimal. Of 125 failures, masked search
repaired 64 and certified minimum edits for 63. Full search repaired 66 and
certified 64. Including unchanged passes, full tight counts across seeds ranged
from 14 to 16 of 27. In cod105 seed 3 with eight errors, unsigned gave seven
and signed proved all eight necessary. In the separate warm test neos-1171737
needed 30 edits with oracle information. Rounded integer prices were unsupported.

## Reproduction

From the repository root with the local jkopt benchmark cache, run

```bash
src="$PWD/experiments/throwaway/signed"
bash "$src/check.sh"
bash "$src/report.sh"
out=$(mktemp -d)
bash "$src/../discount/build.sh" "$HOME/work/me/jkopt" "$out"
bash "$src/run.sh" "$out/pure/release/libjkopt.rlib" "$out"
bash "$src/report.sh" "$out"
```

The recorded run reused the pure library from the prior sweep. Local jkopt HEAD
was 49607eed3504943bcdd07900ba9ee09d9b4048c7. Wall caps can vary. Logs contain
name, mode, failed rows, unsigned and signed bounds, distance to known optimum
when supplied, masked and full edit counts. Negative one means unavailable.
The replay log also reports the exact objective fraction. Parsing is trusted.
Rust uses checked i128 arithmetic, ±2^115 as infinity sentinels and integral
input data of magnitude below 10^9. Porting requires checking activity ranges
against those sentinels or representing infinite bounds explicitly.

## Follow-up to Astra's jkopt audit

The 28 integral LPs in jkopt 0bf1c7f originally gave 10 exact normal solves,
13 floating Optimal abstentions and five timeouts in both orders. We inspected
those misses, so this cohort is now development data. On the automatic solver's
same returned vectors, retry only after ordinary reconstruction fails. For each
coordinate v and current common denominator d, take the first convergent of
|dv| whose denominator q makes dqv close to an integer, then replace d by dq.
The residual threshold is min(0.49, 1e-12 dq). This proposes a candidate.
The unchanged checked integer replay in jkopt remains the only acceptance test.

The first retry caps both denominators at one million and added zero. The
second caps each at 10^15 and added three. Forward and reverse each had 13 exact,
10 abstentions and five late results under the original one-second deadline.
The same three changed in both runs. These are certificate gains after normal
solving. This does not isolate continued fractions from the larger cap or
establish a faster solver. The method is order dependent and can abstain
on roundoff, denominator growth, the 2^52 scaled-value limit or checked overflow.

To reproduce from the papers root with the pure build above, use absolute paths.

```bash
bash "$src/fractions.sh" "$out/pure/release/libjkopt.rlib" "$out"
awk -F '\t' '$4=="cf_large" {print $1,$5,$6,$7,$22}' "$out"/fractions-*.tsv
```

The script takes the example and evaluation order from jkopt commit 0bf1c7f,
patches only its temporary driver and uses the existing local benchmark cache.
The files in results/fractions-*.tsv record objective numerator, primal and
dual scales, and total time in ns. No new blind evaluation has been run.

## Dual recovery and refinement

Dual.lean (in the papers repository, not archived) checks supporting endpoints, the real LP lower bound,
preservation of every old price assignment by a split, monotonicity when the
refined maximum is attained and the exact aggregate slack argument. Run
`lake env lean -DwarningAsError=true experiments/throwaway/signed/Dual.lean`
from the papers root. The five axiom reports should use only propext,
Classical.choice and Quot.sound. These statements exclude floating arithmetic,
the split tolerance, time limits and convergence of the heuristic.

The separate jkopt checkout contains the opt-in implementation in
`examples/cert_repair/dual.rs`. Its `Price::new`, `aggregate` and `split`
correspond to the bound and grouping arguments. From jkopt run
`mise exec -- cargo test --locked --example cert_repair`. The generated
test checks 243 seeds against enumeration and verifies the parent map and
aggregated activities. Reversing the endpoint sign in a scratch copy failed
on seed 0. The clean rerun passed. Reviewed at jkopt base 0bf1c7f with
uncommitted source SHA-256 prefix 4c1cb0c97933 and Lean prefix 68caf156e948.
The cross-check tests the implementation but does not formally verify Rust.
The dual benchmark, exclusions and timings are in jkopt's
`benchmarks/certificate-repair.md`.

Minimum common denominators on optimal faces (in the papers repository, not archived) studies a
separate objective and records the limits of equality-based recovery.

Local rational arithmetic (in the papers repository, not archived) covers certificate cost, adaptive rounding,
checked Rust replay and the limits of global denominator minimization.

Learning dual prices for intermediate correction budgets (in the papers repository, not archived)
develops the network-flow result for an exploratory NeurIPS submission.
