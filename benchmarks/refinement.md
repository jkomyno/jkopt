# Numerical accuracy and proof efficiency

Measured on an Apple M1 Pro on December 15, 2026. The starting point was
`d7fe823`. Each section gives the relevant build and test scope. CPU runs
used one solver thread. Local checks overlapped some runs, so small
differences in wall time and deadline outcomes are inconclusive. The
[H100 report](solver-review.md#nvidia-follow-up-on-december-15) covers a
separate CUDA run on the starting revision.

## Scaled linear programs

The [rational oracle](../scripts/check_small_lp.py) solves each bounded
polygon by enumerating all feasible vertices. Its target is
`|reported − exact| / max(1, |exact|) ≤ 1e-8`. The simplex changes in
`73895fa` and `88b0c3a` kept the same tolerance and iteration budget.

| Seeds | Verified | Largest objective error |
| --- | ---: | ---: |
| 0–2999 | 3,000 | 6.45e-9 |
| 3000–5999 | 3,000 | 7.09e-10 |
| 6000–8999 | 3,000 | 6.76e-9 |
| 9000–11999 | 3,000 | 8.03e-10 |

The maxima round up. The last batch was held out from development. The
[previous review](results/review-oracle.tsv) had one miss and three
numerical stops among the first 6,000. Seed 6794 in the next batch exposed
a second issue. Two almost parallel rows meet at (3, 8). The old solver
preferred a slightly infeasible point because its objective was closer
to the rounded dual estimate. The [regression tests](../tests/simplex.rs)
exercise this case and the earlier failure mechanisms on cold and reused
bases. The older, independently generated corpus cited in PROBLEMS.md
remains unavailable. These results only apply to the published generator.
[Netlib](results/refine-netlib.tsv) verified all 91, with a 70.30 ms
ten-second shifted mean.

## Direct QP solves

The [starting CLI](results/refine-direct-before.tsv) solved 106 of 116
Maros models with fewer than 50,000 nonzeros at `1e-4` in ten seconds per
model. Six accepted objectives differed from the archive by over 0.1%.
The [revised direct run](results/refine-direct.tsv) at `8a7d107` solved
116 of 116. All passed the [independent KKT check](results/refine-kkt.tsv).
The ten-second shifted mean fell from 941 ms to 47 ms, charging timeouts
the full limit. The before run used the release CLI with
`direct,threads,wgpu`, the after run the Rust harness with `direct`.
Both measurements use solver time excluding setup. A separate
[after CLI run](results/refine-direct-cli.tsv) gave 45 ms.

All six inaccurate cases were convex regressions. The new knot solver
finished 11 of 12 LISWET fits, and the checked interior fallback solved
`liswet12`. Median solve time across the twelve was 2.85 ms. The
[rational intervals](results/refine-liswet.tsv) computed from the exported
points bound the optimum for all six and `liswet12`. For `liswet8` the
interval is [714.470059, 714.470060]. The original archive still lists
7,144.7006. The other 115 objectives agree with the archive within 0.1%.

The table compares the same seven penalty regressions using the
[fixed control](results/refine-fixed.tsv) and the adaptive runs above.
The control sets `PENALTY_INTERVAL` to `u64::MAX` on the revised code.
The new column counts ADMM iterations and Newton steps together.
They cost different amounts. The improvement comes from a bounded
refinement after a long adaptive solve. The ADMM update rule is unchanged.

| Model | Starting adaptive | Fixed control | Revised direct |
| --- | ---: | ---: | ---: |
| gouldqp2 | 192 | 320 | 192 |
| primalc1 | 17,344 | 47,104 | 1,036 |
| primalc2 | 17,216 | 6,912 | 1,046 |
| primalc5 | 94,720 | 45,760 | 1,034 |
| qbrandy | 7,936 | 4,928 | 1,061 |
| qscsd8 | 7,296 | 4,096 | 1,035 |
| qsctap1 | 35,072 | 27,328 | 1,047 |

[LIPMWALK](results/refine-lipm.tsv) took 0.445 ms warm and 1.401 ms
cold for six updates, using median totals over six alternating trials.
All 72 solves succeeded. On the full automatic Maros sweep,
[136 of 138 verified at 1e-6](results/refine-m6.tsv) and
[135 at 1e-8](results/refine-m8.tsv). Both runs timed out on
`qpilotno` and `qscfxm3`. The tighter run also timed out on `cvxqp3_l`.

## Integer proofs

[The capacity comparison](results/refine-capacity.tsv) alternated the
release CLI at `8a7d107` and `9e01b84`, both with `direct`. Each size
has 20 seeds and three rounds. Every solve had 250 ms and 4,096 nodes.
The [checker](../scripts/compare_capacity.py) uses minimum weight by
profit and checks the exported binary assignment, objective and bound.
The solver maximizes profit by capacity. All 480 answers passed.

| Binary variables | Median before | Median after | Ratio |
| ---: | ---: | ---: | ---: |
| 16 | 3.013 ms | 0.0200 ms | 150.3× |
| 32 | 5.541 ms | 0.0421 ms | 131.5× |
| 64 | 6.683 ms | 0.1250 ms | 53.5× |
| 128 | 7.422 ms | 0.4176 ms | 17.8× |

Total solve time across 240 calls per build fell from 1.339 s to 36.37 ms
(36.8×). The revised solver closed each proof in presolve. The 53,875
baseline LP solves include cut rounds. This result is specific to
independent binary capacity constraints with integral data.

### General MILPs

A [first trial](results/refine-tree.tsv) offered lifted covers alongside
MIR. With a 32-node limit, two bounds improved and four worsened at a
relative difference above 1e-6. The [final trial](results/refine-tree-final.tsv)
uses lifted covers only when both MIR separators find nothing. Two
bounds improved and two worsened. Both trials used the 51 models that
reached at least 32 nodes without a proof in the [initial 250 ms
comparison](results/refine-initial.tsv). Each trial allowed two seconds.
`30n20b8` hit the deadline on both builds. The rest reached 32 nodes.

In [three longer replays](results/refine-tree-repeat.tsv) at the same
node limit and ten seconds, the bounds on `n5-3` and `ran14x18-disj-8`
tied. The median bound on `neos-3627168-kasai` also tied, and
`binkar10_1` improved from 6,708.17484 to 6,708.18335. Separation can
use up to one fifth of the solve deadline, so a fixed node limit alone
does not equalize cut work.

The [final 178-model run](results/refine-miplib.tsv) compares `8a7d107`
with `51a7254` at 250 ms, with eight seconds per process. Both had 20
verified proofs, 158 timeouts, 88 checked points and zero failed checks.
Three costs improved, four worsened and 81 tied. The one-second shifted
mean was 221.90 ms before and 222.03 ms after. There is no demonstrated
general MILP speedup here. The [scale check](../scripts/milp_stability.py)
verified all 2,000 binary MILPs at five scales against enumeration.

## Reproduction

Save the release executable for each revision before building another.
Use the current scripts for all binaries. The MIPLIB names are the 178
distinct names in the first column of the final log. For the 32-node
check, take rows marked `baseline` and `TimeLimit` with at least 32 nodes
from the initial comparison. The direct QP harness expects the cached
Maros files and a fresh point directory.

```sh
mise exec -- cargo build --locked --release --features direct --bin jkopt
python3 scripts/check_small_lp.py target/release/jkopt --seeds 12000
python3 scripts/milp_stability.py target/release/jkopt --seeds 400
python3 scripts/compare_capacity.py "$before" "$after"
points=$(mktemp -d)
mise exec -- cargo bench --locked --bench maros --features direct -- --method direct --time-limit 10 --tolerance 1e-4 --points "$points"
uv run scripts/verify_maros.py "$points"
python3 scripts/bound_liswet.py .cache/benchmarks/maros/liswet8.qps "$points/liswet8.tsv"
uv run scripts/compare_netlib.py --tier 2 --tolerance 1e-8 --solvers auto
uv run scripts/compare_maros.py --solvers jkopt --tolerance 1e-6 --time-limit 10
uv run scripts/compare_maros.py --solvers jkopt --tolerance 1e-8 --time-limit 10
tail -n +2 benchmarks/results/refine-miplib.tsv | cut -f1 | sort -u | xargs -n 178 uv run scripts/compare_miplib.py "$after" --baseline "$before" --seconds 0.25 --wall 8 --names
awk -F '\t' '$5=="baseline" && $9=="TimeLimit" && $15>=32 {print $1}' benchmarks/results/refine-initial.tsv | xargs -n 51 uv run scripts/compare_miplib_root.py "$before" "$after" --nodes 32 --iterations 1000000 --seconds 2 --repeat 1 --names
```
