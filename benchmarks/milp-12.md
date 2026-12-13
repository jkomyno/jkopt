# Milestone 12. Closing MILP gaps

## At one node and one iteration

The [178-model diagnostic](results/milp-12-root-m1-pro.tsv) uses the
same inputs as [milestone 11](milp-11.md). Each build can run presolve,
primal heuristics and one simplex iteration. The first pivot can supply
a dual bound even when the LP point still violates rows. We independently
minimize over the variable and activity boxes using those prices.

| Metric | Milestone 11 | Milestone 12 |
| --- | ---: | ---: |
| Finite bounds | 165 | 171 |
| Feasible points | 72 | 73 |
| Points without a finite bound | 5 | 0 |
| Proven optima | 9 | 10 |

Six models gained finite bounds and five existing bounds improved.
No bound weakened. The two builds matched costs for 71 of the
72 common points. On `rail507`, the cost rose from 220 to 221.
The new build returned 220 with the full 250 ms budget.

On `neos-827175` the lower bound rose from 15.00152
to 110. The reference objective is 112.00152. A finite bound can still
leave a large gap. On `pk1`, for example, it is zero against an optimum
of 11.

## A proof before simplex

On `neos-1122047`, the quota row alone proves the objective is at least
161. The [precedence pass](../docs/architecture.md#precedence-constraints-with-a-quota)
propagates the continuous start times with the switches off, then finds
a subset of switches that uses the available slack and costs exactly
161. The full point passed the original MPS feasibility check.

[Five alternating trials](results/milp-12-proof-m1-pro.tsv) compare
the two builds. A [separate comparison](results/milp-12-highs-m1-pro.tsv)
pairs the new build with HiGHS. Each trial gives each solver five seconds.

All solvers proved the optimum in every trial. The medians below
compare proof time on just this input. Each ratio divides the
comparator median by the new build's median from the same experiment.

| Comparator | Comparator solve | New solve | Solver ratio | Comparator process | New process | Process ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Milestone 11 | 1,609.54 ms | 1.59 ms | 1,014× | 1,683.52 ms | 78.84 ms | 21.4× |
| HiGHS 1.16.1 | 4,427.92 ms | 1.74 ms | 2,541× | 4,662.83 ms | 88.97 ms | 52.4× |

The original build used 110 LP solves and 13,264 iterations each
time. The new build used zero. The HiGHS runner launches a Python
worker, so its process time includes Python startup. The runner
always executed HiGHS first for this model.

This model informed development. The shortcut depends on finding a
feasible schedule that attains the quota. A failed attempt returns to
ordinary search. The ratio on this one model cannot predict performance
on the wider collection.

## Fixed work and sibling LPs

In a [19-model comparison](results/milp-12-limits-m1-pro.tsv), each build
gets at most 128 LP solves including probes, one million iterations and
two seconds. The sample covers wide LPs, fractional roots and short
branches selected during development. Check the stopping reason before
comparing the number of iterations.

Nine bounds improved and none weakened at 1e-8 relative or absolute
tolerance. All 16 points shared by the two builds kept their objective
except for `neos5`, which improved from 16 to 15.25. Only
`neos-1122047` closed in either build.

* On `fast0507`, both runs found an incumbent of 220. The new build
  raised the lower bound from 123 to 163 before the first LP finished.
  On `rail507` the bound went from 123 to 163.57.
* On `mas74`, the bound rose from 10,482.80 to 10,523.64 at the same
  839 iterations and the same objective. Using the tightened bounds
  to learn branching scores had worsened the incumbent during
  development. Using the LP objective changes recovered it.
* On `mc11`, the new run took 6,965 iterations and 282 ms, up from
  6,188 iterations and 254 ms for the same bound and incumbent.

The [objective cut](../docs/architecture.md#early-row-prices) requires
integer costs on integer columns, with all continuous costs zero.
On `glass-sc`, rounding the verified lower bound of 14.0803 to 15
still leaves a gap to the incumbent of 27.

[Branch probes](../docs/architecture.md#parallel-probes-and-packed-relaxations)
can rule out an entire child after checking its infeasibility ray.
The resulting branch order can change which basis a sibling inherits.
In a [separate comparison](results/milp-12-basis-m1-pro.tsv),
applying these implications on `30n20b8` without saving the parent
basis took 500,365 iterations to reach 128 nodes.
Restoring it cut that to 34,677, still above the original 30,259.
Both variants reached the same bound of 2.0462, up from 2.0297
in milestone 11. None found a point. This diagnostic ran during
compilation. Compare iterations here and use the 19-model run for
timings.

## Continuous relaxation throughput

The [simplex measurements](results/milp-12-relax-m1-pro.tsv) remove
integrality, bypass MILP presolve and stop after 2,048 iterations or
three seconds. Five trials alternate build order. The comparison
includes models where the LP finishes sooner. On unfinished LPs the
reported objective is an iterate value. It does not certify feasibility.

All trials matched on status, iteration count and printed primal and
dual objectives for each model. The table compares median solver
milliseconds. Ratios divide the earlier median by the new median.

| Relaxation | Iterations | Earlier ms | New ms | Ratio |
| --- | ---: | ---: | ---: | ---: |
| 30n20b8 | 2048 | 30.083 | 24.445 | 1.23× |
| air05 | 2048 | 79.060 | 76.957 | 1.03× |
| binkar10_1 | 1667 | 22.227 | 22.632 | 0.98× |
| cod105 | 2048 | 894.223 | 900.632 | 0.99× |
| decomp2 | 2048 | 184.622 | 184.766 | 1.00× |
| fast0507 | 2048 | 165.471 | 151.827 | 1.09× |
| glass-sc | 671 | 210.189 | 245.426 | 0.86× |
| mas74 | 250 | 0.271 | 0.266 | 1.02× |
| neos-1122047 | 2048 | 184.563 | 178.786 | 1.03× |
| rail507 | 2048 | 168.705 | 152.975 | 1.10× |

Sparse pricing for short bases helped on wide LPs including
`30n20b8`, `fast0507` and `rail507`. The last two cover similar
matrices. The slowest relative result was `glass-sc`, up 16.8%.
This tall model does not use the new wide pricing path. The cause
of that regression is unresolved. The large MILP speedup on
`neos-1122047` comes from skipping simplex entirely.

## Full 250 ms budget

| Metric | [Milestone 11](milp-11.md) | [Milestone 12](results/milp-12-paired-m1-pro.tsv) | HiGHS 1.16.1 |
| --- | ---: | ---: | ---: |
| Feasible points | 85 | 86 | 66 |
| Accepted proofs | 12 | 13 | 2 |
| Median RSS | 24.32 MiB | 24.15 MiB | 74.28 MiB |
| Shifted solve time | 233.49 ms | 232.14 ms | 247.94 ms |

The previous column uses the recorded milestone 11 run. Each new
solver ran once per input, with order determined by manifest index.
The shifted geometric mean adds one second before taking logarithms
and charges the full time budget for each missing proof. Every result
passed the claim checks. HiGHS proved one optimum and one infeasibility.
The jkopt numerical stop on `glass4` remains open.

The median gap on the 85 common jkopt points fell from 47.48% to
43.34%. Using an absolute gap difference of 1e-8, 36 improved,
46 matched and three worsened. For instance, on `neos-957323` the
same incumbent went from a 77.46% gap to 7.26%. Of the 85 common
points, nine had better costs and two worse. Across all inputs, 65
bounds improved and one weakened, including two newly finite bounds.
Cost and bound comparisons use 1e-8 relative or absolute tolerance.

On the 52 points shared with HiGHS, jkopt won 25 objective comparisons
and HiGHS won 22, with five ties. Excluding the ten designated
development inputs leaves 22 wins each and five ties. The 178-model
cohort has informed development and excludes the 62 largest archives.
These runs do not establish a general speedup or a GPU result.

### Three wider gaps

[Five more trials](results/milp-12-repeat-m1-pro.tsv) alternated the two
builds at 250 ms. A [separate run](results/milp-12-regressions-m1-pro.tsv)
used the earlier node count with three seconds available.

* On `50v-10` the incumbent worsened from 4,414.48 to 4,425.56 in
  all five trials despite a tighter bound. At 1,477 nodes the new
  cost was 4,434.28. This search regression remains open.
* On `mad` the recorded cost rose from 0.724 to 0.776. Both builds
  returned 0.776 in all five trials and 0.724 at 3,930 nodes.
* On `neos-3024952-loue` the recorded bound fell from 22,889.50 to
  −64,480. At three nodes both builds reached 22,927.35. At 250 ms
  the earlier build varied between −1,007,746 and 22,882 while the
  new one reached 22,882 in all five repeats.

## Reproduction

Use the [pinned MIPLIB cache and 178-name list](milp-11.md#reproduction).
The runs used an Apple M1 Pro with 32 GiB RAM, one CPU thread, f64
and tolerance 1e-8. Build commits `3e9740a` and `da9ee50` separately
with the command below. Save the executables as `.cache/before`
and `.cache/after`. Use the current comparison scripts.

```sh
mise exec -- cargo build --release --locked --features threads,direct,wgpu --bin jkopt
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --names $(cat .cache/milp-11-names) > .cache/root.tsv
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --seconds 5 --nodes 1000000 --iterations 1000000 --repeat 5 \
  --names neos-1122047 > .cache/proof.tsv
uv run scripts/compare_miplib_root.py .cache/before .cache/after \
  --nodes 128 --iterations 1000000 --seconds 2 \
  --names air05 glass-sc decomp2 binkar10_1 neos5 neos-1122047 \
  markshare2 pk1 mas74 supportcase26 mik-250-20-75-4 mc11 fast0507 \
  rail507 30n20b8 neos-1456979 neos-1582420 neos-3381206-awhea \
  ic97_potential > .cache/limits.tsv
uv run scripts/compare_miplib.py .cache/after --seconds 0.25 --wall 8 \
  --names $(cat .cache/milp-11-names) > .cache/paired.tsv
python3 scripts/report_miplib.py .cache/paired.tsv --names $(cat .cache/milp-11-names)
```

For the repeat comparison use the root runner with `--repeat 5
--seconds 0.25 --nodes 1000000000 --iterations 100000000 --names
50v-10 mad neos-3024952-loue`. For the node comparison run each model
once with `--seconds 3 --iterations 1000000` and the node count above.

To isolate basis restoration compare `4dd75dd` with `da9ee50` using
the 128-node command, `--seconds 12` and only `--names 30n20b8`.

For the separate HiGHS trials repeat the paired command five times
with `--seconds 5 --wall 15 --names neos-1122047`. For each relaxation
in the simplex table, decompress the pinned MPS and run both binaries
with `solve FILE.mps --method simplex --relax --threads 1 --tolerance 1e-8
--iteration-limit 2048 --time-limit 3`. Run the earlier build first in
trials 1, 3 and 5. Allow ten seconds per process.

The MILP runners compare claims with the pinned references and check
jkopt points through highspy. The HiGHS comparison uses HiGHS' own
feasibility status for its points. The process clock includes startup,
parsing and solution output. Independent verification runs separately.
