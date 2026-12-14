# Structural MILP presolve and reliability branching

These are CPU comparisons between jkopt revisions on an Apple M1 Pro.
Both CLIs used release builds with `direct`, one solver thread and
tolerance `1e-8`. The baseline is `51a7254` and the final solver is
`2b855ce`. Some runs overlapped local compilation or testing. Small
differences in elapsed time are inconclusive.

## Capacity models with side constraints

The [restricted suite](results/presolve-capacity.tsv) adds a signed
inequality to the existing capacity generator. A random quarter of
items have mandatory or excluded status. The row permits at most
one quarter of a deviation, so any binary solution has zero deviations.
The [oracle](../scripts/compare_capacity.py) subtracts the required
items from the available capacity, then minimizes weight by profit.
It checks the exported assignment, objective and bound independently.

Each size has 20 seeds and three alternating trials. All 480 solves
proved the correct optimum within 250 ms and 4,096 nodes.

| Items | Median before | Median after | Speedup |
| ---: | ---: | ---: | ---: |
| 16 | 0.0495 ms | 0.0480 ms | 1.03× |
| 32 | 0.0685 ms | 0.0648 ms | 1.06× |
| 64 | 3.573 ms | 0.123 ms | 29.1× |
| 128 | 4.313 ms | 0.311 ms | 13.9× |

The smaller cases already finished in presolve. On larger cases,
removing fixed columns exposes the independent capacity solver.
Total solver time across all 240 calls per build fell from 569.52 ms to
33.34 ms. The number of LP solves fell from 6,558 to zero.

## MIPLIB bounds and incumbents

The fixed-budget comparisons use the [same 51 instances](refinement.md#general-milps)
as the previous cut experiments. A difference counts when its absolute
size exceeds `1e-6 × max(1, |before|)`. The iteration limit was one million.

- [One node, one second](results/presolve-root.tsv) isolates coefficient
  strengthening between `04bc7ac` and `bf890c0`. The bound on `roll3000`
  rose from 11,097.128 to 11,097.275. The other 50 tied. The first
  objective on `graphdraw-domain` worsened from 26,759 to 30,111.
- [32 nodes, two seconds](results/presolve-tree.tsv) compares `51a7254`
  and `bf890c0`. Among 50 pairs reaching the node budget, two bounds
  improved, four worsened and 44 tied. Two incumbents improved and
  one worsened. Both builds timed out on `30n20b8`. Deadlines can also
  change how many rounds of cuts fit before branching.
- [256 nodes, two seconds](results/presolve-branch.tsv) isolates probe
  refresh between `bf890c0` and `2b855ce` on 32 development models.
  Both builds timed out on `rococoC10-001000`. In the remaining 31
  pairs, four bounds improved and two worsened. Five incumbents
  improved and three worsened. The objective on `binkar10_1` fell from
  10,078.64 to 7,092.89 while `mas74` rose from 15,750.06 to 18,098.03.
  Total iterations fell from 117,983 to 116,013 across the 31 pairs.
- [The remaining 19 models](results/presolve-validation.tsv) used the
  same 256-node comparison. Both builds timed out on `30n20b8` and
  `csched007`. Two bounds improved, two worsened and 13 tied. The
  objectives on `n5-3` and `nu25-pr12` worsened. Across both groups,
  48 pairs reached the budget. Six bounds improved and four worsened.
  Five objectives improved and five worsened. Total iterations across
  the 48 pairs fell from 305,585 to 302,256.

## Short deadlines

The [178-model sweep](results/presolve-miplib.tsv) allowed 250 ms of
solver time and eight seconds per process. Both versions proved 20
optima, timed out on 158 models and had zero failed checks. The
one-second shifted geometric mean, charging the full limit for failures,
was 221.70 ms before and 221.71 ms after. There is no evidence of a
general speedup. The baseline returned 88 checked points and the final
build 89. Among 87 common points, 11 objectives improved, 13 worsened
and 63 tied.

The build gained points on `n5-3` and `timtab1` and lost one on
`tr12-30`. In [four alternating replays](results/presolve-replay.tsv)
at 250 ms, both builds returned points every time on `n5-3` and never
on `timtab1`. On `tr12-30`, the baseline returned three points and the
final build two. The difference of one point in the sweep is sensitive
to timing.

The scale regression verified all 2,000 binary models against exhaustive
enumeration, using 400 seeds and five powers of two.

## Reproduction

Build each revision with
`mise exec -- cargo build --locked --release --features direct --bin jkopt`
and save the executable separately. Use the current scripts with cached
MIPLIB inputs. Set `before`, `compressed`, `cap` and `after` to binaries
for `51a7254`, `04bc7ac`, `bf890c0` and `2b855ce` respectively. The two
branching groups are fixed by the published input lists. The first
group was selected by baseline runtime in a preliminary 32-node run.

```sh
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 scripts/compare_capacity.py "$before" "$after" --restricted
python3 scripts/milp_stability.py "$after" --seeds 400
presolve_model_names() {
    tail -n +2 "benchmarks/results/presolve-$1.tsv" | cut -f1 | sort -u
}
presolve_model_names miplib | xargs -n 178 uv run scripts/compare_miplib.py "$after" --baseline "$before" --seconds 0.25 --wall 8 --names
presolve_model_names root | xargs -n 51 uv run scripts/compare_miplib_root.py "$compressed" "$cap" --nodes 1 --iterations 1000000 --seconds 1 --names
presolve_model_names tree | xargs -n 51 uv run scripts/compare_miplib_root.py "$before" "$cap" --nodes 32 --iterations 1000000 --seconds 2 --names
for group in branch validation; do
    presolve_model_names "$group" | xargs -n 51 uv run scripts/compare_miplib_root.py "$cap" "$after" --nodes 256 --iterations 1000000 --seconds 2 --names
done
uv run scripts/compare_miplib_root.py "$before" "$after" --nodes 1000000000 --iterations 1000000 --seconds 0.25 --repeat 4 --names n5-3 tr12-30 timtab1
```
