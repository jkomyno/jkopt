# Timetable trials on new inputs

On December 28, 2026, we compared `8ae4acbb` with `4c68cd0` on one M5 Pro
CPU thread. Both were release builds with `direct`. Each solver had one
second at tolerance `1e-8`. The runner alternated which solver went first.
We chose the new seed after developing the changes on other schedules.

| Inputs | Baseline accepted | New accepted | Baseline solve time | New solve time |
| --- | ---: | ---: | ---: | ---: |
| [96 small schedules](tiny.tsv) | 96 | 96 | 0.13 s | 0.13 s |
| [12 fare changes](prices.tsv) | 9 | 11 | 8.47 s | 7.36 s |
| [30 new networks](generated.tsv) | 15 | 24 | 16.66 s | 9.25 s |

Every previously accepted case still passed. All seven remaining misses
timed out with a checked feasible point. The small schedules use exhaustive
optima. Positive prices on the public schedule change independently by
up to 1%, 4%, 12% or 25% before rounding. The generated networks vary
the number of events, links, period, topology, intervals and costs. For
these two larger suites there is no independent optimal value. Acceptance
requires a checked point, an optimal status and a closed numerical gap
within the budget. The generated feasible schedule supplies an upper
bound. The old optimum is never used to score changed prices.

Across the 24 larger inputs both builds closed, the new search used
2,394,420 pivots instead of 3,176,450 and 132,583 nodes instead of
112,911. Whole-process instruction counts fell from 156.0 to 133.2
billion. These counters include parsing and solution export. A node
counts a relaxation, and the number of pivots per relaxation varies.

Build each revision in its own checkout with
`mise exec -- cargo build --locked --release --features direct --bin jkopt`.
Set `BASE` and `NEW` to the executable paths. With `timtab1` in the
[benchmark cache](../../../README.md), run the updated harness from the
repository root.

```bash
for suite in tiny prices generated; do
  seed=()
  if [ "$suite" != tiny ]; then seed=(--seed 374521); fi
  mise exec -- uv run --no-project scripts/check_timetables.py \
    --suite "$suite" "${seed[@]}" --rounds 1 --counters \
    --baseline "$BASE" --binary "$NEW" > "$suite.tsv"
done
```

The CLI SHA-256 digests in baseline and candidate order were
`a9c3d1b264f780398558eb79c3e64eacbe4cacf15cea633f3233aed86f211657` and
`3d11fafcf361806f52149e234184356734cb47853d35aa3601e3803e1cbc034c`.
