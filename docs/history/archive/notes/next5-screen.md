Archived from an untracked scratch note, `next5/screen.md` (2026-12-19).

## Short deadlines

In the [250 ms screen](../../../../benchmarks/results/traces/families/continuous-screen.tsv)
both builds verified the same 213 of 229 Netlib LPs and Maros QPs.
Only four passing models changed maximum error. Against the previous
build, `cvxqp1_s`, `cvxqp3_s`, `qbeaconf` and `qsc205` all improved on
that metric. This single-pass screen checks for regressions. Use the
five-round tables for speed comparisons.

The earlier build had 16 timeouts. The candidate had 15 timeouts and
one numerical stop on `greenbea`. The latter reached its final basis as
time ran out and skipped refinement. With a one-second limit
[both builds passed](../../../../benchmarks/results/traces/families/lp-recheck.tsv) all five
times. HiGHS returned an optimal status but exceeded the checked primal
threshold in every round, so this row has no percentage comparison with
HiGHS. The recheck confirmed the LP losses on `greenbeb` (+34.35% time,
−83.82% error) and `woodw` (+43.48% time, +65.95% error).

In `21cac7e`, an expired budget that prevents simplex from refining a
finite point now returns a time limit and retains the basis. A deterministic
test uses a row with coefficient 49 whose activity rounds just below 1.
The test failed before this change and passes with it. Nonfinite points
still trigger numerical failure. [Separate profiles](../../../../benchmarks/results/traces/families/profiles-deadline/cases.tsv)
cover all three LPs after the fix.

@DEADLINE@
