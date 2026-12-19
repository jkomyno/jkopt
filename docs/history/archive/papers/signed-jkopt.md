Archived from papers/experiments/throwaway/signed/jkopt.md (2026-12-16).

Please test an opt-in LP certificate repair path in <home>/work/me/jkopt. Read
<home>/work/me/papers/experiments/throwaway/signed/{README.md,Repair.lean,repair.rs,bench.rs}
and results/replay.txt first. Preserve existing solver defaults.

Start with decomp2 and neos-3004026-krka. Reproduce the 256-step CPU PDHG
guess with integer rounded prices and primal grid 1/30. Expect exact objective
−160 with 691 edits and 0 with 2,145 edits respectively. Verify in original
coordinates. Count an edit against the rounded guess, including box fixes.

Use supported endpoints of [A; I] with prices [y; c−Aᵀy]. Pack disjoint
signed directions of violated rows and keep the larger signed or unsigned
lower bound. Use the mask to prioritize moves. Keep unrestricted recovery
and normal solver fallback. A bad dual guess can make the face empty. Never
infer original infeasibility or accept from the mask. Only exact replay can
certify optimality. Only matching the bound certifies minimum edits. Handle
infinity explicitly and abstain on unsafe arithmetic.

Focus on recovering dual prices without oracle data. Try small common
denominators with equality-row correction and reject impossible endpoints
before repair. Freeze the policy before new held-out tests. Compare raw PDHG,
fold, unrestricted repair and prioritized repair at matched total wall budgets.
Log incremental solves beyond their union, time to verified optimum including
all failed attempts and fallback, and regressions. Separate setup, search and
replay costs. Include a mutation test reversing an incidence sign, a case with
a missing endpoint, and opposite directions sharing a column. Return commands,
per-instance data and a recommendation. No production default changes.
