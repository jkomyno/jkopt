# CBLIB second-order cone programs

For newer automatic solver results see [sparse affine SOCPs](#sparse-affine-socps),
[small affine cone programs](#general-affine-cone-programs) and
[sparse minimax](minimax.md).

The original CPU snapshot below predates the boost and workgroup changes. See the [follow-up review](solver-review.md) for the Metal checks.

This page compares jkopt with Clarabel, SCS and ECOS on 41 public continuous
second-order cone programs from [CBLIB](https://cblib.zib.de). Before this run,
jkopt's cone support had been measured on one synthetic SOCP only (see "Control QP
and clearance SOCP" in [README.md](README.md)). No solver was tuned for this page.

## Original result

jkopt verified 9 of 41 instances at `1e-6` and 14 of 41 at `1e-4`. Clarabel and ECOS
each verified 18 at `1e-6`. SCS verified 11 at `1e-6` and 13 at `1e-4`. Every
jkopt failure is a `TimeLimit`: in all 205 jkopt runs, each `Optimal` claim passed the
independent check, and no other status was returned.

Every count below is an independently verified solve. The solver must report success
within 10 s, and the returned point must pass the same check in CBF units, with all
four measures at or below the tolerance. "Claimed success" counts the solver's own
success status. "Within 10x tolerance" relaxes only the check.

| Tolerance | Solver | Instances | Claimed success | Verified | Within 10x tolerance | SGM10, median of rounds |
| --- | --- | --- | --- | --- | --- | --- |
| `1e-6` | clarabel | 41 | 34, 35 | 18, 18 | 18, 18 | 5.616 s |
| `1e-6` | ecos | 41 | 22, 22 | 18, 18 | 20, 20 | 5.412 s |
| `1e-6` | jkopt | 41 | 9, 9 | 9, 9 | 9, 9 | 8.116 s |
| `1e-6` | scs | 41 | 20, 20 | 11, 11 | 17, 17 | 6.984 s |
| `1e-4` | jkopt | 41 | 14, 14 | 14, 14 | 14, 14 | 7.061 s |
| `1e-4` | jkopt-f32 | 41 | 14 | 14 | 14 | 7.121 s |
| `1e-4` | scs | 41 | 25, 26 | 13, 13 | 19, 19 | 6.520 s |

SGM10 is the shifted geometric mean of seconds with a 10 s shift. A failed or late
solve costs the full 10 s. Each instance ran once per round. The `1e-6` and
`1e-4` runs used two rounds; the `f32` run used one. Counts matched across rounds
except one Clarabel and one SCS claim.

On instances that both solvers verified in every round, jkopt was slower than every
other solver. Times are each instance's median over rounds:

| Tolerance | Pair | Both verified every round | SGM10 jkopt | SGM10 other | jkopt faster on |
| --- | --- | --- | --- | --- | --- |
| `1e-6` | jkopt, clarabel | 8 | 2.386 s | 0.491 s | 0 |
| `1e-6` | jkopt, scs | 7 | 1.679 s | 0.698 s | 3 |
| `1e-6` | jkopt, ecos | 8 | 2.980 s | 0.568 s | 1 |
| `1e-4` | jkopt, scs | 8 | 1.518 s | 0.613 s | 3 |
| `1e-4` | jkopt, jkopt-f32 | 14 | 2.557 s | 2.686 s | 10 |

At `1e-6`, 24 instances were verified by at least one solver and 17 by none.
jkopt verified no instance that another solver missed. Clarabel alone verified
`chainsing-50000-2`, `chainsing-50000-3`, `db-plane-strain-prism` and
`db-shear-wall`. ECOS alone verified `nql60`, `nql90`, `qssp30`, `qssp60` and
`qssp90`. At `1e-4`, jkopt verified `nb`, `nb_L2`, `nql30`, `nql60`, `nql90` and
`qssp30`, which SCS did not, and SCS verified `chainsing-10000-2`,
`chainsing-10000-3`, `chainsing-50000-3`, `nb_L1` and `strictmin_2D_43_dual`,
which jkopt did not.

### Per instance

Per instance at `1e-6`: median seconds when verified in every round, else the first round's status and the worst residual over rounds. A star marks a claimed success that failed the check.

| Instance | jkopt | clarabel | scs | ecos |
| --- | --- | --- | --- | --- |
| chainsing-1000-1 | 0.074 | 0.057 | 0.095 | 0.058 |
| chainsing-1000-2 | 0.946 | 0.090 | 0.110 | 0.145 |
| chainsing-1000-3 | 0.999 | 0.060 | 0.058 | Optimal* (3e-06) |
| chainsing-10000-1 | 0.775 | 0.692 | 0.806 | 0.689 |
| chainsing-10000-2 | TimeLimit (6e-02) | 0.914 | 1.387 | 3.334 |
| chainsing-10000-3 | TimeLimit (8e-02) | 0.667 | 1.077 | Close (5e-06) |
| chainsing-50000-1 | 3.276 | 3.013 | 4.352 | 3.316 |
| chainsing-50000-2 | TimeLimit (7e-01) | 6.080 | inaccurate (2e-03) | Killed (inf) |
| chainsing-50000-3 | TimeLimit (9e-01) | 3.934 | solved* (5e-06) | Killed (inf) |
| db-plane-strain-prism | TimeLimit (6e-01) | 7.901 | inaccurate (2e-01) | Close (3e-06) |
| db-plate-yield-line | TimeLimit (5e-01) | Solved* (4e-05) | Killed (inf) | Killed (inf) |
| db-plate-yield-line-fox | TimeLimit (1e+02) | Killed* (inf) | Killed (inf) | Killed (inf) |
| db-shear-wall | TimeLimit (3e-01) | 1.491 | inaccurate (5e-03) | Close (3e-07) |
| joint_FC_12 | TimeLimit (1e-01) | Killed (inf) | Killed (inf) | Killed (inf) |
| joint_FC_5 | TimeLimit (1e-01) | MaxTime (inf) | Killed (inf) | Killed (inf) |
| joint_FC_7 | TimeLimit (2e-01) | Killed (inf) | Killed (inf) | Killed (inf) |
| joint_FC_8 | TimeLimit (1e-01) | Killed (inf) | Killed (inf) | Killed (inf) |
| joint_FC_9 | TimeLimit (1e-01) | Killed (inf) | Killed (inf) | Killed (inf) |
| nb | TimeLimit (6e-05) | 0.435 | solved* (5e-06) | 0.508 |
| nb_L1 | TimeLimit (7e-04) | 0.325 | 2.142 | 0.391 |
| nb_L2 | TimeLimit (2e-05) | 0.721 | 0.255 | 1.558 |
| nb_L2_bessel | 8.691 | 0.236 | solved* (3e-06) | 0.492 |
| nql180 | TimeLimit (2e-04) | Solved* (8e-05) | inaccurate (2e-03) | Killed (inf) |
| nql30 | 5.998 | Solved* (1e-05) | solved* (2e-06) | 0.098 |
| nql60 | TimeLimit (1e-05) | Solved* (3e-05) | inaccurate (2e-04) | 0.579 |
| nql90 | TimeLimit (1e-05) | Solved* (2e-05) | inaccurate (9e-04) | 2.021 |
| qssp180 | TimeLimit (5e-02) | AlmostSolved (inf) | Killed (inf) | Killed (inf) |
| qssp30 | TimeLimit (7e-06) | Solved* (3e-05) | solved* (2e-06) | 0.145 |
| qssp60 | TimeLimit (2e-02) | Solved* (2e-05) | inaccurate (1e-02) | 1.083 |
| qssp90 | TimeLimit (4e-02) | Solved* (7e-05) | inaccurate (3e-02) | 3.813 |
| sambal | 0.003 | 0.000 | 0.001 | 0.000 |
| sched_100_100_orig | TimeLimit (1e+02) | Solved* (5e-04) | inaccurate (3e+00) | Primal (1e+01) |
| sched_100_100_scaled | TimeLimit (7e+01) | Solved* (5e-05) | solved* (9e-04) | Optimal* (2e-05) |
| sched_100_50_orig | TimeLimit (4e+02) | Solved* (2e-04) | inaccurate (9e-01) | Primal (6e+00) |
| sched_100_50_scaled | TimeLimit (2e-03) | Solved* (5e-05) | solved* (6e-03) | Optimal* (2e-06) |
| sched_200_100_orig | TimeLimit (1e+02) | Solved* (4e-04) | inaccurate (1e+01) | Primal (1e+01) |
| sched_200_100_scaled | TimeLimit (1e-01) | Solved* (1e-04) | inaccurate (3e-01) | Close (2e-05) |
| sched_50_50_orig | TimeLimit (3e+03) | Solved* (2e-05) | solved* (3e-05) | Optimal* (3e-03) |
| sched_50_50_scaled | 7.072 | 0.090 | 0.071 | 0.107 |
| strictmin_2D_43_dual | TimeLimit (1e-01) | 1.316 | solved* (2e-06) | 1.611 |
| strictmin_2D_43_primal | TimeLimit (2e-01) | Solved* (4e-05) | inaccurate (4e-05) | Close (5e-10) |

Per instance at `1e-4`: median seconds when verified in every round, else the first round's status and the worst residual over rounds. A star marks a claimed success that failed the check.

| Instance | jkopt | scs | jkopt-f32 |
| --- | --- | --- | --- |
| chainsing-1000-1 | 0.050 | 0.083 | 0.052 |
| chainsing-1000-2 | 0.519 | 0.081 | 0.532 |
| chainsing-1000-3 | 0.568 | 0.050 | 0.606 |
| chainsing-10000-1 | 0.520 | 0.803 | 0.555 |
| chainsing-10000-2 | TimeLimit (6e-02) | 1.080 | TimeLimit (6e-02) |
| chainsing-10000-3 | TimeLimit (8e-02) | 0.686 | TimeLimit (7e-02) |
| chainsing-50000-1 | 2.339 | 4.237 | 2.229 |
| chainsing-50000-2 | TimeLimit (7e-01) | inaccurate (2e-03) | TimeLimit (7e-01) |
| chainsing-50000-3 | TimeLimit (9e-01) | 4.429 | TimeLimit (9e-01) |
| db-plane-strain-prism | TimeLimit (4e-01) | inaccurate (3e-01) | TimeLimit (4e-01) |
| db-plate-yield-line | TimeLimit (4e-01) | inaccurate (inf) | TimeLimit (4e-01) |
| db-plate-yield-line-fox | TimeLimit (1e+02) | solved* (3e-03) | TimeLimit (1e+02) |
| db-shear-wall | TimeLimit (3e-01) | inaccurate (5e-03) | TimeLimit (3e-01) |
| joint_FC_12 | TimeLimit (1e-01) | Killed (inf) | TimeLimit (1e-01) |
| joint_FC_5 | TimeLimit (1e-01) | inaccurate (inf) | TimeLimit (1e-01) |
| joint_FC_7 | TimeLimit (1e-01) | Killed (inf) | TimeLimit (1e-01) |
| joint_FC_8 | TimeLimit (1e-01) | inaccurate (inf) | TimeLimit (1e-01) |
| joint_FC_9 | TimeLimit (1e-01) | Killed (inf) | TimeLimit (1e-01) |
| nb | 7.321 | solved* (6e-04) | 7.605 |
| nb_L1 | TimeLimit (5e-04) | 0.297 | TimeLimit (6e-04) |
| nb_L2 | 7.340 | solved* (1e-04) | 8.820 |
| nb_L2_bessel | 5.564 | 0.190 | 7.309 |
| nql180 | TimeLimit (1e-03) | inaccurate (2e-03) | TimeLimit (1e-03) |
| nql30 | 0.186 | solved* (5e-04) | 0.152 |
| nql60 | 0.951 | solved* (5e-04) | 0.959 |
| nql90 | 3.102 | inaccurate* (8e-04) | 3.077 |
| qssp180 | TimeLimit (5e-02) | Killed (inf) | TimeLimit (5e-02) |
| qssp30 | 7.822 | solved* (2e-04) | 8.328 |
| qssp60 | TimeLimit (2e-02) | inaccurate (1e-02) | TimeLimit (2e-02) |
| qssp90 | TimeLimit (4e-02) | inaccurate (3e-02) | TimeLimit (4e-02) |
| sambal | 0.003 | 0.001 | 0.003 |
| sched_100_100_orig | TimeLimit (4e+02) | solved* (3e+00) | TimeLimit (2e+02) |
| sched_100_100_scaled | TimeLimit (1e+02) | solved* (2e-03) | TimeLimit (4e+01) |
| sched_100_50_orig | TimeLimit (4e+02) | inaccurate (8e-02) | TimeLimit (4e+02) |
| sched_100_50_scaled | TimeLimit (2e-03) | solved* (8e-01) | TimeLimit (2e-03) |
| sched_200_100_orig | TimeLimit (1e+02) | inaccurate (2e+01) | TimeLimit (1e+02) |
| sched_200_100_scaled | TimeLimit (2e-01) | solved* (6e-01) | TimeLimit (2e-01) |
| sched_50_50_orig | TimeLimit (3e+03) | solved* (5e-02) | TimeLimit (3e+03) |
| sched_50_50_scaled | 3.722 | 0.056 | 2.609 |
| strictmin_2D_43_dual | TimeLimit (1e-01) | 1.415 | TimeLimit (1e-01) |
| strictmin_2D_43_primal | TimeLimit (2e-01) | solved* (4e-04) | TimeLimit (2e-01) |

## jkopt failures for follow-up

Each row is the round with the largest residual. The `f32` run failed on the same
27 instances as the `f64` run at `1e-4`, with residuals of the same order.

jkopt at `1e-6`: 32 instances not verified in every round. Each row is the round with the largest residual.

| Instance | Rounds | Verified | Status | Seconds | Primal | Cone | Dual | Gap | Objective error |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| chainsing-10000-2 | 2 | 0 | TimeLimit | 10.48 | 2.6e-04 | 0.0e+00 | 6.5e-05 | 6.1e-02 | 1.2e-01 |
| chainsing-10000-3 | 2 | 0 | TimeLimit | 10.76 | 3.1e-04 | 0.0e+00 | 3.2e-03 | 8.1e-02 | 1.3e-01 |
| chainsing-50000-2 | 2 | 0 | TimeLimit | 10.97 | 2.2e-03 | 2.4e-03 | 1.0e-02 | 6.9e-01 | 6.5e-01 |
| chainsing-50000-3 | 2 | 0 | TimeLimit | 10.78 | 2.3e-03 | 2.5e-03 | 9.3e-01 | 7.0e-01 | 6.6e-01 |
| db-plane-strain-prism | 2 | 0 | TimeLimit | 10.36 | 5.1e-02 | 6.0e-05 | 6.8e-03 | 5.5e-01 | nan |
| db-plate-yield-line | 2 | 0 | TimeLimit | 10.80 | 2.7e-01 | 1.2e-03 | 4.9e-01 | 1.4e-01 | nan |
| db-plate-yield-line-fox | 2 | 0 | TimeLimit | 11.00 | 4.2e+01 | 1.2e+00 | 1.0e+02 | 2.9e-01 | nan |
| db-shear-wall | 2 | 0 | TimeLimit | 11.35 | 4.5e-06 | 4.1e-07 | 9.4e-03 | 3.0e-01 | nan |
| joint_FC_12 | 2 | 0 | TimeLimit | 10.97 | 1.3e-01 | 3.8e-05 | 7.5e-02 | 3.5e-02 | nan |
| joint_FC_5 | 2 | 0 | TimeLimit | 11.43 | 1.3e-01 | 3.2e-05 | 7.0e-02 | 4.4e-02 | nan |
| joint_FC_7 | 2 | 0 | TimeLimit | 11.67 | 2.5e-01 | 1.5e-04 | 3.0e-02 | 3.5e-02 | nan |
| joint_FC_8 | 2 | 0 | TimeLimit | 11.39 | 1.2e-01 | 2.5e-05 | 7.0e-02 | 3.7e-02 | nan |
| joint_FC_9 | 2 | 0 | TimeLimit | 11.31 | 1.3e-01 | 3.2e-05 | 7.0e-02 | 4.4e-02 | nan |
| nb | 2 | 0 | TimeLimit | 10.06 | 6.2e-05 | 6.9e-06 | 7.5e-06 | 5.7e-06 | 3.7e-06 |
| nb_L1 | 2 | 0 | TimeLimit | 10.07 | 7.1e-04 | 6.3e-05 | 4.5e-07 | 2.4e-04 | 4.9e-04 |
| nb_L2 | 2 | 0 | TimeLimit | 10.11 | 1.6e-05 | 6.1e-07 | 1.4e-07 | 3.8e-06 | 7.7e-06 |
| nql180 | 2 | 0 | TimeLimit | 10.33 | 2.0e-04 | 1.4e-05 | 1.9e-05 | 2.4e-04 | 1.5e-03 |
| nql60 | 2 | 0 | TimeLimit | 10.10 | 8.8e-06 | 1.1e-06 | 5.8e-12 | 1.1e-05 | 2.1e-05 |
| nql90 | 2 | 0 | TimeLimit | 10.23 | 7.9e-06 | 8.6e-07 | 3.7e-07 | 1.5e-05 | 1.5e-05 |
| qssp180 | 2 | 0 | TimeLimit | 10.83 | 1.1e-04 | 2.9e-06 | 1.3e-02 | 4.9e-02 | 2.0e-02 |
| qssp30 | 2 | 0 | TimeLimit | 10.25 | 7.2e-08 | 6.1e-09 | 5.1e-06 | 6.9e-06 | 1.5e-05 |
| qssp60 | 2 | 0 | TimeLimit | 11.00 | 3.3e-05 | 2.4e-06 | 3.3e-03 | 2.0e-02 | 1.0e-02 |
| qssp90 | 2 | 0 | TimeLimit | 12.35 | 1.1e-04 | 3.9e-06 | 5.0e-03 | 4.2e-02 | 2.1e-02 |
| sched_100_100_orig | 2 | 0 | TimeLimit | 10.09 | 1.5e+02 | 1.6e-01 | 8.8e-01 | 2.4e-02 | 5.4e-01 |
| sched_100_100_scaled | 2 | 0 | TimeLimit | 10.07 | 7.2e+01 | 7.3e-05 | 1.5e-02 | 8.7e-02 | 1.6e-01 |
| sched_100_50_orig | 2 | 0 | TimeLimit | 10.04 | 1.6e-01 | 1.1e-01 | 3.7e+02 | 4.8e-01 | 5.8e-01 |
| sched_100_50_scaled | 2 | 0 | TimeLimit | 10.04 | 7.1e-04 | 5.2e-07 | 1.1e-04 | 1.7e-03 | 3.3e-03 |
| sched_200_100_orig | 2 | 0 | TimeLimit | 10.16 | 1.8e+00 | 2.7e-01 | 1.4e+02 | 3.6e-01 | 8.0e-01 |
| sched_200_100_scaled | 2 | 0 | TimeLimit | 10.14 | 1.5e-01 | 1.6e-06 | 1.2e-01 | 1.5e-01 | 2.2e-02 |
| sched_50_50_orig | 2 | 0 | TimeLimit | 10.02 | 1.1e-02 | 0.0e+00 | 3.0e+03 | 4.8e-01 | 7.3e-02 |
| strictmin_2D_43_dual | 2 | 0 | TimeLimit | 10.28 | 1.6e-02 | 2.1e-06 | 3.9e-02 | 1.3e-01 | nan |
| strictmin_2D_43_primal | 2 | 0 | TimeLimit | 10.20 | 1.2e-01 | 2.0e-02 | 3.1e-03 | 2.1e-01 | nan |

jkopt at `1e-4`: 27 instances not verified in every round. Each row is the round with the largest residual.

| Instance | Rounds | Verified | Status | Seconds | Primal | Cone | Dual | Gap | Objective error |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| chainsing-10000-2 | 2 | 0 | TimeLimit | 10.43 | 2.6e-04 | 0.0e+00 | 5.1e-05 | 6.1e-02 | 1.2e-01 |
| chainsing-10000-3 | 2 | 0 | TimeLimit | 10.71 | 3.1e-04 | 0.0e+00 | 3.5e-03 | 8.1e-02 | 1.3e-01 |
| chainsing-50000-2 | 2 | 0 | TimeLimit | 10.83 | 2.3e-03 | 2.5e-03 | 9.4e-03 | 6.8e-01 | 6.5e-01 |
| chainsing-50000-3 | 2 | 0 | TimeLimit | 10.63 | 2.4e-03 | 2.6e-03 | 9.2e-01 | 7.0e-01 | 6.6e-01 |
| db-plane-strain-prism | 2 | 0 | TimeLimit | 10.34 | 7.8e-02 | 1.1e-04 | 7.9e-03 | 4.1e-01 | nan |
| db-plate-yield-line | 2 | 0 | TimeLimit | 10.72 | 2.3e-01 | 9.9e-04 | 3.9e-01 | 2.4e-01 | nan |
| db-plate-yield-line-fox | 2 | 0 | TimeLimit | 10.73 | 3.7e+01 | 1.0e+00 | 1.0e+02 | 3.2e-01 | nan |
| db-shear-wall | 2 | 0 | TimeLimit | 11.32 | 4.5e-06 | 4.1e-07 | 9.4e-03 | 3.0e-01 | nan |
| joint_FC_12 | 2 | 0 | TimeLimit | 10.92 | 1.3e-01 | 3.2e-05 | 6.9e-02 | 4.4e-02 | nan |
| joint_FC_5 | 2 | 0 | TimeLimit | 11.29 | 1.2e-01 | 2.4e-05 | 6.8e-02 | 4.8e-02 | nan |
| joint_FC_7 | 2 | 0 | TimeLimit | 11.09 | 1.2e-01 | 2.5e-05 | 7.0e-02 | 3.7e-02 | nan |
| joint_FC_8 | 2 | 0 | TimeLimit | 10.96 | 1.2e-01 | 2.4e-05 | 6.8e-02 | 4.8e-02 | nan |
| joint_FC_9 | 2 | 0 | TimeLimit | 11.47 | 1.2e-01 | 2.5e-05 | 7.0e-02 | 3.7e-02 | nan |
| nb_L1 | 2 | 0 | TimeLimit | 10.07 | 5.2e-04 | 5.6e-05 | 9.3e-07 | 2.5e-04 | 4.9e-04 |
| nql180 | 2 | 0 | TimeLimit | 10.34 | 2.3e-04 | 1.7e-05 | 3.1e-05 | 1.2e-03 | 1.1e-03 |
| qssp180 | 2 | 0 | TimeLimit | 10.59 | 1.1e-04 | 2.3e-06 | 1.3e-02 | 4.9e-02 | 2.0e-02 |
| qssp60 | 2 | 0 | TimeLimit | 11.26 | 3.5e-05 | 4.5e-06 | 3.5e-03 | 2.2e-02 | 1.1e-02 |
| qssp90 | 2 | 0 | TimeLimit | 12.39 | 1.2e-04 | 3.6e-06 | 5.1e-03 | 4.3e-02 | 2.1e-02 |
| sched_100_100_orig | 2 | 0 | TimeLimit | 10.10 | 4.0e+02 | 1.5e-01 | 7.4e-01 | 4.4e-03 | 5.4e-01 |
| sched_100_100_scaled | 2 | 0 | TimeLimit | 10.07 | 1.5e+02 | 9.0e-05 | 1.9e-02 | 1.0e-01 | 1.9e-01 |
| sched_100_50_orig | 2 | 0 | TimeLimit | 10.04 | 1.6e-01 | 1.1e-01 | 3.7e+02 | 4.8e-01 | 5.9e-01 |
| sched_100_50_scaled | 2 | 0 | TimeLimit | 10.04 | 7.4e-04 | 5.4e-07 | 1.1e-04 | 1.8e-03 | 3.4e-03 |
| sched_200_100_orig | 2 | 0 | TimeLimit | 10.18 | 4.1e+00 | 3.0e-01 | 1.4e+02 | 3.5e-01 | 8.1e-01 |
| sched_200_100_scaled | 2 | 0 | TimeLimit | 10.19 | 1.2e-01 | 2.0e-06 | 1.2e-01 | 1.5e-01 | 2.6e-02 |
| sched_50_50_orig | 2 | 0 | TimeLimit | 10.02 | 1.2e-02 | 0.0e+00 | 3.0e+03 | 4.8e-01 | 7.2e-02 |
| strictmin_2D_43_dual | 2 | 0 | TimeLimit | 10.25 | 1.6e-02 | 2.0e-06 | 3.9e-02 | 1.3e-01 | nan |
| strictmin_2D_43_primal | 2 | 0 | TimeLimit | 10.19 | 1.2e-01 | 2.1e-02 | 3.1e-03 | 2.1e-01 | nan |

Patterns in these rows, read from the tables rather than diagnosed:

- `nb`, `nb_L2`, `nql60`, `nql90` and `qssp30` end within 100 times the `1e-6`
  tolerance, and jkopt verifies all five at `1e-4`.
- The `chainsing-*-1` models, whose rotated cones have three coordinates, are
  verified at both tolerances. The `-2` and `-3` models have rotated cones of 1,000
  to 99,998 coordinates. At size 1,000 they take 13 times longer than `-1`; at sizes
  10,000 and 50,000 all four time out with relative gaps from `6e-2` to `7e-1`.
  Clarabel verifies all four.
- Every `sched_*_orig` model stops with a primal or dual residual above `1e2`. Of
  the `_scaled` variants, `sched_50_50_scaled` is verified and
  `sched_100_50_scaled` reaches `2e-3`, but `sched_100_100_scaled` keeps a primal
  residual above `3e1`.
- The largest models (`joint_FC_*`, `db-*`, `qssp180`, `nql180`, `strictmin_*`)
  stop with residuals between `2e-4` and `1e2`. Clarabel verifies three of them.

## The check

Every solver returns `x` and constraint multipliers `y` in the CBF convention:
minimize `c'x + c0` subject to `A x + b` in the constraint cones `K` and `x` in the
variable cones `Kx`, with `y` in `K*` and `s = c - A'y` in `Kx*`. A maximization
is negated first. Each adapter maps its solver's multipliers back to `y`, and
[the comparison](../scripts/compare_cblib.py) computes, in double precision:

| Measure | Definition |
| --- | --- |
| Primal | Euclidean norm of the violations of `L+`, `L-` and `L=` blocks of `A x + b` and `x`, over `1 + ‖b‖` |
| Cone | Euclidean norm of the distances of `Q` and `QR` blocks of `A x + b` and `x` to their cones, over `1 + ‖b‖` |
| Dual | Euclidean norm of the distances of `y` to `K*` and of `s` to `Kx*`, over `1 + ‖c‖` |
| Gap | `|c'x + b'y| / (1 + |c'x + c0| + |c0 - b'y|)` |

A free row or variable has dual cone `{0}`, so the dual measure also carries
stationarity. Distances to a rotated cone are measured after the orthogonal map
`(u, v, w) -> ((u + v)/√2, (u - v)/√2, w)`, which sends it onto the Lorentz cone
and preserves distances. Objective errors are `|p - ref| / max(1, |ref|)` against
the MOSEK primal objectives that CBLIB publishes for its 2014 set
([`stat.set-cblib2014.csv`](https://github.com/HFriberg/cblib-base/blob/e9c08e93d30f4c98e96e2dacc3faf9b045383963/cblib/instances/stat.set-cblib2014.csv)).
29 of the 41 instances have one. The objective error is reported but does not affect
verification.

[The unit test](../scripts/test_compare_cblib.py) solves a small model that uses
every cone code on both sides with each solver and checks that all four points pass,
that the objectives agree, and that flipping the multiplier signs fails.

## Instances

[`fetch_cblib.py --select`](../scripts/fetch_cblib.py) scans every CBLIB file of at
most 16 MiB compressed (3,288 of the 3,346 listed on 14 December 2026) and keeps, in
name order, each one that [`cbf.py`](../scripts/cbf.py) reads without integer
variables, PSD, power or exponential cones, and with at least one `Q` or `QR` cone.
Of the scanned files, 2,385 have integer variables, 800 have PSD variables, 47
exponential cones, 15 power cones, and 41 qualify. [`cblib.tsv`](cblib.tsv) pins
each by the SHA-256 of its `.cbf.gz` file. By their headers, 31 of the 58 files
above the cap are also continuous SOCPs: the twelve `2013_*` filter designs,
`beam7`, `beam30`, `db-joint-soerensen` and sixteen `joint_HO_*` models. The other
27 have integer variables and PSD constraints.

The instances range from `sambal` (31 variables) to the five `joint_FC_*` models
(539,709 variables, 730,168 rows, 2.0 million nonzeros). Eleven have rotated cones,
which jkopt's model expresses through the same orthogonal map.

## Solvers and settings

| Solver | Version | Settings | Success status |
| --- | --- | --- | --- |
| jkopt | `d5e849b` with the main checkout's uncommitted changes | `Solver::new` (PDHG), `Settings::default()` with `tolerance` and `time_limit`, one thread, `f64`; `f32` in a separate run | `Optimal` |
| Clarabel | 0.11.1 | `tol_feas = tol_gap_abs = tol_gap_rel` = tolerance, `max_threads = 1`, `time_limit = 10` | `Solved` |
| SCS | 3.3.2 | `eps_abs = eps_rel` = tolerance, `time_limit_secs = 10`, `max_iters = 1e9` | `solved` |
| ECOS | 2.0.14, built from source (no wheel for Python 3.14) | `feastol = abstol = reltol` = tolerance, default iteration limit | exit flag 0 |

`Solver::new_auto` and `Solver::new_direct` reject problems with cones, so PDHG is
the only applicable jkopt method. ECOS has no time limit; its worker process is
killed 1 s past the limit. Every Python solver runs in a persistent child process
with `OMP_NUM_THREADS=1`. Timers cover setup and solve only. CBF parsing and
conversion to each solver's form are outside the timer. For jkopt, the
[harness](harnesses/cblib.rs) times `Solver::new` and `solve`; jkopt's own limit
applies to the solve, so a `TimeLimit` can report up to 12.4 s. The solver order
rotates per instance and round.

jkopt receives linear CBF rows as row bounds, linear variable cones as variable bounds,
and `Q` and `QR` blocks as affine cones. Variable `Q` and `QR` blocks become
identity rows in a cone. The other solvers receive `G x + s = h` with zero,
nonnegative and second-order cones.

## Machine and commands

Apple M1 Pro (10 cores, 32 GiB), macOS 27.2.1, Rust 1.100.0, Python 3.14.6, NumPy
2.5.5, SciPy 1.18.1. Raw rows are in [results](results/):
[`cblib-1e-6-m1-pro.tsv`](results/cblib-1e-6-m1-pro.tsv),
[`cblib-1e-4-m1-pro.tsv`](results/cblib-1e-4-m1-pro.tsv) and
[`cblib-1e-4-f32-m1-pro.tsv`](results/cblib-1e-4-f32-m1-pro.tsv).

```sh
uv run --python 3.14 scripts/fetch_cblib.py
uv run --python 3.14 scripts/compare_cblib.py --tolerance 1e-6 --rounds 2 > .cache/runs/cblib-1e-6.tsv
uv run --python 3.14 scripts/compare_cblib.py --tolerance 1e-4 --rounds 2 --solvers jkopt scs > .cache/runs/cblib-1e-4.tsv
uv run --python 3.14 scripts/compare_cblib.py --tolerance 1e-4 --solvers jkopt --precision f32 > .cache/runs/cblib-1e-4-f32.tsv
python3 -B scripts/report_cblib.py .cache/runs/cblib-1e-6.tsv .cache/runs/cblib-1e-4.tsv .cache/runs/cblib-1e-4-f32.tsv
```

To rebuild the manifest, run `uv run --python 3.14 scripts/fetch_cblib.py --select`.
It downloads about 750 MB and resumes from `.cache/benchmarks/cblib/scan.tsv`. The
test runs from `scripts/`:

```sh
uv run --no-project --python 3.14 --with clarabel==0.11.1 --with ecos==2.0.14 --with numpy==2.5.5 --with scipy==1.18.1 --with scs==3.3.2 python -B test_compare_cblib.py
```

## Caveats

- Another benchmark sweep ran on the machine throughout. The load average was
  between 6.6 and 9.9 on 10 cores. Every solver ran on one thread, and the order
  rotated, but absolute times are noisier than on an idle machine.
- Clarabel, SCS and ECOS judge convergence with their own norms and scalings, which
  differ from this check. Clarabel claimed `Solved` on 34 or 35 instances but 16 or
  17 of those points fail the check at `1e-6`, mostly on the dual measure
  (`1e-5` to `8e-5` on the `nql` and `qssp` models). jkopt's internal measure is
  close to this one, which favors it in the claimed-to-verified ratio but not in
  the verified count.
- Five `joint_FC_*` models have the same dimensions and no solver verified any of
  them, so they weigh equally on every solver's SGM10.
- The selection is all qualifying CBLIB files under a size cap, not a curated set.
  It is dominated by a few families: nine `chainsing`, eight `sched`, eight
  `nql`/`qssp` and five `joint_FC`.
- ECOS's iteration limit (100) was left at its default.

## General affine cone programs

The [affine dual solver](../docs/architecture.md#affine-socps) verified
**64 of 64** small generated models, up from **45** on `d7aa357`.
Both builds used `direct`, automatic selection, one Apple M5 Pro CPU thread,
`f64`, 50 ms including setup, and tolerance `1e-8`. A model counts only
when it passed all three cold runs. Solver order alternates by seed and
round. [Raw runs](results/affine-socp.tsv) include every timeout.

| Generated models | Before | After |
| --- | ---: | ---: |
| Dense overlapping cones | 11/16 | 16/16 |
| Interleaved equalities | 12/16 | 16/16 |
| Cone scales from 10⁻³ to 10³ | 10/16 | 16/16 |
| Sparse coefficients and inactive cones | 12/16 | 16/16 |

In each round the baseline timed out on 16 models. Three more reported
`Optimal` with acceptable residuals but missed the known objective by
more than the relative tolerance. All 192 new runs passed both checks.

On the 45 models verified by both builds, the median paired speedup was
**4.72×**. Each pair compares the medians of its three setup and solve
times. These cases isolate the effect of dualization on small programs.
On the [41 public CBLIB models](results/affine-cblib.tsv) with a one-second
budget and tolerance `1e-6`, both builds verified the same 30 with identical
objectives and residuals. The other 11 timed out in both runs.

The [generator](../scripts/compare_affine_socp.py) uses four seeds at each
of 4, 16, 48 and 96 variables. It chooses a feasible point and constructs
complementary cone values `(1,u)` and prices proportional to `(1,−u)`
for unit vectors `u`. Inactive cones have zero prices. Setting the cost to
`Gᵀz` makes the chosen point optimal. The script checks this reference at
`1e-12` before solving. It applies the [independent residual check](#the-check)
and also requires `|p − p*| / (1 + |p| + |p*|) ≤ 1e-8`.

Build the CBLIB harness on each revision and save the executable paths
as `before` and `after`. The generated cases require no model downloads.

```sh
mise exec -- cargo bench --locked --features direct --bench cblib --no-run
mise exec -- uv run scripts/compare_affine_socp.py "$before" "$after"
mise exec -- uv run scripts/fetch_cblib.py
mise exec -- uv run scripts/compare_cblib.py --method auto --jkopt-pair "$before" "$after" --time-limit 1 --tolerance 1e-6
```

## Sparse affine SOCPs

The [sparse interior-point solver](../src/pdlp/direct/cone.rs) verified
**31 of 41** public CBLIB models within one second at `1e-6`, up from
30 on `f5cd139`. The [paired run](results/sparse-cone-cblib.tsv) used
automatic selection with `direct` on one Apple M5 Pro CPU thread in
`f64`. Both versions returned identical objectives and residuals for
the 30 shared successes. The other ten cases timed out on both builds.

In [five more paired runs](results/sparse-cone-repeat.tsv) with the same
one-second limit, `db-shear-wall` passed five times with a median of
0.406 s (range 0.402–0.478 s). The baseline timed out five times.

The [ten-second follow-up on two models](results/sparse-cone-focus.tsv)
compared the same builds. The baseline timed out on both. These two
models also informed development. Timings include setup and vary across
runs, particularly near the one-second deadline.

| Model | Variables | 1 s run | 10 s run | Relative gap at 10 s |
| --- | ---: | ---: | ---: | ---: |
| `db-shear-wall` | 43,339 | 0.452 s | 1.025 s | 9.59e-7 |
| `db-plane-strain-prism` | 227,201 | Timeout | 7.129 s | 9.87e-7 |

The [independent checker](#the-check) evaluated the exported points in
CBF coordinates. Neither model has a reference objective in the manifest.
Verification here means passing the residual and deadline checks.

### Sparse programs with known optima

The [banded generator](../scripts/compare_affine_socp.py) connects each
cone to eight adjacent variables on a ring. Successive cones share six
variables. Every third cone is inactive. The generator constructs and
checks complementary prices as in the [small affine study](#general-affine-cone-programs).
Each size has four seeds and three cold runs at `1e-8` with a 250 ms budget.
The [raw results](results/sparse-cone-banded.tsv) include every timeout.

| Variables | Baseline verified runs | Sparse solver verified runs | Median sparse time |
| ---: | ---: | ---: | ---: |
| 256 | 0/12 | 12/12 | 3.45 ms |
| 512 | 0/12 | 12/12 | 7.46 ms |
| 1,024 | 0/12 | 12/12 | 18.14 ms |

Save the CBLIB harness from each revision as `before` and `after`.
Only the public models require a download.

```sh
mise exec -- cargo bench --locked --features direct --bench cblib --no-run
mise exec -- uv run scripts/compare_affine_socp.py "$before" "$after" --banded --time-limit .25
mise exec -- uv run scripts/fetch_cblib.py
mise exec -- uv run scripts/compare_cblib.py --method auto --jkopt-pair "$before" "$after" --tolerance 1e-6 --time-limit 1
mise exec -- uv run scripts/compare_cblib.py --method auto --jkopt-pair "$before" "$after" --tolerance 1e-6 --time-limit 1 --only db-shear-wall --rounds 5
mise exec -- uv run scripts/compare_cblib.py --method auto --jkopt-pair "$before" "$after" --tolerance 1e-6 --time-limit 10 --only db-shear-wall db-plane-strain-prism
```
