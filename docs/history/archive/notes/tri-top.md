Archived from an untracked scratch note, `tri/top.md` (2026-12-18).

## Next three priorities

1. **Reduce sparse QP factorization and solve time.** Deferring
   refinement reduced the medians on `qsctap1` through `qsctap3`
   and `qscsd8` in [two runs](#maros-refinement). PIQP still led on
   those four and won 47 of 121 shared medians overall. Profile the
   remaining triangular solves and factor updates separately. Check
   all 138 cases, including eight timeouts, then test on fresh QPs.
2. **Recover `dfl001` and narrow the `greenbeb` gap.** The
   [one-second sweep](#netlib-trials) recovered `pilot87`. Separate
   ordering, factorization and fallback costs on the one remaining
   timeout. On `greenbeb`, test whether shorter updates can reduce the
   cost per pivot. HiGHS IPM took 177 ms against 616 ms for jkopt.
3. **Strengthen MILP bounds and recover the missing proof.** The
   [integer cost bound](#mandatory-integer-costs) improved one of 19
   losses from the [ten-second project replay](../../../../benchmarks/holdout.md#project-replay).
   Compare root and final bounds on the other 18. Trace the search
   on `neos-2626858-aoos`, which both builds missed at ten seconds.
   Keep the separate [reference dispute](../../../../benchmarks/milp-23.md#why-the-official-audit-fails)
   out of the win count until it is resolved.

