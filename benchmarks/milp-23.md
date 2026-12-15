# Two-chain scheduling and the 250 ms regressions

In [five trials](results/chain-replay.tsv) with 250 ms per solve, both
models beat their [milestone 10 costs](milp-11.md#regressions-and-repeatability)
on every run of the new build. The comparison used one CPU thread,
`direct` release builds and a tolerance of 1e-8. Other tests shared
the host. Times exclude parsing.

| Model | Milestone 10 | Before (`ea0fa1a`) | After (`8f04b8f`) |
| --- | ---: | ---: | ---: |
| binkar10_1 | 7549.26 | 6928.52–7398.60 | 6928.52–7398.60 |
| supportcase26 | 1877.91 | 2146.18 | 1745.1241823460352 |

The earlier build already recovered the first regression. The second
model took 2,190–2,229 LP nodes before the change and timed out every
time. The new search used zero LP nodes and finished in 0.38–0.41 ms.

## Why the official audit fails

The MIPLIB v38 reference of 1745.123813 falls below the computed
lower bound of 1745.1241823460266. All five official audits reject
the claim. The reason for the reference discrepancy is unknown.
The published manifest, audit tolerance and historical results are
unchanged. Five separate runs using the [exact reference](exact/miplib.tsv)
passed the bound, gap and exported-point checks.

The [independent checker](../scripts/check_chain_schedule.py) reads the
pinned MPS and uses rational arithmetic. There are 18 jobs in one chain
and 22 in the other. Consecutive jobs in the same chain need two units
of separation. Across chains, either direction requires between four
and five units. Every feasible schedule therefore gives a strict order.
For a fixed order, starting each job as early as possible minimizes the
sum of start times. Only the immediately preceding job matters. A return
to a chain after switching twice already separates the two jobs by over
eight units. Even the last start is below 264, so inactive constraints
with a coefficient of 10,000 hold.

The checker retains the cheapest prefix for each pair of job counts,
last chain and exact last start time. It gives 21814052279325406211 /
12500000000000000 for the decimal MPS and 1964835154332209017 /
1125899906842624 for the binary64 inputs. Both are within 1e-12 of
1745.124182346033.

The [Rust search](../src/pdlp/milp/chains.rs) also handles varying
separations and nonnegative weights. At equal prefix lengths, a prefix
with no later starts on either chain and no higher cost can replace
another. It rounds lower bounds down, relaxing each incoming cross-chain
delay to the smallest for that job. It then reconstructs the selected
order with all required delays rounded up and checks every original row
and bound. An incomplete search supplies no proof. Tests compare 256
release patterns against all 16 switch settings on four jobs.

```sh
python3 scripts/check_chain_schedule.py
for i in 1 2 3 4 5; do
  uv run scripts/compare_miplib.py "$after" --baseline "$before" \
    --seconds .25 --names supportcase26 binkar10_1
  uv run scripts/compare_miplib.py "$after" --jkopt-only \
    --seconds .25 --manifest benchmarks/exact/miplib.tsv
done
```
