# Feasibility pump at the root

On a seeded sample of 67 MIPLIB 2017 inputs at 10 seconds, the pump
found one new first point (`neos-1582420`, cost 97 at 0.36 s) and a
better point on `var-smallemery-m6j6` (−137.19 against −129.84,
first point at 0.82 s instead of 2.66 s). It delayed the same first
point on three inputs by 0.9 to 1.7 s. All other inputs matched.
No input in the 27 PDFP large-instance runs gained a point.

## What runs

[The pump](../src/pdlp/milp/pump.rs) runs once at the root when the
existing root heuristics found nothing and the model qualifies for the
sparse dive. It gets a tenth of the remaining time. It combines three
papers.

| Source | Adopted |
| --- | --- |
| PDFP, arXiv 2611.03629 | Warm-started PDHG projections with the 1e-2 × 0.98ᵏ tolerance schedule and 1e-4 floor, hashed cycle detection, Fischetti-Glover-Lodi flips and perturbations, rounding of every projected point, and guarded two-phase rounding with propagation. |
| cuOpt, arXiv 2510.20499 | A one-second cap per projection, feasibility jump from the rounded point, and an objective cutoff that keeps pumping for strictly better points. |
| MT-FP, arXiv 2612.07691 | Four trajectories with stochastic first rounding, an eight-target memory, small random flips on repeats and redraws every 20 rounds. They are packed as lanes of one projection. |

Two parts differ from the papers. `Problem` cannot express PDFP's
saddle form, so a general integer with an interior target gets an
auxiliary distance column and two rows. The packed lanes share one
stopping test, where MT-FP stops each lane on its own.

## Sample

The [sample](results/pump-sample.tsv) draws 40 feasible inputs from the
240-model [manifest](miplib.tsv) with seed 2611. It adds the 28 inputs
that both the manifest and PDFP's large list share
([references/PDFP/benchmark/instances.txt](../references/PDFP/benchmark/instances.txt)).
`square47` exceeded 1 GiB expanded and was skipped by both builds.
The other 114 PDFP inputs come from the full MIPLIB collection and are
not cached. Each has at least a million nonzeros.

| Inputs | Baseline points | Pump points | Earlier first point | Later first point |
| --- | ---: | ---: | ---: | ---: |
| 40 sampled | 25 | 26 | 2 | 2 |
| 27 PDFP large | 1 | 1 | 0 | 1 |

Earlier and later count changes above 0.1 s that reproduced in three
repeats.

## Repeats

[Three alternating repeats](results/pump-repeats.tsv) of the five
inputs that changed gave the same costs and first-point times within
0.1 s, except one cost on `var-smallemery-m6j6`. A one-lane build
was tested to check whether four lanes cost time on CPU.

| Input | Baseline | Four lanes | One lane |
| --- | --- | --- | --- |
| neos-1582420 | none | 97 at 0.36 s | none |
| var-smallemery-m6j6 | −129.84 at 2.66 s | −135.06 or −137.19 at 0.82 s | −135.06 at 0.46 s |
| csched008 | 188 at 0.13 s | 188 at 1.13 s | 188 at 1.13 s |
| swath1 | 386.71 at 1.14 s | 386.71 at 2.06 s | 386.71 at 2.06 s |
| neos-848589 | 7.894e6 at 2.43 s | 7.894e6 at 4.10 s | 7.894e6 at 3.46 s |

The delays come from the pump's one-second share when it fails and a
later root heuristic then finds the same point (inferred from the
equal costs and the one-second offsets). Only four lanes found the
`neos-1582420` point, so four remains the default.

## Conditions

Both builds used release mode with `direct`, one thread and tolerance
1e-8 on an Apple M1 Pro. The baseline was built from `1b4f8fb`.
It differs from the pump's parent only by the web example in `d077a9a`. Other jobs shared the host, with a load average near 14
on 10 cores. The harness alternated builds per input. Timings are
single observations per repeat. Points are checked by jkopt against the
original rows. This run did not export points for the independent
checker.

## Reproduce

```sh
mise exec -- cargo build --locked --release --features direct --bin jkopt
uv run scripts/compare_miplib.py target/release/jkopt --baseline "$before" \
  --names $(cut -f1 benchmarks/results/pump-sample.tsv | tail -n +2 | sort -u) \
  --seconds 10 --max-mib 1024
```
