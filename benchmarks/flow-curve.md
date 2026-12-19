# Learning dual prices for intermediate correction budgets

Exploratory NeurIPS initial-submission study on the CPU. Working tree based
on 0bf1c7f. This standalone Python experiment in jkopt uses OR-Tools
max-flow and min-cost-flow kernels. It does not change jkopt's production
solver. The proof note in papers is experiments/throwaway/signed/curve.md.

## Protocol

An image pair defines 784 signed integer supplies by pixel difference.
Each horizontal or vertical move costs one. A reservoir balances the
difference in total mass and links to all pixels in both directions at cost
eight. The graph has 785 nodes and 4,592 arcs. Thus mass can move locally
or be removed and reintroduced at total cost 16. The solver returns the
entire optimal dual-value curve over allowed price adjustment radii, an
optimal primal flow, final prices and loss subgradients. One radius unit
means the spread of the adjustments can grow by one price unit. It is
neither elapsed time nor a fixed number of iterations.

Read the raw [MNIST image file](https://storage.googleapis.com/cvdf-datasets/mnist/t10k-images-idx3-ubyte.gz).
The loader checks its SHA-256. We repurpose the 10,000 test images as a
standalone transport dataset, ignoring labels. This design makes no
classification claim. Three training splits draw 64 random disjoint pairs
each from separate blocks of 2,000 images starting at indices 0, 2000 and
4000. Development pairs come from indices 6000–7999. The final 384 disjoint
pairs use indices 8000–9999 with permutation seed 405. Each model sees a
separate 128-pair test partition. No test image entered fitting.

The pilot selects one fixed field from a small bank. It picked the same
field for initial gap and integrated gap across all three seeds. The
subsequent experiment uses 32 feasible fields built from local mass sums
and grid distance transforms. A predictor learns two convex mixtures,
gated by relative mass imbalance. Use the same initial weights, normalized
projected updates and examples for three losses. We quantize weights to
sixteenths for prediction, and apply the subgradient at that point to the
continuous weights. This is a heuristic update. Training costs differ.
The gap direction needs only the supply vector. Area and distance use
the flow trace. Neither needs precomputed optimal price labels.

The final run compares original sixteenth-unit predictions and a common
uniform shift before flooring. All three losses use the same shift per
pair. Method order rotates randomly. The unrounded version runs first
within each method. The paired bootstrap uses 3,000 draws within the three
test partitions and conditions on the fitted models. Reported intervals
exclude training-seed uncertainty and timing-order effects.

## Reproduce

Run from jkopt with uv and Python 3.12+ using the archived package versions.

```sh
out=$(mktemp -d)
curl -fL https://storage.googleapis.com/cvdf-datasets/mnist/t10k-images-idx3-ubyte.gz -o "$out/images.gz"
uv run --no-project --with ortools==9.15.6755 --with numpy==2.5.5 python -B scripts/test_price_lists.py
for script in flow_curve flow_train flow_holdout flow_controls; do
  uv run --no-project --with ortools==9.15.6755 --with numpy==2.5.5 python -B scripts/$script.py "$out/images.gz" > "$out/$script.tsv"
done
uv run --no-project --with ortools==9.15.6755 --with numpy==2.5.5 python -B scripts/flow_capacity.py > "$out/capacity.tsv"
uv run --no-project --with ortools==9.15.6755 --with numpy==2.5.5 python -B scripts/compare_flow_curve.py
```

The audit reads the archived results/flow-curve files. The four scripts in
the loop correspond to study.tsv, train.tsv, held.tsv and control.tsv.
The pilot and training measurements are developmental. For held.tsv
divide gap, radius and remaining gaps by 16, and area2_256 by 512.
All timings are nanoseconds. A negative phase denotes full precision.
In control.tsv a negative gap records infeasibility before solving.
In capacity.tsv areas are multiplied by 128.

## Held-out results

Mean values over 384 pairs after shared rounding, with smaller better.
The last two columns measure the residual objective gap at a given
correction radius. All endpoints matched OR-Tools SimpleMinCostFlow.

| Training loss | Starting gap | Integrated gap | Radius to optimum | At 2 | At 4 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Starting gap | 29,805 | 59,298 | 8.04 | 10,685 | 4,124 |
| Integrated gap | 31,447 | 50,901 | 7.08 | 8,423 | 2,792 |
| Distance | 47,598 | 76,084 | 6.33 | 13,054 | 2,522 |

Area/gap training ratios were 0.8584 [0.8421, 0.8747] for integrated
gap and 0.7883 [0.7731, 0.8038] at two units. At radius four distance
training was best. Area training at two units beat gap training in each
partition. The corresponding means were 7492 vs 9614, 9600 vs 12269,
and 8177 vs 10172.

The area-trained trace averaged 15.045 ms at full precision versus
1.695 ms rounded, a ratio of summed times of 8.88 [8.74, 9.03].
The two traces start at different prices. They share the terminal optimum.
Mean positive-length events fell from 96.85 to 7.08. Feature generation
added 0.794 ms, for 2.489 ms online versus 2.680 ms for the direct
min-cost solver. That comparison excludes model fitting and file loading.
The separate cold zero-price trace averaged 1.995 ms. Its starting gap
was 123,994. Thus the learned method has no overall speed win against
this simpler internal control. Independent per-node stochastic rounding
violated a dual constraint on 384/384 area predictions. Deterministic
floor and nearest rounding were competitive with mean integrated gaps of
50,265 and 51,068. Floor is biased and performed slightly better on this
sample than a single shared draw.

The synthetic capacity check uses 96 complete 12-by-12 assignment graphs,
integer Manhattan costs plus random node offsets, unit capacities and
noisy predicted prices. We enumerate all eight shared phases and compare
against eight independently permuted phases per coordinate with identical
empirical means. Shared phases gave smaller mean integrated loss on every
instance. Summed scaled losses were 1,555,444 at full precision, 1,563,648
shared and 1,592,456 separately permuted. The synthetic study checks
the theorem and does not estimate application-level speed.

Integer arrays use signed int64. Data and intermediate values are small
in these runs. This prototype does not guard arbitrary user inputs against
overflow. Tests include 120 generated directed graphs and 120 capacitated
graphs, exhaustive small-domain comparisons, alternate-price subgradient
checks and negative controls. Removing the segment length from gradient
accumulation fails both generated suites on trial zero.

## Sparse inference protocol

Freeze the area training rule. Use the next 384 disjoint pairs, offsets
384 through 767 of the same permutation, in three blocks of 128. Compare
per-query elapsed time for complete checked traces from zero, shared
rounding and floor, and for the direct min-cost objective. Include
prediction and rounding. Also measure checked endpoint-only repair with
zero and shared prices. Use three randomized repeats per pair on the same
arm64 CPU, report medians within each pair then means across pairs.
Validate sparse predictions against dense integer predictions on every
pair. Exclude training, graph creation, compilation and file I/O.

From jkopt, with the data path in MNIST, run

```sh
cc -std=c11 -O3 -Wall -Wextra -Werror -shared -fPIC scripts/flow_sparse.c -o /tmp/flow_sparse.so
uv run --no-project --with ortools==9.15.6755 --with numpy==2.5.5 python -B scripts/flow_sparse.py "$MNIST" /tmp/flow_sparse.so > benchmarks/results/flow-curve/sparse.tsv
uv run --no-project --with ortools==9.15.6755 --with numpy==2.5.5 python -B scripts/flow_sparse.py --summary benchmarks/results/flow-curve/sparse.tsv
```

All 8,064 timed objectives agreed with direct min-cost flow. The C
predictor uses one summed-area table, skips zero-weight fields and fuses
the Manhattan distance sweeps with accumulation. It matched dense
predictions exactly on 32 one-hot probes and all 384 pairs. Its ABI is
specific to the checked shapes, pixel bounds and learned integer weights.

| Arm | Mean online ms | Mean price steps |
| --- | ---: | ---: |
| Cold trace | 2.013 | 10.62 |
| Dense shared trace | 2.261 | 7.16 |
| Sparse shared trace | 1.602 | 7.16 |
| Sparse floor trace | 1.612 | 7.19 |
| Cold endpoint | 1.627 | 10.62 |
| Sparse shared endpoint | 1.410 | 7.16 |
| Direct objective | 2.546 | n/a |

Prediction including rounding fell from 0.670 to 0.0367 ms. Cold/shared
ratios of mean times were 1.256 for traces (95% interval 1.241–1.272)
and 1.154 for endpoints (1.139–1.171). Floor/shared was 1.006
(0.997–1.015). We used 2,000 paired bootstrap draws within training
blocks, conditional on three fitted models and one phase per query.
The three cold/shared trace ratios were 1.239, 1.254 and 1.279.
This estimates query variation on this host. It cannot establish a speed
advantage of randomization over floor or generalization to other graphs.
The endpoint solver rebuilds each tight-arc routing. Trace computation
reuses partial flows and additionally returns the profile and gradients.
