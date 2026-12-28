# Quadratic programming benchmarks

[All benchmarks](README.md)

## Maros–Mészáros quadratic programs

The [manifest](maros.tsv) pins the 138 QPS files from the
[original distribution](https://www.doc.ic.ac.uk/~im/#DATA) and records the
reference objectives. The default solve sweep uses the 116 problems with
fewer than 50,000 nonzeros in the constraint matrix and full Hessian combined.
It allows 10 seconds per solve at `1e-4` and reports setup time, solve time,
original-unit residuals, and relative objective error separately.

```sh
python3 -I scripts/fetch_benchmarks.py --suite maros
mise exec -- cargo bench --locked --bench maros -- --parse-only
mise exec -- cargo bench --locked --bench maros --features direct -- --method direct
mise exec -- cargo bench --locked --bench maros --features direct -- --method hybrid
```

To replay a timed PDHG result, pass its iteration count and allow
enough time to reach that count. Check that the status is
`IterationLimit` and the count matches. An earlier convergence or
deadline gives a different comparison. For example, this command saves
both the primal and dual vectors at a limit observed on `qscsd8`.

```sh
points=$(mktemp -d)
mise exec -- cargo bench --locked --bench maros --features direct,threads -- \
  --only qscsd8 --max-nnz 2300000 --method pdhg --tolerance 1e-6 \
  --iteration-limit 24084 --time-limit 5 --points "$points"
```

The hybrid run gives direct ADMM one tenth of the solve budget and starts
PDHG on any miss with the remaining budget. Both attempts count toward the
reported time. Both use the same `f64` optimality checks, with the quadratic
dual residual normalized by the largest stationarity term. Objective errors
use the original published BPMPD values. [High-precision follow-up work](https://arxiv.org/html/1803.07178)
documents discrepancies in some of those reference objectives.

On the M1 Pro, the earlier `f64` hybrid sweep solved **96 of 116 (82.8%)** to `1e-4`.
The direct attempt solved 75 and the PDHG fallback solved 21. Twenty reached
the 10 s limit. The shifted geometric mean solve time was 1.78 s. Of the
96 residual passes, 91 were within 1% of the published objective. The other
five were `liswet7`, `liswet8`, `liswet10`, `liswet11`, and `primalc5`.
The parse-only sweep verified the dimensions and nonzero counts of all 138
instances.

### Full automatic QP sweep

On the M1 Pro, `--method auto` solved **138/138** in one single-threaded
`f64` sweep with the same `1e-4` residual tolerance and 10 s per solve.
[Solver results](results/maros-auto-m1-pro.tsv) include separate setup
times. The shifted geometric mean solve time was 0.207 s overall and
0.0415 s for the original 116 cases. The slowest case, `cont-300`,
took 7.02 s after 0.55 s of setup. This extends the earlier sweep to
the whole archive. The two runs used different methods.

The [independent verifier](../scripts/verify_maros.py) hashes each QPS
file, reads it with HiGHS, aligns rows and columns by name and reconstructs
the symmetric Hessian product. It renames numeric RHS vector names to avoid
a parser ambiguity. [All 138 exported points](results/maros-kkt-m1-pro.tsv)
passed. The maxima of the normalized primal residual, dual residual and
relative gap were `9.14e-5`, `6.48e-5` and `6.60e-5`, respectively, rounded
up. These are tolerance checks on numerical solutions.

Of the 138 objectives, 137 were within 1% of the archived value. The
exception, `liswet8`, has published objective `7144.7006`. The [rational
checker](../scripts/bound_liswet.py) validates the identity Hessian and
second differences, constructs a feasible convex sequence and evaluates a
dual lower bound. It gives **714.470059 ≤ optimum ≤ 714.470060** for the
pinned file. The manifest preserves the original published value.

```sh
points=$(mktemp -d)
mise exec -- cargo bench --locked --bench maros --features direct -- --method auto --max-nnz 2300000 --time-limit 10 --points "$points"
uv run --python 3.15 scripts/verify_maros.py "$points" --max-nnz 2300000
python3 scripts/bound_liswet.py .cache/benchmarks/maros/liswet8.qps "$points/liswet8.tsv"
```

The [earlier ten-second comparisons](maros-comparison.md) at `1e-6`
and `1e-8` used a signed gap. The [solver review](solver-review.md)
explains the subsequent change to absolute price terms.
The [half-second comparison](pareto.md#sparse-constraint-setup-and-centering)
covers 138 models at `1e-6`, including independent checks, heap traces
and separate retests after changes to the Newton solver.
