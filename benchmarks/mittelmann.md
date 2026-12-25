# Mittelmann benchmark inputs

Use [the driver](../scripts/mittelmann.py) to compare jkopt with HiGHS on
linear, mixed-integer linear and convex quadratic programs. Two translated
AMPL models exercise jkopt's nonlinear solver. These runs use local deadlines
and independent checks. [Mittelmann's tables](https://plato.asu.edu/bench.html)
use different machines, solver settings and time limits.

## Run the panel

Run from the repository root. Start with the one-second smoke test.
The driver checks SHA-256 digests and downloads missing inputs. Use
`--list` to see the selection before building or downloading models.

```sh
mise exec -- uv run scripts/mittelmann_test.py
mise exec -- uv run scripts/mittelmann.py --full --list
mise exec -- uv run scripts/mittelmann.py
mise exec -- uv run scripts/mittelmann.py --suite lpopt --only qap15 --limit 12
mise exec -- uv run scripts/mittelmann.py --suite lpfeas qp --tolerance 1e-4
mise exec -- uv run scripts/mittelmann.py --suite lpfeas qp --device wgpu --tolerance 1e-4
```

For a larger run, pass `--full` with the desired suites. The full panel
may take several GB of disk and hours of CPU time. Use `--only` for named
models. The driver alternates solver order by input and reverses the order
on each new round. Set `--rounds 5` for five trials. Redirect stdout to
save the TSV. Each completed row is flushed immediately.

| Source | Models available | Local test |
| --- | ---: | --- |
| [LPfeas](https://plato.asu.edu/ftp/lpfeas.html) | 14 | Automatic solver selection on CPU or PDHG on GPU. Require optimal status plus primal, dual and gap checks, a stricter target than feasibility alone. |
| [LPopt](https://plato.asu.edu/ftp/lpopt.html) | 14 | Simplex with the same checks and a basic solution. Verify nonbasic positions, then ask HiGHS to factor the reported basis and compare the basic set. |
| [MILP](https://plato.asu.edu/ftp/milp.html) | 238 | Original [MIPLIB files](miplib.tsv) selected by the [existing runner](../scripts/trace_solvers.py). ASU perturbs and presolves its 240 inputs with SCIP. Require a checked point, consistent bound, gap closure and reference agreement, or agreement on infeasibility. |
| [Convex QP](https://plato.asu.edu/ftp/qpbench.html) | 138 | [Maros–Mészáros](maros.tsv) with the existing original-unit residual and complementarity checks. |
| [AMPL NLP](https://plato.asu.edu/ftp/ampl-nlp.html) | 2 | Rust objective and derivative callbacks. Recompute the objective, gradient, feasibility and first-order stationarity in Python. |

Both LP tasks use the same [nine additional models](mittelmann-lp.tsv)
and the [five shared stress inputs](stress-sources.md#selection-and-references).
The new manifest uses source filenames. ASU shortens `datt256_lp` to
`datt256`, `irish-electricity` to `irish-e`, `physiciansched3-3` to
`psched3-3` and `supportcase10` to `support10`. Dimensions count the
matrix HiGHS reads before presolve.

The [Rust worker](mittelmann.rs) implements two models from the
[AMPL source archive](https://plato.asu.edu/ftp/ampl-nlp-source/).
It needs no AMPL installation. The driver pins the source files for
provenance and uses hand translations.

* `bearing_400` keeps 160,000 nonnegative pressure values. The worker
  eliminates the zero boundary and combines adjacent triangle weights.
  The checker evaluates both triangle sums and the projected gradient.
* `elec_400` minimizes the Coulomb energy of 400 points on the unit sphere.
  The checker projects the gradient onto each tangent plane. The initial
  angles use the source distributions and seed 861276191 with NumPy's
  PCG64 generator. AMPL can produce different starting coordinates.

The solver timer includes solver construction and optimization. Input
parsing and independent checks run outside it. A row is accepted only
when the solver reports success within the limit and the checks pass.
The MILP checks do not replay branch-and-bound proofs. NLP stationarity
does not establish local or global optimality.

## Local smoke results

The [CPU run](results/mittelmann.tsv) used one Apple M5 Pro CPU thread,
binary64, a one-second limit and `1e-6` tolerance on 25 December 2026.
The local build used `direct` at `12d2b50` with the new benchmark code.
Each solver ran once per eligible case while other builds were active.
These measurements test the driver and cannot establish speed differences.

| Task | jkopt accepted | HiGHS accepted |
| --- | ---: | ---: |
| LPfeas | 0/1 | 0/1 |
| LPopt | 0/1 | 0/1 |
| MILP | 2/2 | 0/2 |
| Convex QP | 2/2 | 1/2 |
| AMPL NLP | 0/2 | No adapter |

Every miss was a timeout. Both LPopt solvers also timed out on
[`qap15` at 12 seconds](results/mittelmann-lpopt.tsv).
The two MILPs previously guided jkopt development. Their results
do not estimate coverage on the full MILP suite.

The LPfeas and QP runs support `--device wgpu` with binary32 and
`--device cuda` with binary64. HiGHS stays on CPU. The driver probes
the selected device before solving. LPopt, MILP and NLP use CPU only.
The desktop driver needs dynamic allocation and filesystem access.
It does not run on the embedded target.

The [Metal](results/mittelmann-metal.tsv) and
[CPU](results/mittelmann-cpu-1e-4.tsv) smoke runs used a one-second limit
and `1e-4` tolerance. Both jkopt configurations passed `cvxqp1_s`.
Metal also passed `qap15`, while the CPU also passed `cvxqp2_l`.
Each missed the other case on time. The Metal result on `qap15`
had only 45 ms to spare. We did not test CUDA hardware.
