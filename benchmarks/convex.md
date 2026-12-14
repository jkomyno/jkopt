# Continuous convex stress cases

For the new LIPMWALK direct solver timings see the [follow-up review](solver-review.md).

The [manifest](convex.tsv) picks 22 public QPs. Each tier includes all smaller
tiers. Use `--suite mpc`, `--suite maros` or `--suite qplib` to fetch one source.

| Tier | Additions |
| --- | --- |
| 1 | Seven consecutive LIPMWALK files, WHLIPBAL0, CVXQP1_S and QPLIB_9002 with Hessian entries below 1e-10 |
| 2 | QUADCMPC3 with equality constraints, QPLIB_8845 with a dense quadratic block, QSCFXM3, CVXQP1_M and QSHIP08L |
| 3 | QPLIB_8906 and QPLIB_10034, CONT-100 and CONT-200, CVXQP1_L, QSHIP12L and BOYD2 |

From the repository root, run a small case first.

```sh
uv run scripts/fetch_convex.py --tier 1
mise exec -- cargo run --locked --release --features direct -- solve \
  .cache/benchmarks/convex/lipmwalk0.qps --method direct --time-limit 1
uv run scripts/fetch_convex.py --tier 3
uv run scripts/test_fetch_convex.py
```

The first Maros download fills the [existing cache](maros.tsv) from three
archives, about 27 MiB compressed. If Python cannot verify the QPLIB TLS
certificate, set `SSL_CERT_FILE` to your current CA bundle. On the test Mac
this was `/opt/homebrew/etc/openssl@3/cert.pem`.

## What the converter preserves

- [mpc_qpbenchmark](https://github.com/qpsolvers/mpc_qpbenchmark/tree/954906ac1f48b77e84a5bc314b7c2f00fb0d4ebc/data)
  supplies NumPy arrays. The walking and balancing models have free variables.
  QUADCMPC3 also has equalities and variable bounds. The reader disables pickle.
- [QPLIB](https://qplib.zib.de/instances.html) supplies convex continuous
  minimizations with linear constraints. The [QPLIB definition](https://qplib.zib.de/doc.html)
  applies the factor ½ to a triangular matrix. QPS mirrors its triangle, so
  the converter halves off-diagonal coefficients and preserves the diagonal.
  The converter omits starting points and labels. These files target the
  selected CCL and DCL instances with zero objective constant.
- [Maros and Mészáros](https://www.doc.ic.ac.uk/~im/#DATA) models keep the
  original QPS bytes. The manifest counts both halves of the symmetric Hessian
  in `nnz_q`, following the Maros harness.

The fetcher checks both the source digest and the final QPS digest before
writing each converted file. The tests use HiGHS to read small conversions
independently. A matching digest proves reproducibility only. Check the solve
status and residuals separately.

## Cold and warm LIPMWALK solves

```sh
uv run scripts/fetch_convex.py --suite mpc
mise exec -- cargo run --locked --release --features direct --example lipmwalk
```

On an M1 Pro, the warm session took **45.30 ms** for six updates compared
with **37.65 ms** for six fresh solves. The cold-to-warm ratio was **0.83×**.
The first three updates needed more iterations from the previous solution.
This outweighed the saving in setup time.

| Direct CPU f64 | Cold | Warm |
| --- | ---: | ---: |
| Median setup per update | 65.0 µs | 0.65 µs |
| Median total per update | 5.08 ms | 6.29 ms |
| Six-update totals, min to max | 37.38 to 37.76 ms | 44.51 to 45.42 ms |
| Iterations per six updates | 42,880 | 51,648 |
| Optimal solves | 36/36 | 36/36 |
| Under 10 ms | 30/36 | 30/36 |
| Under 50 ms | 36/36 | 36/36 |
| Worst relative residual or gap | 1.00e-4 | 9.94e-5 |

The [trial log](results/lipmwalk-m1-pro.tsv) covers six paired repetitions.
The example initializes the warm session on LIPMWALK0, then measures steps
1 through 6. Cold time includes solver construction and factorization.
Warm time includes setting the costs and row bounds. Both totals include
the solve. File I/O, parsing and the seed solve are outside the timers.
The example checks that the updated model equals the next input exactly.
It alternates which mode goes first between repetitions.

This local run used one CPU thread, default tolerance 1e-4 and a one-second
limit per solve. Other builds and browser tests shared the machine.
The worst absolute objective difference divided by one plus the absolute
reference objective was below 5.31e-6. The references came from independent
HiGHS 1.16.1 solves of the same QPS bytes with one thread and
`qp_regularization_value=1e-12`. This result covers one short sequence.
