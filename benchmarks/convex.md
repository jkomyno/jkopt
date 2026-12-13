# Continuous convex stress cases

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
