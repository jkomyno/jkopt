Archived from an untracked scratch note, `tri/micro.md` (2026-12-18).

### Transpose storage

In `06d48c0` each column's write position starts one slot to the
right of its usual CSR offset. Once all entries have been scattered,
the position is the final end offset. This removes one allocation
of `4 × (columns + 1)` bytes. The inner loop traverses paired slices
of indices and values.

The [isolated timings](../../../../benchmarks/results/transpose-cursors.tsv) include allocation
and dropping the result. Three runs alternated order on each of ten
rounds, dropping the first two rounds of each run from the summary.
The table reports median and range in microseconds per transpose.
The wide sparse case saves more work on column offsets per entry.
The 40,000 by 5,000 case was slightly slower, with overlapping ranges.
Other builds shared the host and timings varied even in a control
with two copies of the old source.

| Rows × columns | Entries per row | Previous | New |
| --- | ---: | ---: | ---: |
| 400 × 500 | 5 | 4.80 (4.58–7.65) | 3.40 (3.25–6.05) |
| 1,000 × 30,000 | 6 | 89.38 (85.46–158.77) | 27.92 (27.31–51.49) |
| 40,000 × 40,000 | 5 | 903.65 (832.28–1759.00) | 787.50 (728.02–2012.14) |
| 40,000 × 5,000 | 15 | 1693.47 (1626.31–5091.33) | 1708.59 (1572.65–5262.71) |
| 512 × 512 | 250 | 200.95 (193.58–623.66) | 184.33 (179.97–1793.62) |

The driver compiled both versions of `src/sparse.rs` with `rustc -O`.
For shape `(m,n)` and row width `k`, entry `j` in row `i` has value
`1.0_f64` and column `(71*i + 97*j) % n`, starting from zero.
Before timing, the driver checked exact equality of the three output
arrays. Each batch transposed the same input `floor(2000000/(k*m))`
times with `std::hint::black_box` on both input and output.

