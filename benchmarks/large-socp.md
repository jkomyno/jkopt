# Large second-order cone programs

The [manifest](large-socp.tsv) lists all 18 models in
[Mittelmann's October 2026 SOCP comparison](https://plato.asu.edu/ftp/socp.html).
The local pilot covers the nine smallest compressed files. It uses shorter
deadlines and different hardware from ASU's one-hour runs.

## CPU pilot

On 25 December 2026, jkopt verified the three `chainsing-50000` cases.
It timed out on `beam7`, `db-joint-soerensen`, `db-plate-yield-line`,
`firL1Linfeps`, `firL2L1alph` and `firL2Linfeps`. The nine larger archives
remain untested.

| One trial per solver and model | jkopt | Clarabel 0.11.1 | SCS 3.3.2 | ECOS 2.0.14 |
| --- | ---: | ---: | ---: | ---: |
| [1 s, eight models](results/large-socp-1s.tsv) | 3/8 | 0/8 | 0/8 | 0/8 |
| [1 s, firL2Linfeps](results/large-socp-extra.tsv) | 0/1 | 0/1 | 0/1 | 0/1 |
| [10 s, three chains](results/large-socp-10s.tsv) | 3/3 | 3/3 | 1/3 | 1/3 |

Each solver used one CPU thread on an Apple M5 Pro with 48 GiB of RAM.
jkopt used the automatic binary64 solver with `direct` at `12d2b50`.
The separate trial on `firL2Linfeps` included the working tree's MISOCP
changes. jkopt returned a timeout after 1.75 s. The runner stopped the
other three workers when they exceeded the one-second grace period.
The adapters ran under Python 3.14.11 with NumPy 2.5.5 and SciPy 1.18.1.
Solver order rotated within each group. The first group contained the
three chains and both `db-` cases. The other models ran individually.
Other local builds and downloads overlapped the pilot. Use repeated trials
on an idle machine to compare speeds.

The [checker](../scripts/compare_cblib.py) requires a success status within
budget and linear, cone, dual and relative gap residuals at most `1e-6` in
the original CBF formulation. It checks rigorous objective bounds when
available. The [CBLIB reference objectives](https://github.com/HFriberg/cblib-base/blob/e9c08e93d30f4c98e96e2dacc3faf9b045383963/cblib/instances/stat.set-cblib2014.csv)
are diagnostic. ECOS returned a late success on the first chain at one second.
SCS reported success on the third chain at ten seconds but missed the cone
and dual thresholds. Both count as failures.

The clock covers setup and solve. Reading the archive, converting the model
and checking the answer happen outside that interval. `Killed` records a
worker still running one second past its deadline. No commercial solver ran.
The local Gurobi 14.0.0 license rejected a 10,002-variable linear model,
which has as many variables as the smallest model on the ASU list. No MOSEK or COPT
installation was available in the project environment.

## Reproduce

From the repository root, start with one input. Both scripts accept ASU
names or CBLIB archive names, which add `2013_` to the filter designs.

```sh
mise exec -- uv run scripts/fetch_cblib.py --large-socp --only chainsing-50000-3
mise exec -- uv run scripts/compare_cblib.py --large-socp --method auto --direct --time-limit 1 --only chainsing-50000-3
```

To repeat the CPU pilot, use the same groups and order.

```sh
mise exec -- uv run scripts/fetch_cblib.py --large-socp --only chainsing-50000-1 chainsing-50000-2 chainsing-50000-3 db-joint-soerensen db-plate-yield-line beam7 firL1Linfeps firL2L1alph firL2Linfeps
mise exec -- uv run scripts/compare_cblib.py --large-socp --method auto --direct --time-limit 1 --only chainsing-50000-1 chainsing-50000-2 chainsing-50000-3 db-joint-soerensen db-plate-yield-line
for name in beam7 firL1Linfeps firL2L1alph firL2Linfeps
do
  mise exec -- uv run scripts/compare_cblib.py --large-socp --method auto --direct --time-limit 1 --only "$name"
done
mise exec -- uv run scripts/compare_cblib.py --large-socp --method auto --direct --time-limit 10 --only chainsing-50000-1 chainsing-50000-2 chainsing-50000-3
```

Omit `--only` from both commands to run all 18. The [CBLIB files](https://cblib.zib.de/download/all/)
total 4.19 GiB compressed. The largest matrix has more than 120 million
entries. The reader loads matrix coordinates into numeric arrays and streams
jkopt's text input to disk in blocks. Allow space for several copies of the
matrix and the solver's factorization. The standard [41-model panel](conic.md#instances)
retains its 16 MiB selection limit.

The downloader resumes partial files in `.cache/benchmarks/cblib`. It checks
the compressed size and the gzip footer from CBLIB for every model. The
nine measured archives also have SHA-256 digests in the manifest. For the
remaining archives, the downloader verifies the decompressed CRC32 and size
and prints the SHA-256 for future comparisons. CRC32 detects corruption
but cannot authenticate a file.

## GPU check

A [separate wgpu run](results/large-socp-wgpu.tsv) on the same Mac used
binary32 PDHG with a `1e-4` tolerance. It reached the one-second limit on
`chainsing-50000-3`. This was a device smoke test with the working tree's
MISOCP additions. CUDA and embedded execution remain untested here.

```sh
mise exec -- uv run scripts/compare_cblib.py --large-socp --device wgpu --precision f32 --time-limit 1 --tolerance 1e-4 --only chainsing-50000-3 --solvers jkopt
```
