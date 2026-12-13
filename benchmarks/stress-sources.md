# Public LP and MILP stress inputs

Use Python 3.11 or later. Start with the first tier or select names from
[stress.tsv](stress.tsv). Each tier includes the earlier tiers.

```sh
python3 scripts/fetch_stress.py --tier 1
python3 scripts/fetch_stress.py --names bdry2 supportcase22
```

| Tier | Models | Download | Expanded | Largest matrix |
| --- | ---: | ---: | ---: | ---: |
| 1 | 8 | 3.5 MiB | 30 MiB | 524,288 nonzeros |
| 2 | 33 | 35 MiB | 567 MiB | 1,500,003 nonzeros |
| 3 | 36 | 105 MiB | 1,746 MiB | 20,078,717 nonzeros |

The fetcher checks both the archive and the expanded MPS against SHA-256
hashes. It reuses verified files in `.cache/benchmarks/stress/`. Three
Mittelmann inputs use Netlib compression inside bzip2. For these, the
fetcher compiles the pinned [Netlib decoder](https://netlib.org/lp/data/emps.c)
with `cc`. If Python on macOS cannot find a trusted issuer, point
`SSL_CERT_FILE` at a current CA bundle. On Apple Silicon with Homebrew
this can be `/opt/homebrew/etc/ca-certificates/cert.pem`.

## Compare the same input with and without integrality

```sh
mise exec -- cargo build --locked --release
model=.cache/benchmarks/stress/enlight4.mps
target/release/jkopt solve "$model" --relax --method simplex
target/release/jkopt solve "$model" --method milp --node-limit 10000
```

The LP optimum is zero. The integer problem is infeasible, so the second
command should print `Infeasible` and exit with status 1. Compare LP results
only with other continuous relaxations. In particular, an integer optimum
does not validate an LP result.

[gr4x6](https://miplib.zib.de/instance_details_gr4x6.html) exercises root
propagation. Each capacity row bounds a continuous variable through a
binary switch. With the original file, the integer optimum is 202.35
and the continuous optimum is 185.55.

## Selection and references

Five large LPs come from the [Mittelmann LPfeas](https://plato.asu.edu/ftp/lpfeas.html)
and [LPopt](https://plato.asu.edu/ftp/lpopt.html) lists. The sixth is
`16_n14` from the [network set](https://plato.asu.edu/ftp/network.html).
These tags identify inputs. Reproducing the published rankings would also
require matching the stopping criteria, hardware and basis requirements.
Rows, columns and matrix nonzeros count the MPS data loaded by HiGHS
1.16.1 before presolve. These can differ from published counts that include
objective entries or omit isolated network nodes.

Thirteen MIPs come from the [MIPLIB 2017 benchmark](https://miplib.zib.de/tag_benchmark.html)
and seventeen more from the [collection](https://miplib.zib.de/tag_collection.html).
The sample includes small integrality checks, hard scheduling and partitioning
problems, and two open cases. Tier measures input size. The separate
`difficulty` column records MIPLIB's labels on 2026-12-13.

The ten additional tier 2 cases from `supportcase16` through `eilC76-2`
form a separate evaluation set. Starting from the
[set partitioning tag](https://miplib.zib.de/tag_set_partitioning.html),
take all binary models with at most 2,000 rows, fewer than 800,000 matrix
nonzeros and a proven version 38 optimum. Exclude the six models already
used in [partition development](partition.md). The tag can describe just
part of a model. Keep all ten outcomes in the comparison, including failures.
Use one thread and a five-second solver limit per case for the first run.

The [version 38 solution file](https://miplib.zib.de/downloads/miplib2017-v38.solu)
provides `mip_status`. Only `opt` rows populate `mip_optimum`. The other
statuses record infeasibility (`inf`), an incumbent without proof (`best`),
or unknown feasibility (`unkn`). LP rows use `-`.
