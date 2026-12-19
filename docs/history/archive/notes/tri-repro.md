Archived from an untracked scratch note, `tri/repro.md` (2026-12-18).

### Reproduce the three solver comparisons

Use the cached inputs and save binaries outside the checkout. Run
the first build at `131ca4f` and the second at `c737068`. The two
Maros commands build the checked-out candidate automatically.

```sh
d=$(mktemp -d)
save_build() {
  mkdir -p "$d/$1"
  mise exec -- cargo build --locked --release --features direct --bin jkopt
  cp target/release/jkopt "$d/$1/jkopt"
  PYTHONPATH=scripts python3 - "$d/$1" <<'PY'
import sys
from pathlib import Path
import bench_binary
for name in ("netlib", "maros"):
    bench_binary.build(Path(sys.argv[1]), name, ["direct"])
PY
}
# At 131ca4f
save_build base
# At c737068
save_build after
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 3 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi >"$d/maros-refinement.tsv"
uv run --with gurobipy==14.0.0 scripts/compare_netlib.py --tier 2 --rounds 3 --time-limit 1 --tolerance 1e-8 --before-binary "$d/base/netlib" --auto-binary "$d/after/netlib" --solvers auto before highs highs-ipm gurobi >"$d/netlib-trials.tsv"
uv run scripts/compare_miplib.py "$d/after/jkopt" --manifest benchmarks/holdout.tsv --seconds 10 --names neos-1396125 >"$d/activation-peers.tsv"
uv run scripts/compare_miplib.py "$d/after/jkopt" --manifest benchmarks/holdout.tsv --seconds 10 --names neos-1396125 --baseline "$d/base/jkopt" >"$d/activation-before.tsv"
uv run scripts/compare_miplib.py "$d/after/jkopt" --manifest benchmarks/holdout.tsv --seconds 30 --names neos-2626858-aoos --baseline "$d/base/jkopt" >"$d/activation-long.tsv"
uv run scripts/compare_miplib.py "$d/after/jkopt" --baseline "$d/base/jkopt" --manifest benchmarks/holdout.tsv --seconds 10 --names $(awk -F '\t' '$5=="jkopt" && $10=="1"{print $1}' benchmarks/results/project-holdout-10s.tsv) >"$d/activation-proofs.tsv"
uv run scripts/compare_netlib.py --tier 2 --rounds 7 --time-limit 1 --tolerance 1e-8 --before-binary "$d/base/netlib" --auto-binary "$d/after/netlib" --solvers auto before --only greenbeb >"$d/netlib-green.tsv"
uv run --python 3.14.6 --with gurobipy==14.0.0 scripts/compare_maros.py --rounds 9 --time-limit .5 --baseline "$d/base/maros" --solvers jkopt piqp gurobi --only qsctap1 qsctap2 qsctap3 qscsd8 qgrow7 qgrow15 qgrow22 qrecipe powell20 qadlittl cvxqp3_s qscfxm1 lotschd qbore3d qship04s s268 qsierra primalc8 >"$d/maros-refinement-focus.tsv"
```

From the revision containing the archives, use the commands in
[the benchmark guide](../../../../benchmarks/README.md) to summarize the recorded results.

