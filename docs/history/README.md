# History

This folder keeps the record of what jkopt tried, including what failed. Most of that record lived in git-ignored notes, so a fresh clone lost it. The files here are tracked.

## Contents

- [approaches.md](approaches.md) is the curated record. It has one table per area, and each row gives an approach, its outcome, one reason and the evidence.
- [archive/](archive/) holds verbatim snapshots of the notes the record cites.
  - `archive/plans/` holds the early design notes, which were never tracked. They include the "Do not build on" table, the risk list and the record of the Claude and Gemini design reviews.
  - `archive/audit/` holds the per-milestone decision logs, with columns ts, phase, decision, why, evidence and result. Its subfolders hold the small Python helpers for milestones 4, 5 and 6 and for the simplex work.
  - `archive/notes/` holds scratch notes, named `<topic>-<file>.md`.
  - `archive/papers/` holds write-ups of exploratory jkopt studies run from a separate papers repository.
- [attempts/](attempts/) holds one patch per unmerged research branch. Each patch is the output of `git format-patch -1 <branch> --stdout`.
  - `research-basis-defect.patch` samples inverse defect increments to trigger simplex refactorization. Its commit message says the extra work and changed pivot paths hurt aggregate time.
  - `research-dual-gain.patch` probes an alternate dual edge after repeated zero-price pivots. Its commit message says it improves `dfl001` but regresses the full Netlib suite at 5e-9.
  - Both branches start from `4494d7b`. Apply a patch there with `git am`.

## How the record was compiled

The archive was copied by a script, not by hand. Markdown and text files gained one first line naming the original note and the file's modification date. TSV files are unchanged apart from path scrubbing. Absolute home paths became `<home>/` and session scratch paths became `<scratch>/`. Links were then repointed at the tracked files they meant. A link to a file that was never archived became plain text marked as not preserved, and so did mentions of scratch locations. Nothing else was edited. Files over 200 KB were to be skipped, and none qualified.

The archived `audit/m4.tsv` replaces two personal cloud workspace names with placeholders. The bulky `.log` files, Rust snapshots, checkpoints and per-run TSV outputs from those logs were left out.

[approaches.md](approaches.md) draws on the archive, the research branches, commit messages on `main`, and these tracked documents. They are [docs/milestones.md](../milestones.md), [docs/architecture.md](../architecture.md), [CHANGELOG.md](../../CHANGELOG.md), and the benchmark reports [pareto](../../benchmarks/pareto.md), [holdout](../../benchmarks/holdout.md), [feasibility](../../benchmarks/feasibility.md), [milp-presolve](../../benchmarks/milp-presolve.md), [conflict-cuts](../../benchmarks/conflict-cuts.md), [compact](../../benchmarks/compact.md), [certificate-repair](../../benchmarks/certificate-repair.md) and [activation](../../benchmarks/activation.md). Every row cites at least one of these sources.

## Reading the archive

Archive files are snapshots. They can mention paths, result files, scratch folders and commands that do not exist in this repository or on your machine. Some notes are drafts with placeholders such as `@lead`. Treat their numbers as what the author recorded at that date, and prefer the tracked benchmark reports when the two disagree.
