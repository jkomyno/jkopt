# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.1](https://github.com/jkomyno/jkopt/compare/v0.1.0...v0.1.1) - 2026-12-19

### Fixed

- *(ci)* fix PyPI action name, uv shim, CUDA dynamic build, and mise-action v5.6.2

### Other

- add self-contained VHS CLI demo recording to README
- streamline README in STE80 style and move contributor setup to CONTRIBUTING.md

### Added

- cancel solves and read their progress through `Control`
- differentiate LP and QP solutions in forward and reverse mode with `Sensitivity`
- add a C interface
- solve parsed models with `MpsModel::solve_milp`, including MPS `INDICATORS`
- run the CBLIB harness on CPU, WGPU or CUDA
- project long Lorentz cones across GPU workgroups
- separate complemented MIR cuts on aggregated rows at the MILP root while the bound rises
- refresh reliability probes during long MILP searches with a feasible incumbent
- remove fixed columns and redundant rows and tighten one-sided MILP coefficients before search
- solve independent binary capacity rows in presolve and lift covers when MIR finds no cut
- propagate signed cardinality rows and learn short conflicts from verified infeasibility rays
- solve small binary cardinality models with a bounded bit-mask search
- separate flow covers and implied bounds in the general MILP root relaxation
- fit weighted convex sequences through tridiagonal systems with a checked fallback

### Changed

- With `direct`, `Solver::new_auto` can defer factorization for tall dense
  QPs, convex regression with uniform slope limits and selected coupled,
  mixed or wide separable QPs. If the fallback
  factorization fails, `solve` returns `Status::NumericalError`.

### Fixed

- retain small row violations next to large right-hand sides when checking MILP points and LP rays
- recover failed MILP child relaxations using implied bounds and saved parent bases
- check global convex regression objective estimates and refine long adaptive QP solves
- recover tiny simplex pivots and retain active row precision under cancellation
- reprice simplex bases when scaling or clamping amplifies a small violation
- enforce individual LP row tolerances and check projected points in the independent scorer
- prevent inward rounding of conditional constraints from excluding feasible integer solutions
- retain unresolved leaf bounds while searching sibling nodes
- restore standalone MIPLIB proof checks without a SCIP dependency
- accept an integral MILP node whose rounding drifts a big-M row, instead of stopping with a numerical error
- scale adjoint solves of quadratic layers, so that small upstream gradients stay accurate
- reject an infinite tolerance
- allow a `Solver` to move between threads

## [0.1.0](https://github.com/jkomyno/rust-template/releases/tag/v0.1.0) - 2026-11-13

### Added

- initialize minimal Rust library and binary template

### Other

- research binary releases and changelog automation
- pin Rust 1.100.0 for development and CI
