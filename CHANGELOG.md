# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- cancel solves and read their progress through `Control`
- differentiate LP and QP solutions in forward and reverse mode with `Sensitivity`
- add a C interface
- read MPS `INDICATORS` sections and solve them as big-M rows with `solve_milp_with_indicators`
- separate complemented MIR cuts on aggregated rows at the MILP root while the bound rises

### Fixed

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
