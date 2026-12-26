# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.6](https://github.com/jkomyno/jkopt/compare/v0.1.5...v0.1.6) - 2026-12-26

### Added

- *(flight)* solve moving-horizon feedback games with shared constraints
- *(milp)* reuse verified incumbents and reliable branching costs
- *(pdhg)* dispatch cone projections and verify displacement rays
- *(nlp)* add opt-in funnel acceptance and feasibility restoration
- *(trajectory)* gate shifted seeds and adapt multiple shooting
- *(pdhg)* retain best f32 reports and widen mixed GPU products
- *(flight)* check moving exclusion zones against interpolated chords
- *(flight)* coordinate per-agent QP sessions with joint replay
- *(flight)* bound SCP trials and replay fallback commands on each tick
- *(flight)* compute planar feedback capture zones and bound grid errors
- *(flight)* turn joint game policies into route forecasts
- *(flight)* assign rectangular fleets and check moving pursuit clearance
- *(trajectory)* constrain capture and miss distances in Rust and Python
- *(flight)* simulate seeded maneuvers and reactive pursuit across replans
- *(flight)* plan and replay three-dimensional fleet trajectories
- *(milp)* accept verified incumbent hints for repeated solves
- *(solver)* add MISOCP support and Mittelmann benchmarks

### Other

- *(misocp)* tighten portfolio, service and unit commitment bounds
- share numerical routines and strengthen milestone regression tests
- *(milp)* compare rolling incumbent hints under matching node budgets
- *(trajectory)* assemble stage Jacobians and accumulate costs backward

## [0.1.5](https://github.com/jkomyno/jkopt/compare/v0.1.4...v0.1.5) - 2026-12-25

### Added

- *(socp)* solve sparse affine cones with a regularized primal-dual method
- *(socp)* dualize general affine cones for dense predictor-corrector solves
- *(bench)* sample paired solver panels and calibrate pass-rate estimates
- *(python)* share trajectory callbacks and diagnostics with flight control
- *(python)* expose team routes, policies and game outcomes
- *(verification)* replace Wolfram examples with Lean flight and game proofs
- *(game)* solve simultaneous team escape games over joint routes
- *(trajectory)* generalize shooting and expose flight control in Python
- *(flight)* add multi-agent trajectory control and interactive notebooks
- *(socp)* solve sparse minimax norms with a predictor-corrector method
- *(nlp)* solve dense equalities and refine coupled steps with projected Newton iterations
- *(solver)* improve conditioning and refine sparse NLP, LP and QP solutions
- *(nlp)* scale constrained solves with sparse projections and bounded L-BFGS
- *(nlp)* add limited-memory optimization and refine constrained SQP steps
- *(solver)* improve structured QP coverage, cone precision and integer bounds

### Fixed

- *(pdhg)* verify assignment mass and objective accuracy across updates
- *(nlp)* guard quadratic interpolation against quartic overshoot
- *(solver)* improve accuracy on scaled nonlinear, quadratic, conic and integer models

### Other

- *(socp)* compare sparse solves on CBLIB and banded affine cones
- *(bench)* highlight coverage, timing and sampling error with figures
- *(milp)* damp short-step pseudocosts and record the Orion comparison
- *(problems)* update verified baselines and remaining experiments
- *(solvers)* check games and optimization models against known optima
- *(assignment)* audit cold and reused sessions under changing costs
- *(pdhg)* reuse bounds and prices when recentering split QPs
- *(milp)* tighten peak partition bounds for heavy jobs and mandatory slots
- *(games)* demonstrate team strategies in an interactive Colab notebook
- simplify benchmark navigation and refresh workspace guidance

## [0.1.4](https://github.com/jkomyno/jkopt/compare/v0.1.3...v0.1.4) - 2026-12-23

### Added

- *(solver)* improve LP and QP accuracy, solve dense cones and tighten MILP gaps

## [0.1.3](https://github.com/jkomyno/jkopt/compare/v0.1.2...v0.1.3) - 2026-12-22

### Added

- *(milp)* exclude infeasible load profiles exactly and schedule shared slots jointly
- *(bench)* distinguish LP replay from agreement and verified input rounding
- *(milp)* prove balanced peak assignments by symmetry and residual load bounds
- *(hsd)* recover exact half-lines and replay flow and paired-row contradictions

### Other

- shorten cold builds of disposable lint and header tools
- parallelize proof checks and isolate compiled tool cache keys
- *(release)* recover queued macOS architectures independently
- split feature builds and cache Cargo targets with Mr Boxington
- *(python)* compile only the native library for Python wheels
- *(release)* reject invalid tags and incomplete build results promptly
- *(release)* stage exact archive builds and switch queued macOS jobs to Intel
- parallelize validation and reuse checked release trees on main
- *(release)* allow Intel macOS hosts when Apple Silicon runners are unavailable
- *(bench)* report two-job exchanges and solver heap measurements
- *(milp)* improve feasible schedules with bounded two-job exchanges
- *(bench)* publish peak assignment, plate and fleet comparisons
- *(hsd)* prove both disputed decimal LPs unbounded with exact half-lines
- *(socp)* reduce centering work on large independent ball factors
- *(bench)* separate HSD replay from archive agreement and publish four witnesses

## [0.1.2](https://github.com/jkomyno/jkopt/compare/v0.1.1...v0.1.2) - 2026-12-22

### Added

- *(socp)* normalize independent balls with fixed positive radii
- *(hsd)* recover and verify half-integral circulation anchors

### Fixed

- *(socp)* remove unused singleton bound binding
- *(release)* use the registered crates-io publishing environment
- *(release)* dispatch trusted publishing for verified main CI runs

### Other

- *(bench)* record packing proofs, simplex timings and plate checks
- *(milp)* cover label parity and exact update rebuild thresholds
- *(simplex)* store dense exchanges contiguously and visit only active transpose inputs
- *(socp)* let near-converged Newton solves finish within the trial budget
- *(socp)* assemble balance blocks in two row scans without a transpose
- *(milp)* certify uniform packings with a checked pairwise distance bound

## [0.1.1](https://github.com/jkomyno/jkopt/compare/v0.1.0...v0.1.1) - 2026-12-22

### Added

- *(hsd)* recover joint feasible anchors and boxed infeasibility proofs
- *(examples)* test noisy tracking, learned weights and continuous path clearance
- *(socp)* reduce assignment cones to sparse simplex exchanges
- *(bench)* checkpoint native solver comparisons and report speed and accuracy
- *(bench)* fetch inputs and select local GPUs with opt-in Modal runs
- *(cli)* add the hsd solve method
- *(pdlp)* check bound propagation before self-dual iterations
- *(pdlp)* add homogeneous self-dual PDHG for LPs after H-PDLP
- *(bench)* add a MIPLIB 2017 Infeas sample and a certificate harness
- *(qp)* try PDHCG-II inexact proximal steps behind a switch
- *(qp)* step diagonal quadratics exactly and split the others
- *(milp)* round disjoint choice rows under packing capacities at the root
- *(embedded)* stress the quadrotor MPC under gusts, sensor error and delay
- *(socp)* verify SOCP witnesses and recover conic infeasibility rays
- *(milp)* run several pump trajectories over one packed projection
- *(milp)* round pump targets with guarded fix-and-propagate
- *(milp)* add a PDHG feasibility pump at the root
- *(web)* compare PDHG trajectories on a production planning problem
- *(hooks)* expose opt-in PDHG step observation in Rust and Wasm
- *(embedded)* verify waypoint guidance and blocked-route certificates in f64
- *(embedded)* emit static Lorentz cone blocks and affine offsets
- *(embedded)* stop at tolerance and run MPC from an offline plan
- *(embedded)* add allocation-free no_std kernel crate
- *(nlp)* add SQP nonlinear optimization prototype with damped BFGS and elastic fallback

### Fixed

- *(milp)* keep the assignment retry order portable on wasm32
- *(release)* keep the source-only embedded crate out of the solver release
- *(socp)* isolate forced loads and accelerate sparse Newton steps
- *(hsd)* recover feasible anchors across shared columns and mixed rows
- *(socp)* recover split assignments across price ties
- *(bench)* audit MILP evidence and cover all families early
- *(nlp)* solve SQP subproblems to a tenth of the old tolerance
- *(cli)* report continuous dual objectives as estimates
- *(web)* reject integer and indicator models before preparing a session
- *(ci)* fix PyPI action name, uv shim, CUDA dynamic build, and mise-action v5.6.2

### Other

- *(bench)* report exact plate optima, time and allocation results
- *(bench)* record proof recovery, conic accuracy and fleet replays
- *(milp)* probe equal-price schedules and prune unreachable subsets
- *(hsd)* recover scaled rays, flow anchors and lifted phase-one proofs
- *(socp)* solve unit-ball load systems with sparse dual Newton steps
- *(bench)* record pivot, certificate, scheduling and device experiments
- *(milp)* diversify bounded placement retries after packing cutoffs
- *(pdhg)* protect dual steps when cone feasibility stalls
- *(milp)* stabilize primal pivot choices on uniform binary packings
- *(bench)* record basis rebuild timings and row order sensitivity
- *(simplex)* retain column positions through dense basis elimination
- *(milp)* reuse branch paths when parking and resuming search
- *(bench)* record paired solver results and remaining bottlenecks
- *(milp)* price complete machine schedules and replay exact covers
- *(lp)* dissect high-fill Schur systems and defer fallback storage
- *(bench)* record solver tradeoffs and prioritize unresolved cases
- *(cpu)* add an opt-in whole-program speed profile and paired measurements
- *(bench)* run dense assignment auctions in one persistent Metal workgroup
- *(pdhg)* unstick diagonal restarts and reuse sparse QP storage
- *(milp)* exclude impossible load profiles with integer slot prices
- *(socp)* replay native schedules against exact primal and dual bounds
- *(bench)* separate MILP throughput gains from deadline regressions
- *(pdhg)* inline scalar CSR products through the row trait
- *(pdhg)* share CPU row products across four interleaved relaxations
- *(simplex)* reuse node LP buffers and price contiguous column spans
- *(bench)* rank remaining bottlenecks from checked solver panels
- *(milp)* price conflicting assignments and expose root search work
- *(socp)* recover exact certificates from incidence and audit automatic solves
- *(hsd)* recover feasible anchors for rays and refine persistent residuals
- *(hsd)* try bounded simplex refinement near convergence
- *(lp)* screen wide equalities by normal matrix density
- *(milp)* certify fixed-charge assignments by pooling integer loads
- prioritize algorithm and device selection
- prioritize HSD certificate recovery and record solver decisions
- *(pdlp)* accelerate HSD certificate searches and refine near-feasible solutions
- *(pdlp)* apply statement spacing to the self-dual solver
- *(qp)* drop the PDHCG-II experiment
- *(qp)* bound the setup power iterations of the new QP steps
- *(references)* add H-PDLP and the MIPLIB 2017 Infeas benchmark
- reprioritize open problems and add architecture audit plans
- *(references)* add the PDFP feasibility pump and its large MIPLIB list
- *(threads)* reuse PDHG reductions and enter the pool once per batch
- *(sqp)* defer dense BFGS storage until the first subproblem
- enable Colab pip install in notebooks and add Open in Colab badges
- *(release)* add PyPI readme/urls metadata and fix 0.1.0 changelog date
- *(release)* add Linux arm64 and Windows arm64 CLI binary targets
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

## [0.1.0](https://github.com/jkomyno/jkopt/releases/tag/v0.1.0) - 2026-12-20

### Added

- initialize minimal Rust library and binary template

### Other

- research binary releases and changelog automation
- pin Rust 1.100.0 for development and CI
