//! Compile-time checks for const plan, state and workspace constructors.

use jkopt_embedded::{
    Cone, Inputs, Interval, Mcu, Plan, PlanError, Point, State, StaticSolver, Stop, Workspace,
};

const WORKSPACE: Workspace<f32, 2, 2> = Workspace::new();
const STATE: State<f32, 2, 2> = State::new();

const fn const_workspace() -> Workspace<f32, 2, 2> {
    Workspace::new()
}

const fn const_state() -> State<f32, 2, 2> {
    State::new()
}

#[test]
fn constructors_are_const_usable() {
    let workspace: Workspace<f32, 2, 2> = WORKSPACE;
    let state: State<f32, 2, 2> = STATE;
    let _ = (const_workspace(), const_state());
    assert!(state.certified().is_none());
    let _ = workspace;
}

type Qp = Plan<f32, 3, 2, 4, 5, 0>;

// Minimize with x + 2z <= 1 and -x + z <= -1/4. The middle column
// of A is empty, and both rows are active at (1/2, 1, 1/4).
static PLAN: Qp = match Qp::try_new_const(
    [2, 4],
    [0, 2, 0, 2],
    [1.0, 2.0, -1.0, 1.0],
    [2, 3, 5],
    [0, 2, 1, 0, 2],
    [2.0, 1.0, 2.0, 1.0, 2.0],
    [],
    0.125,
    0.125,
) {
    Ok(plan) => plan,
    Err(_) => panic!("invalid static QP"),
};

fn solve(plan: &Qp) -> Point<f32, 3, 2> {
    let inputs = Inputs {
        objective: &[-1.75, -2.0, -3.5],
        variables: &[Interval {
            lower: None,
            upper: None,
        }; 3],
        rows: &[
            Interval {
                lower: None,
                upper: Some(1.0),
            },
            Interval {
                lower: None,
                upper: Some(-0.25),
            },
        ],
        cone_offset: &[0.0; 2],
    };

    let mut work = Workspace::new();
    let mut state = State::new();
    let kernel = Mcu::<_, 3, 2, 4, 5, 0, 512>::new(plan, &mut work);
    let mut solver = StaticSolver::new(kernel, &mut state, 1e-6).expect("positive tolerance");
    let report = solver.solve(&inputs, &mut || 1, |_, _| true);
    assert_eq!(report.stop, Stop::Converged, "{report:?}");
    let point = solver.certified().expect("converged point");

    Point {
        x: point.x,
        y: point.y,
    }
}

#[test]
fn static_and_runtime_plans_solve_the_same_rectangular_qp() {
    let runtime = Qp::try_new(
        [2, 4],
        [0, 2, 0, 2],
        [1.0, 2.0, -1.0, 1.0],
        [2, 3, 5],
        [0, 2, 1, 0, 2],
        [2.0, 1.0, 2.0, 1.0, 2.0],
        [],
        0.125,
        0.125,
    )
    .expect("valid runtime QP");

    let point = solve(&PLAN);
    assert_eq!(point, solve(&runtime));

    for (got, expected) in point
        .x
        .into_iter()
        .chain(point.y)
        .zip([0.5, 1.0, 0.25, -1.0, -0.5])
    {
        assert!((got - expected).abs() < 1e-5, "{point:?}");
    }
}

#[test]
fn static_validation_returns_typed_errors_during_const_evaluation() {
    type Socp = Plan<f64, 1, 2, 1, 0, 1>;

    const fn build(
        end: u32,
        column: u32,
        value: f64,
        first: u32,
        step: f64,
    ) -> Result<Socp, PlanError> {
        Socp::try_new_const(
            [0, end],
            [column],
            [value],
            [0],
            [],
            [],
            [Cone { first, len: 2 }],
            0.2,
            step,
        )
    }

    const VALID: Result<Socp, PlanError> = build(1, 0, 1.0, 0, 0.2);
    const ROW: Result<Socp, PlanError> = build(u32::MAX, 0, 1.0, 0, 0.2);
    const COLUMN: Result<Socp, PlanError> = build(1, 1, 1.0, 0, 0.2);
    const VALUE: Result<Socp, PlanError> = build(1, 0, f64::NAN, 0, 0.2);
    const CONE: Result<Socp, PlanError> = build(1, 0, 1.0, u32::MAX, 0.2);
    const STEP: Result<Socp, PlanError> = build(1, 0, 1.0, 0, f64::INFINITY);

    const ASYMMETRIC: Result<Plan<f64, 2, 0, 0, 1, 0>, PlanError> =
        Plan::<f64, 2, 0, 0, 1, 0>::try_new_const([], [], [], [1, 1], [1], [1.0], [], 0.2, 0.2);

    assert_eq!(
        VALID.expect("valid cone").cones(),
        &[Cone { first: 0, len: 2 }]
    );
    assert_eq!(ROW.err(), Some(PlanError::MalformedRows));
    assert_eq!(COLUMN.err(), Some(PlanError::MalformedColumns));
    assert_eq!(VALUE.err(), Some(PlanError::NonFiniteCoefficient));
    assert_eq!(CONE.err(), Some(PlanError::ConeOutOfRange));
    assert_eq!(STEP.err(), Some(PlanError::InvalidDualStep));
    assert_eq!(ASYMMETRIC.err(), Some(PlanError::AsymmetricHessian));
}
