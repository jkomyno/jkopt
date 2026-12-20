//! Integration tests for embedded solve kernels and session fallback.

use jkopt_embedded::{
    Cone, Inputs, Interval, Mcu, Plan, Selection, State, StaticSolver, Stop, Workspace,
};

fn lp_plan() -> Plan<f32, 2, 2, 4, 0, 0> {
    Plan::try_new(
        [2, 4],
        [0, 1, 0, 1],
        [1.0, 1.0, 1.0, 3.0],
        [0, 0],
        [],
        [],
        [],
        0.25,
        0.25,
    )
    .expect("valid LP plan")
}

fn qp_plan() -> Plan<f32, 2, 0, 0, 2, 0> {
    Plan::try_new([], [], [], [1, 2], [0, 1], [2.0, 2.0], [], 0.25, 0.25).expect("valid QP plan")
}

fn socp_plan() -> Plan<f32, 1, 2, 1, 0, 1> {
    Plan::try_new(
        [0, 1],
        [0],
        [1.0],
        [0],
        [],
        [],
        [Cone { first: 0, len: 2 }],
        0.2,
        0.2,
    )
    .expect("valid SOCP plan")
}

fn unlimited() -> u32 {
    1_000_000
}

#[test]
fn linear_program_reaches_its_vertex() {
    let plan = lp_plan();
    let mut workspace = Workspace::<f32, 2, 2>::new();
    let mut state = State::<f32, 2, 2>::new();
    let objective = [-1.0_f32, -2.0];
    let variables = [
        Interval {
            lower: Some(0.0),
            upper: None,
        },
        Interval {
            lower: Some(0.0),
            upper: None,
        },
    ];

    let rows = [
        Interval {
            lower: None,
            upper: Some(4.0),
        },
        Interval {
            lower: None,
            upper: Some(6.0),
        },
    ];

    let cone_offset = [0.0_f32, 0.0];
    let inputs = Inputs {
        objective: &objective,
        variables: &variables,
        rows: &rows,
        cone_offset: &cone_offset,
    };

    let kernel = Mcu::<_, 2, 2, 4, 0, 0, 20_000>::new(&plan, &mut workspace);
    let mut solver = StaticSolver::new(kernel, &mut state, 1e-2).expect("valid solver");
    let mut ticks = unlimited;
    let report = solver.solve(&inputs, &mut ticks, |_, _| true);
    assert_eq!(report.stop, Stop::Converged);
    assert_eq!(report.selection, Selection::Fresh);
    let measures = report.residuals.expect("residual measures");
    assert!(measures.primal <= 1e-2);
    assert!(measures.dual <= 1e-2);
    assert!(measures.gap <= 1e-2);
    let point = solver.certified().expect("certified point");
    assert!((point.x[0] - 3.0).abs() < 1e-2, "x0 = {}", point.x[0]);
    assert!((point.x[1] - 1.0).abs() < 1e-2, "x1 = {}", point.x[1]);
    assert!((point.y[0] + 0.5).abs() < 1e-2, "y0 = {}", point.y[0]);
    assert!((point.y[1] + 0.5).abs() < 1e-2, "y1 = {}", point.y[1]);
}

#[test]
fn quadratic_program_reaches_unconstrained_minimum() {
    let plan = qp_plan();
    let variables = [
        Interval {
            lower: None,
            upper: None,
        },
        Interval {
            lower: None,
            upper: None,
        },
    ];

    let objective = [-2.0_f32, -4.0];
    let rows: [Interval<f32>; 0] = [];
    let cone_offset: [f32; 0] = [];
    let inputs = Inputs {
        objective: &objective,
        variables: &variables,
        rows: &rows,
        cone_offset: &cone_offset,
    };

    let mut workspace = Workspace::<f32, 2, 0>::new();
    let mut state = State::<f32, 2, 0>::new();
    let kernel = Mcu::<_, 2, 0, 0, 2, 0, 2_000>::new(&plan, &mut workspace);
    let mut solver = StaticSolver::new(kernel, &mut state, 1e-2).expect("valid solver");
    let mut ticks = unlimited;
    let report = solver.solve(&inputs, &mut ticks, |_, _| true);
    assert_eq!(report.stop, Stop::Converged);
    assert_eq!(report.selection, Selection::Fresh);
    let point = solver.certified().expect("certified point");
    assert!((point.x[0] - 1.0).abs() < 1e-3, "x0 = {}", point.x[0]);
    assert!((point.x[1] - 2.0).abs() < 1e-3, "x1 = {}", point.x[1]);
}

#[test]
fn second_order_cone_program_reaches_tail_bound() {
    let plan = socp_plan();
    let variables = [Interval {
        lower: None,
        upper: None,
    }];

    let rows = [
        Interval {
            lower: None,
            upper: None,
        },
        Interval {
            lower: None,
            upper: None,
        },
    ];

    let objective = [-1.0_f32];
    let cone_offset = [1.0_f32, 0.0];
    let inputs = Inputs {
        objective: &objective,
        variables: &variables,
        rows: &rows,
        cone_offset: &cone_offset,
    };

    let mut workspace = Workspace::<f32, 1, 2>::new();
    let mut state = State::<f32, 1, 2>::new();
    let kernel = Mcu::<_, 1, 2, 1, 0, 1, 20_000>::new(&plan, &mut workspace);
    let mut solver = StaticSolver::new(kernel, &mut state, 1e-2).expect("valid solver");
    let mut ticks = unlimited;
    let report = solver.solve(&inputs, &mut ticks, |_, _| true);
    assert_eq!(report.stop, Stop::Converged);
    assert_eq!(report.selection, Selection::Fresh);
    let measures = report.residuals.expect("residual measures");
    assert!(measures.primal <= 1e-2);
    assert!(measures.dual <= 1e-2);
    assert!(measures.gap <= 1e-2);
    let point = solver.certified().expect("certified point");
    assert!((point.x[0] - 1.0).abs() < 1e-2, "x = {}", point.x[0]);
    assert!((point.y[0] - 1.0).abs() < 1e-2, "y0 = {}", point.y[0]);
    assert!((point.y[1] + 1.0).abs() < 1e-2, "y1 = {}", point.y[1]);
}

#[test]
fn session_keeps_previous_certification_on_failures() {
    let plan = lp_plan();
    let mut workspace = Workspace::<f32, 2, 2>::new();
    let mut state = State::<f32, 2, 2>::new();
    let objective = [-1.0_f32, -2.0];
    let variables = [
        Interval {
            lower: Some(0.0),
            upper: None,
        },
        Interval {
            lower: Some(0.0),
            upper: None,
        },
    ];

    let rows = [
        Interval {
            lower: None,
            upper: Some(4.0),
        },
        Interval {
            lower: None,
            upper: Some(6.0),
        },
    ];

    let cone_offset = [0.0_f32, 0.0];
    let inputs = Inputs {
        objective: &objective,
        variables: &variables,
        rows: &rows,
        cone_offset: &cone_offset,
    };

    let kernel = Mcu::<_, 2, 2, 4, 0, 0, 20_000>::new(&plan, &mut workspace);
    let mut solver = StaticSolver::new(kernel, &mut state, 1e-2).expect("valid solver");
    let mut ticks = unlimited;
    let first = solver.solve(&inputs, &mut ticks, |_, _| true);
    assert_eq!(first.stop, Stop::Converged);
    assert_eq!(first.selection, Selection::Fresh);

    let certified = solver.certified().expect("certified point");
    let certified_x = certified.x;
    let certified_y = certified.y;

    let mut zero_ticks = || 0_u32;
    let second = solver.solve(&inputs, &mut zero_ticks, |_, _| true);
    assert_eq!(second.stop, Stop::Deadline);
    assert_eq!(second.selection, Selection::Previous);
    assert_eq!(second.iterations, 0);
    assert!(second.residuals.is_none());
    let point = solver.certified().expect("certified point stays");
    assert_eq!(point.x, certified_x);
    assert_eq!(point.y, certified_y);

    let mut ticks = unlimited;
    let third = solver.solve(&inputs, &mut ticks, |_, _| false);
    assert_eq!(third.stop, Stop::Rejected);
    assert_eq!(third.selection, Selection::Previous);
    let point = solver.certified().expect("certified point stays");
    assert_eq!(point.x, certified_x);
    assert_eq!(point.y, certified_y);

    let bad_objective = [f32::NAN, -2.0];
    let bad_inputs = Inputs {
        objective: &bad_objective,
        variables: &variables,
        rows: &rows,
        cone_offset: &cone_offset,
    };

    let mut ticks = unlimited;
    let fourth = solver.solve(&bad_inputs, &mut ticks, |_, _| true);
    assert_eq!(fourth.stop, Stop::InvalidInput);
    assert_eq!(fourth.selection, Selection::Previous);
    assert_eq!(fourth.iterations, 0);
    assert!(fourth.residuals.is_none());
    let point = solver.certified().expect("certified point stays");
    assert_eq!(point.x, certified_x);
    assert_eq!(point.y, certified_y);
}

#[test]
fn fresh_invalid_input_selects_unavailable() {
    let plan = lp_plan();
    let mut workspace = Workspace::<f32, 2, 2>::new();
    let mut state = State::<f32, 2, 2>::new();
    let objective = [-1.0_f32, -2.0];
    let variables = [
        Interval {
            lower: Some(0.0),
            upper: None,
        },
        Interval {
            lower: Some(0.0),
            upper: None,
        },
    ];

    let rows = [
        Interval {
            lower: None,
            upper: Some(4.0),
        },
        Interval {
            lower: Some(7.0),
            upper: Some(6.0),
        },
    ];

    let cone_offset = [0.0_f32, 0.0];
    let inputs = Inputs {
        objective: &objective,
        variables: &variables,
        rows: &rows,
        cone_offset: &cone_offset,
    };

    let kernel = Mcu::<_, 2, 2, 4, 0, 0, 20_000>::new(&plan, &mut workspace);
    let mut solver = StaticSolver::new(kernel, &mut state, 1e-2).expect("valid solver");
    let mut ticks = unlimited;
    let report = solver.solve(&inputs, &mut ticks, |_, _| true);
    assert_eq!(report.stop, Stop::InvalidInput);
    assert_eq!(report.selection, Selection::Unavailable);
    assert!(solver.certified().is_none());
}
