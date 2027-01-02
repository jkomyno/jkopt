//! Exercise integer opt-in and exit codes at the command line.

use std::process::Command;

#[test]
fn require_a_deliberate_relaxation() {
    let path = std::env::temp_dir().join(format!("jkopt-binary-{}.mps", std::process::id()));
    let model = "NAME binary\nROWS\n N cost\n L cap\nCOLUMNS\n x cost -1 cap 2\n y cap 1\nRHS\n rhs cap 1\nBOUNDS\n BV b x\n UP b y 1\nENDATA\n";
    std::fs::write(&path, model).unwrap();
    let solve = |args: &[&str]| {
        let run = Command::new(env!("CARGO_BIN_EXE_jkopt"))
            .arg("solve")
            .arg(&path)
            .args(args)
            .output()
            .unwrap();
        (
            run.status.code().unwrap(),
            String::from_utf8(run.stdout).unwrap(),
        )
    };
    assert_eq!(solve(&[]).0, 2);
    assert_eq!(solve(&["--method", "milp", "--relax"]).0, 2);
    assert_eq!(solve(&["--node-limit", "1", "--relax"]).0, 2);
    let (code, lp) = solve(&["--method", "simplex", "--relax"]);
    assert_eq!(code, 0);
    let (code, mip) = solve(&["--method", "milp"]);
    assert_eq!(code, 0);
    let objective = |text: &str| {
        text.lines()
            .find_map(|l| l.strip_prefix("objective"))
            .unwrap()
            .trim()
            .parse::<f64>()
            .unwrap()
    };
    assert_eq!(objective(&lp), -0.5);
    assert_eq!(objective(&mip), 0.);
    assert!(lp.contains("dual estimate"));
    assert!(mip.contains("best bound"));

    // The integer objective rounds the root bound up to the repaired point.
    let (code, report) = solve(&["--method", "milp", "--node-limit", "1"]);
    assert_eq!(code, 0);
    assert!(report.contains("Optimal"));
    assert_eq!(objective(&report), 0.);

    // Pricing the continuous variable leaves a gap after the two LP
    // pivots. The objective alone no longer puts the bound on a grid.
    std::fs::write(&path, model.replace("y cap", "y cost -0.25 cap")).unwrap();

    let (code, report) = solve(&[
        "--method",
        "milp",
        "--node-limit",
        "1",
        "--iteration-limit",
        "2",
    ]);
    assert_eq!(code, 1);
    assert!(report.contains("NodeLimit"));
    assert_eq!(objective(&report), -0.25);
    assert!(report.contains("best bound  -5.0000000000000000e-1"));

    // Two price checks close both children without starting another LP.
    let (code, report) = solve(&["--method", "milp", "--node-limit", "1"]);
    assert_eq!(code, 0);
    assert!(report.contains("Optimal"));
    assert_eq!(objective(&report), -0.25);
    assert!(report.contains("best bound  -2.5000000000000000e-1"));
    assert!(report.contains("iterations  4"));
    std::fs::remove_file(path).unwrap();
}

#[test]
fn stopped_lp_reports_an_estimate_even_with_zero_gap() {
    // At the initial point the dual objective is zero, above the true
    // minimum of -1. The nonzero stationarity residual rules out a bound.
    let path = std::env::temp_dir().join(format!("jkopt-dual-{}.mps", std::process::id()));
    std::fs::write(
        &path,
        "NAME LP\nROWS\n N cost\n L cap\nCOLUMNS\n x cost -1 cap 1\nRHS\n rhs cap 1\nENDATA\n",
    )
    .unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_jkopt"))
        .arg("solve")
        .arg(&path)
        .args(["--method", "pdhg", "--iteration-limit", "0"])
        .output()
        .unwrap();
    std::fs::remove_file(path).unwrap();

    let report = String::from_utf8(run.stdout).unwrap();
    assert_eq!(run.status.code(), Some(1));
    assert!(report.contains("IterationLimit"));
    assert!(report.contains("dual 5.0000000000000000e-1, gap 0.0000000000000000e0"));
    assert!(report.contains("dual estimate  0.0000000000000000e0"));
    assert!(!report.contains("dual bound"));
}
