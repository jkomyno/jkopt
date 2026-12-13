//! Exercise integer opt-in and exit codes at the command line.

use std::process::Command;

#[test]
fn require_a_deliberate_relaxation() {
    let path = std::env::temp_dir().join(format!("jkopt-binary-{}.mps", std::process::id()));
    std::fs::write(&path, "NAME binary\nROWS\n N cost\n L cap\nCOLUMNS\n x cost -1 cap 2\n y cap 1\nRHS\n rhs cap 1\nBOUNDS\n BV b x\n UP b y 1\nENDATA\n").unwrap();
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
    let (code, report) = solve(&["--method", "milp", "--node-limit", "1"]);
    assert_eq!(code, 1);
    assert!(report.contains("NodeLimit"));
    std::fs::remove_file(path).unwrap();
}
