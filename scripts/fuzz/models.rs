#![no_main]

use jkopt::{parse_mps, parse_qps};
use libfuzzer_sys::fuzz_target;

// Exercise both fixed-field fallback and free-format parsing on arbitrary text.
fuzz_target!(|text: &str| {
    let linear = parse_mps(text);
    let quadratic = parse_qps(text);
    if let Ok(model) = linear {
        // QPS accepts the same linear syntax with the same interpretation.
        assert_eq!(quadratic.as_ref(), Ok(&model));
    }
    if let Ok(model) = quadratic {
        let problem = model.problem;
        assert_eq!(model.row_names.len(), problem.num_rows());
        assert_eq!(model.column_names.len(), problem.num_vars());
        assert!(
            model
                .integer_columns
                .iter()
                .all(|&i| i < problem.num_vars())
        );
        let a = problem.constraints();
        assert_eq!(&a.transpose().transpose(), a);
        if let Some(q) = problem.quadratic() {
            assert_eq!(&q.transpose(), q);
        }
    }
});
