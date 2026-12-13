//! Named primal and dual values for independent checks.

use std::io::{BufWriter, Write};
use std::path::Path;

pub(super) fn export_point(
    path: &Path,
    model: &jkopt::MpsModel,
    solution: &jkopt::Solution,
    seconds: f64,
) -> std::io::Result<()> {
    let mut out = BufWriter::new(std::fs::File::create_new(path)?);
    writeln!(out, "{seconds}")?;

    for (names, values) in [
        (&model.column_names, &solution.x),
        (&model.row_names, &solution.y),
    ] {
        for (name, value) in names.iter().zip(values) {
            writeln!(out, "{name}\t{value}")?;
        }
    }

    out.flush()
}
