use jkopt::{Bounds, Csr, Problem, SecondOrderCone};

pub(super) fn read(text: &str) -> Result<Problem, String> {
    let mut lines = text.lines();
    let mut fields = |what: &str| {
        lines
            .next()
            .ok_or_else(|| format!("missing {what} line"))
            .map(str::split_whitespace)
    };

    let counts = fields("count")?
        .map(str::parse::<usize>)
        .collect::<Result<Vec<_>, _>>()
        .map_err(|error| format!("counts: {error}"))?;

    let &[vars, rows, nnz, cones] = counts.as_slice() else {
        return Err("expected four counts".into());
    };

    let number = |field: Option<&str>| -> Result<f64, String> {
        let field = field.ok_or("missing value")?;
        field.parse().map_err(|error| format!("{field:?}: {error}"))
    };

    let index = |field: Option<&str>| -> Result<usize, String> {
        let field = field.ok_or("missing index")?;
        field.parse().map_err(|error| format!("{field:?}: {error}"))
    };

    let mut cost = Vec::with_capacity(vars);
    let (mut var_lower, mut var_upper) = (Vec::with_capacity(vars), Vec::with_capacity(vars));

    for _ in 0..vars {
        let mut line = fields("variable")?;
        cost.push(number(line.next())?);
        var_lower.push(number(line.next())?);
        var_upper.push(number(line.next())?);
    }

    let (mut row_lower, mut row_upper) = (Vec::with_capacity(rows), Vec::with_capacity(rows));

    for _ in 0..rows {
        let mut line = fields("row")?;
        row_lower.push(number(line.next())?);
        row_upper.push(number(line.next())?);
    }

    let mut entries = Vec::with_capacity(nnz);

    for _ in 0..nnz {
        let mut line = fields("nonzero")?;
        entries.push((
            index(line.next())?,
            index(line.next())?,
            number(line.next())?,
        ));
    }

    let mut blocks = Vec::with_capacity(cones);

    for _ in 0..cones {
        let mut line = fields("cone")?;
        let first = index(line.next())?;
        let offset = line
            .map(|field| number(Some(field)))
            .collect::<Result<_, _>>()?;
        blocks.push(SecondOrderCone::new(first, offset).map_err(|error| error.to_string())?);
    }

    let matrix = Csr::from_triplets(rows, vars, entries).map_err(|error| error.to_string())?;
    let row_bounds = Bounds::new(row_lower, row_upper).map_err(|error| error.to_string())?;
    let var_bounds = Bounds::new(var_lower, var_upper).map_err(|error| error.to_string())?;

    Problem::minimize(cost, matrix, row_bounds, var_bounds)
        .and_then(|problem| problem.with_cones(blocks))
        .map_err(|error| error.to_string())
}
