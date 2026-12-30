//! Resolve the order of continuous substitutions separately from
//! expanding them into a matrix of coefficients for each switch.

use super::{Csr, Problem, Row, small};

#[derive(Clone, Copy)]
enum Form {
    Free,
    Switch,
    Defined { row: u32, equation: u32 },
}

pub(super) struct Elimination {
    pub rows: Vec<Row>,
    forms: Vec<Form>,
    budget: usize,
    exact: bool,
}

impl Elimination {
    // The exact caller checks integral input magnitudes first. A unit
    // pivot keeps the offsets integral throughout the substitutions.
    pub fn new(p: &Problem, ids: &[usize], exact: bool, stop: &impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let mut forms = vec![Form::Free; n];

        for &j in ids {
            forms[j] = Form::Switch;
        }

        let b = p.row_bounds();
        let mut rows = Vec::<Row>::new();
        let mut budget = 2_000_000usize;

        loop {
            let before = rows.len();

            for i in 0..p.num_rows() {
                if i % 32 == 0 && stop() {
                    return None;
                }
                if b.lower()[i] != b.upper()[i] {
                    continue;
                }
                let (cols, vs) = p.constraints().row(i);
                budget = budget.checked_sub(cols.len() + 1)?;
                let mut free = cols
                    .iter()
                    .zip(vs)
                    .filter(|&(&j, _)| matches!(forms[j as usize], Form::Free));
                let Some((&col, &pivot)) = free.next() else {
                    continue;
                };

                if free.next().is_some() || pivot == 0. {
                    continue;
                }

                if exact && pivot.abs() != 1. {
                    return None;
                }

                let j = col as usize;
                let mut offset = b.lower()[i];

                for (&k, &a) in cols.iter().zip(vs) {
                    if let Form::Defined { row, .. } = forms[k as usize] {
                        offset -= a * rows[row as usize].offset;
                    }
                }
                offset /= pivot;

                if !offset.is_finite() || (exact && offset.abs() > small::MAX) {
                    return None;
                }

                forms[j] = Form::Defined {
                    row: u32::try_from(rows.len()).ok()?,
                    equation: u32::try_from(i).ok()?,
                };
                rows.push(Row {
                    variable: j,
                    offset,
                    lo: p.var_bounds().lower()[j] - offset,
                    hi: p.var_bounds().upper()[j] - offset,
                    value: 0.,
                    weight: 1.,
                    price: None,
                });
            }

            if rows.len() == before {
                break;
            }
        }

        if rows.is_empty() || stop() {
            return None;
        }
        for i in 0..p.num_rows() {
            if i % 128 == 0 && stop() {
                return None;
            }
            let (cols, vs) = p.constraints().row(i);

            if let ([a, b], [c, d]) = (cols, vs)
                && c.abs() == 1.
                && *c == -*d
            {
                // Recover delay >= start + offset in either row orientation.
                for (sign, offset) in [
                    (*c, p.row_bounds().lower()[i]),
                    (-*c, -p.row_bounds().upper()[i]),
                ] {
                    let (y, start) = if sign > 0. { (*a, *b) } else { (*b, *a) };
                    let y = y as usize;

                    if offset.is_finite()
                        && p.sense().sign() * p.objective()[y] == 1.
                        && let Form::Defined { row, .. } = forms[start as usize]
                    {
                        let r = row as usize;
                        rows[r].price = Some((y, rows[r].offset + offset));
                    }
                }
            }
        }

        Some(Self {
            rows,
            forms,
            budget,
            exact,
        })
    }

    pub fn source(&self, j: usize) -> Option<usize> {
        match self.forms[j] {
            Form::Defined { equation, .. } => Some(equation as usize),
            _ => None,
        }
    }

    // Append each expression in dependency order. A single transpose
    // then gives the swap loop a contiguous slice for each switch.
    pub fn expand(mut self, p: &Problem, stop: &impl Fn() -> bool) -> Option<(Vec<Row>, Csr<f64>)> {
        let n = p.num_vars();
        let mut ptr = Vec::with_capacity(self.rows.len() + 1);
        ptr.push(0u32);

        let mut indices = Vec::<u32>::new();
        let mut values = Vec::<f64>::new();

        let mut scratch = vec![0.; n];

        for (r, target) in self.rows.iter().enumerate() {
            if r.is_multiple_of(32) && stop() {
                return None;
            }

            let (cols, vs) = p.constraints().row(self.source(target.variable)?);
            let mut pivot = 0.;

            for (&k, &a) in cols.iter().zip(vs) {
                if k as usize == target.variable {
                    pivot = a;
                    continue;
                }
                match self.forms[k as usize] {
                    Form::Free => return None,
                    Form::Switch => scratch[k as usize] -= a,
                    Form::Defined { row, .. } => {
                        let j = row as usize;
                        let range = ptr[j] as usize..ptr[j + 1] as usize;
                        self.budget = self.budget.checked_sub(range.len())?;

                        for t in range {
                            scratch[indices[t] as usize] -= a * values[t];
                        }
                    }
                }
            }

            self.budget = self.budget.checked_sub(n)?;

            for (k, entry) in scratch.iter_mut().enumerate() {
                let v = std::mem::take(entry) / pivot;

                if self.exact && !(0. ..=small::MAX).contains(&v) {
                    return None;
                }
                if v != 0. {
                    indices.push(k as u32);
                    values.push(v);
                }
            }
            if values.len() > 200_000 {
                return None;
            }
            ptr.push(values.len() as u32);
        }
        if values.is_empty() || stop() {
            return None;
        }

        drop(scratch);
        drop(self.forms);
        let columns = Csr::from_raw_parts(self.rows.len(), n, ptr, indices, values)
            .ok()?
            .transpose();
        Some((self.rows, columns))
    }
}
