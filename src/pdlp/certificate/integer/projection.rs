//! Feasibility by sparse projection of free columns and exact lifting.
//! The rounded LP proposes a point. Only replay on the original LP
//! can establish a feasible point and an improving direction.

use std::collections::{BTreeMap, BTreeSet};

use super::{
    Bounds, Certificate, Equation, Instant, MAX_TERMS, Problem, Settings, gcd, integer, scale,
    vertex, with_direction,
};

// Include retired rows in the limits. The projection retains one side
// of each eliminated variable for exact back-substitution.
const MAX_ROWS: usize = 4 * MAX_TERMS;
const MAX_ENTRIES: usize = 32 * MAX_TERMS;
const GRID: f64 = (1u64 << 20) as f64;

// Eliminate free variables with unit coefficients. Equalities
// substitute directly. Without an equality, pair each lower side
// with every upper side only when the projected system stays sparse.
struct Projection {
    rows: Vec<Equation>,
    columns: Vec<BTreeSet<usize>>,
    free: Vec<bool>,
    lifts: Vec<(usize, Vec<Equation>)>,
    capacity: usize,
}

impl Projection {
    fn insert(&mut self, row: Equation) -> Option<()> {
        if row.terms.is_empty() {
            return (row.rhs >= 0).then_some(());
        }
        if self.rows.len() >= MAX_ROWS || row.terms.len() > super::MAX_ORDER {
            return None;
        }
        self.capacity = self.capacity.checked_sub(row.terms.len())?;

        for &j in row.terms.keys() {
            if self.free[j] {
                self.columns[j].insert(self.rows.len());
            }
        }
        self.rows.push(row);
        Some(())
    }

    fn remove(&mut self, i: usize) -> Equation {
        let row = std::mem::take(&mut self.rows[i]);

        for &j in row.terms.keys() {
            if self.free[j] {
                self.columns[j].remove(&i);
            }
        }
        row
    }

    fn project(&mut self, j: usize, limit: usize) -> Option<()> {
        let ids = &self.columns[j];

        if ids.is_empty() || ids.len() > 64 {
            return Some(());
        }

        let mut upper = Vec::new();
        let mut lower = Vec::new();

        for &i in ids {
            match self.rows[i].terms[&j] {
                1 => upper.push(i),
                -1 => lower.push(i),
                _ => return Some(()),
            }
        }

        let equality = upper.iter().find_map(|&i| {
            let a = &self.rows[i];
            lower
                .iter()
                .copied()
                .find(|&k| {
                    let b = &self.rows[k];
                    a.rhs.checked_neg() == Some(b.rhs)
                        && a.terms.len() == b.terms.len()
                        && a.terms
                            .iter()
                            .zip(&b.terms)
                            .all(|((j, v), (l, u))| j == l && v.checked_neg() == Some(*u))
                })
                .map(|k| (i, k))
        });

        if equality.is_none() && (limit == 0 || upper.len() * lower.len() > limit) {
            return Some(());
        }

        // An equality needs one substitution per other incident row.
        // Otherwise combine every opposite pair, canceling column j.
        for &i in &upper {
            for &k in &lower {
                if equality.is_some_and(|(a, b)| i != a && k != b) {
                    continue;
                }

                let mut row = self.rows[i].clone();
                row.subtract(&self.rows[k], 1, -1)?;
                self.insert(row)?;
            }
        }

        let keep = if let Some((i, _)) = equality {
            vec![i]
        } else if upper.is_empty() || (!lower.is_empty() && lower.len() < upper.len()) {
            lower.clone()
        } else {
            upper.clone()
        };

        let mut bounds = Vec::new();

        for i in upper.into_iter().chain(lower) {
            let row = self.remove(i);

            if keep.contains(&i) {
                bounds.push(row);
            }
        }
        self.lifts.push((j, bounds));
        Some(())
    }
}

fn project(p: &Problem, bits: i32, expired: impl Fn() -> bool) -> Option<Projection> {
    let v = p.var_bounds();
    let b = p.row_bounds();
    let free = (0..p.num_vars())
        .map(|j| v.lower()[j].is_infinite() && v.upper()[j].is_infinite())
        .collect();

    let mut system = Projection {
        rows: Vec::new(),
        columns: vec![BTreeSet::new(); p.num_vars()],
        free,
        lifts: Vec::new(),
        capacity: MAX_ENTRIES,
    };

    for i in 0..p.num_rows() {
        if i % 256 == 0 && expired() {
            return None;
        }
        let (cols, a) = p.constraints().row(i);

        if cols.len() > super::MAX_ORDER {
            return None;
        }

        for (side, sign) in [(b.upper()[i], 1.), (-b.lower()[i], -1.)] {
            if !side.is_finite() {
                continue;
            }
            let mut row = Equation {
                terms: BTreeMap::new(),
                rhs: integer(side, bits)?,
            };

            for (&j, &value) in cols.iter().zip(a) {
                row.terms.insert(j as usize, integer(value * sign, 0)?);
            }
            system.insert(row)?;
        }
    }

    // Substitute equalities first. Increase the per-column fill bound
    // only after cheaper eliminations have removed their neighbors.
    let mut order: Vec<_> = (0..p.num_vars()).filter(|&j| system.free[j]).collect();

    for limit in [0, 0, 1, 2, 4, 8, 16, 32] {
        order.retain(|&j| !system.columns[j].is_empty());
        order.sort_by_key(|&j| system.columns[j].len());

        for &j in &order {
            if expired() {
                return None;
            }

            system.project(j, limit)?;
        }
    }

    Some(system)
}

fn reduced_lp(
    p: &Problem,
    rows: Vec<Equation>,
    shift: &[i128],
    unit: i128,
    expired: impl Fn() -> bool,
) -> Option<(Problem, Vec<usize>)> {
    let v = p.var_bounds();
    // Merge duplicate left sides and retain the strongest upper bound.
    let mut reduced = BTreeMap::new();

    for (i, row) in rows.into_iter().enumerate() {
        if i % 256 == 0 && expired() {
            return None;
        }

        if row.terms.is_empty()
            || (row.rhs >= 0
                && row
                    .terms
                    .iter()
                    .all(|(&j, &a)| a <= 0 && v.lower()[j] >= 0.))
        {
            continue;
        }
        let rhs = reduced.entry(row.terms).or_insert(row.rhs);
        *rhs = (*rhs).min(row.rhs);
    }

    let mut map = vec![None; p.num_vars()];
    let mut active = Vec::new();
    let mut rhs = Vec::new();
    let mut entries = Vec::new();

    for (row, mut bound) in reduced {
        if expired() {
            return None;
        }

        for (j, a) in row {
            bound = bound.checked_sub(a.checked_mul(shift[j])?)?;
            let k = *map[j].get_or_insert_with(|| {
                active.push(j);
                active.len() - 1
            });
            entries.push((rhs.len(), k, a as f64));
        }

        rhs.push((bound as f64 / unit as f64 * GRID).floor() / GRID);
    }

    let select = |s: &[f64], sign: f64| {
        active
            .iter()
            .map(|&j| {
                (sign * (s[j] - shift[j] as f64 / unit as f64) * GRID).floor() / (sign * GRID)
            })
            .collect()
    };
    let phase = Problem::minimize(
        vec![0.; active.len()],
        crate::Csr::from_triplets(rhs.len(), active.len(), entries).ok()?,
        Bounds::at_most(rhs).ok()?,
        Bounds::new(select(v.lower(), -1.), select(v.upper(), 1.)).ok()?,
    )
    .ok()?;

    Some((phase, active))
}

fn repair_singletons(
    p: &Problem,
    incidence: &[usize],
    x: &mut [i128],
    denominator: i128,
    expired: impl Fn() -> bool,
) -> Option<()> {
    let b = p.row_bounds();
    let v = p.var_bounds();

    // A one-sided singleton can move toward its favorable endpoint
    // without disturbing any other row, absorbing last-bit violations.
    for i in 0..p.num_rows() {
        if i % 256 == 0 && expired() {
            return None;
        }
        let (js, a) = p.constraints().row(i);

        if b.lower()[i].is_finite() == b.upper()[i].is_finite() {
            continue;
        }
        for (&j, &coef) in js.iter().zip(a) {
            let j = j as usize;

            if incidence[j] != 1 {
                continue;
            }

            let up = (coef > 0.) == b.lower()[i].is_finite();
            let endpoint = if up { v.upper()[j] } else { v.lower()[j] };

            if endpoint.is_finite() {
                if let Some(t) = integer(endpoint, 0) {
                    x[j] = t.checked_mul(denominator)?;
                }
            } else if up {
                x[j] = x[j].checked_add(denominator)?;
            } else {
                x[j] = x[j].checked_sub(denominator)?;
            }
        }
    }
    Some(())
}

pub(in crate::pdlp) fn projected_anchor(
    p: &Problem,
    ray: &[f64],
    budget: &Settings,
    start: Instant,
    used: &mut u64,
) -> Option<Certificate> {
    let expired = || budget.expired(start);

    if *used >= budget.iteration_limit
        || expired()
        || p.num_vars() > MAX_ROWS
        || p.num_rows() > MAX_ROWS
        || p.constraints().nnz() > MAX_ENTRIES
    {
        return None;
    }
    let b = p.row_bounds();
    let bits = scale(
        b.lower()
            .iter()
            .chain(b.upper())
            .copied()
            .filter(|x| x.is_finite()),
    )?;
    let unit = integer(1., bits)?;

    // A repeated column can carry the common offset of many rows.
    // Translate before rounding to keep equal and opposite sums at zero.
    let mut shift = vec![0i128; p.num_vars()];

    let mut incidence = vec![0usize; p.num_vars()];

    for j in p.constraints().col_idx() {
        incidence[*j as usize] += 1;
    }

    for i in 0..p.num_rows() {
        if i % 256 == 0 && expired() {
            return None;
        }
        let (js, a) = p.constraints().row(i);

        if !js.is_empty() && b.upper()[i].is_finite() && b.upper()[i] != 0. {
            let (&j, &coef) = js
                .iter()
                .zip(a)
                .max_by_key(|&(&j, _)| incidence[j as usize])?;

            if coef.abs() == 1. {
                shift[j as usize] = integer(b.upper()[i] * coef, bits)?;
            }
        }
    }
    let system = project(p, bits, expired)?;
    let (phase, active) = reduced_lp(p, system.rows, &shift, unit, expired)?;
    let (point, q) = vertex(&phase, budget, start, used)?;

    // Use one integer denominator for the vertex and the eliminated rows.
    let factor = unit / gcd(unit, q);
    let denominator = q.checked_mul(factor)?;

    let mut x = vec![0i128; p.num_vars()];

    for (j, value) in active.into_iter().zip(point) {
        x[j] = value
            .checked_mul(factor)?
            .checked_add(shift[j].checked_mul(denominator / unit)?)?;
    }
    for (j, rows) in system.lifts.into_iter().rev() {
        if expired() {
            return None;
        }

        let mut limit = i128::MAX;
        let sign = rows.first()?.terms[&j];

        for row in rows {
            let mut value = row.rhs.checked_mul(denominator / unit)?;

            for (&k, &a) in &row.terms {
                value = value.checked_sub(a.checked_mul(x[k])?)?;
            }
            limit = limit.min(value);
        }
        x[j] = sign.checked_mul(limit)?;
    }
    repair_singletons(p, &incidence, &mut x, denominator, expired)?;
    with_direction(p, x, denominator, ray, expired)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Csr;

    #[test]
    fn projection_lifts_both_equality_and_inequality_pivots() {
        // x - y - s = 0.1, y >= 0, x <= 1, 1/4 <= s <= 1/2.
        // Eliminating x and y leaves s <= 1 - 0.1. The last column
        // improves the objective independently of this system.
        let mut p = Problem::minimize(
            vec![0., 0., 0., -1.],
            Csr::from_triplets(
                5,
                4,
                [
                    (0, 0, 1.),
                    (0, 1, -1.),
                    (0, 2, -1.),
                    (1, 1, 1.),
                    (2, 0, 1.),
                    (3, 2, 1.),
                    (4, 2, 2.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![0.1, 0., f64::NEG_INFINITY, 0.25, f64::NEG_INFINITY],
                vec![0.1, f64::INFINITY, 1., f64::INFINITY, 1.],
            )
            .unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 0., 0.],
                vec![f64::INFINITY, f64::INFINITY, 2., f64::INFINITY],
            )
            .unwrap(),
        )
        .unwrap();

        let ray = [0., 0., 0., 1.];
        let mut settings = Settings {
            iteration_limit: 0,
            ..Settings::default()
        };

        let mut used = 0;
        assert!(projected_anchor(&p, &ray, &settings, Instant::now(), &mut used).is_none());
        assert_eq!(used, 0);
        settings.iteration_limit = 100;
        let proof = projected_anchor(&p, &ray, &settings, Instant::now(), &mut used).unwrap();
        assert!(proof.verify(&p));
        assert!(used <= settings.iteration_limit);
        let mut lower = p.row_bounds().lower().to_vec();
        lower[3] = 1.;
        p.set_row_bounds(Bounds::new(lower, p.row_bounds().upper().to_vec()).unwrap())
            .unwrap();
        assert!(!proof.verify(&p));
        assert!(projected_anchor(&p, &ray, &settings, Instant::now(), &mut used).is_none());
    }
}
