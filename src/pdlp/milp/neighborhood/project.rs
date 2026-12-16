//! Substitute continuous equalities into variable bounds. Score swaps
//! in the projected rows and leave completion to the original LP.

use super::{Csr, Problem};

struct Row {
    lo: f64,
    hi: f64,
    value: f64,
    weight: f64,
}

impl Row {
    fn error(&self, x: f64) -> f64 {
        (self.lo - x).max(x - self.hi).max(0.)
    }
}

// A resolved column is either a switch or one row of an affine map.
// Append each new expression in row order. One transpose at the end
// gives the swap loop a contiguous slice for each switch.
fn project(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<(Vec<Row>, Csr<f64>)> {
    let n = p.num_vars();
    const SWITCH: usize = usize::MAX;
    let mut forms = vec![None; n];

    for &j in ids {
        forms[j] = Some(SWITCH);
    }

    let b = p.row_bounds();
    let mut rows = Vec::new();
    let mut offsets = Vec::new();
    let mut ptr = vec![0u32];
    let mut indices = Vec::<u32>::new();
    let mut values = Vec::<f64>::new();

    let mut scratch = vec![0.; n];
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
                .filter(|&(&j, _)| forms[j as usize].is_none());
            let Some((&col, &pivot)) = free.next() else {
                continue;
            };

            if free.next().is_some() || pivot == 0. {
                continue;
            }

            let j = col as usize;
            let mut offset = b.lower()[i];

            for (&k, &a) in cols.iter().zip(vs) {
                if k == col {
                    continue;
                }
                let r = forms[k as usize]?;

                if r == SWITCH {
                    scratch[k as usize] -= a;
                } else {
                    offset -= a * offsets[r];
                    let range = ptr[r] as usize..ptr[r + 1] as usize;
                    budget = budget.checked_sub(range.len())?;

                    for t in range {
                        scratch[indices[t] as usize] -= a * values[t];
                    }
                }
            }
            offset /= pivot;

            if !offset.is_finite() {
                return None;
            }

            budget = budget.checked_sub(n)?;

            for (k, entry) in scratch.iter_mut().enumerate() {
                let v = std::mem::take(entry) / pivot;

                if v != 0. {
                    indices.push(k as u32);
                    values.push(v);
                }
            }
            if values.len() > 200_000 {
                return None;
            }
            ptr.push(values.len() as u32);
            forms[j] = Some(rows.len());
            offsets.push(offset);
            rows.push(Row {
                lo: p.var_bounds().lower()[j] - offset,
                hi: p.var_bounds().upper()[j] - offset,
                value: 0.,
                weight: 1.,
            });
        }

        if rows.len() == before {
            break;
        }
    }

    if values.is_empty() || stop() {
        return None;
    }
    let columns = Csr::from_raw_parts(rows.len(), n, ptr, indices, values)
        .ok()?
        .transpose();
    Some((rows, columns))
}

fn update(columns: &Csr<f64>, rows: &mut [Row], j: usize, sign: f64) {
    let (rs, vs) = columns.row(j);

    for (&i, &a) in rs.iter().zip(vs) {
        rows[i as usize].value += sign * a;
    }
}

pub(super) struct Assignment {
    columns: Csr<f64>,
    rows: Vec<Row>,
    selected: Vec<usize>,
}

impl Assignment {
    pub(super) fn point(&self) -> Vec<f64> {
        let mut x = vec![0.; self.columns.nrows()];

        for &j in &self.selected {
            x[j] = 1.;
        }
        x
    }

    pub(super) fn guide(
        &mut self,
        groups: &[(usize, Vec<usize>)],
        root: &[f64],
        stop: impl Fn() -> bool,
    ) -> bool {
        let Self {
            columns,
            rows,
            selected,
        } = self;

        let mut changed = false;
        let mut budget = 4_000_000usize;

        // Move back toward the LP optimum without reopening a
        // projected violation. Undo each rejected swap immediately.
        for _ in 0..8 {
            let mut moved = false;

            for (active, (_, group)) in selected.iter_mut().zip(groups) {
                if stop() {
                    return false;
                }

                let old = *active;
                update(columns, rows, old, -1.);
                let (affected, _) = columns.row(old);
                let mut best = old;

                for &j in group {
                    if root[j] <= root[best] {
                        continue;
                    }
                    let (extra, _) = columns.row(j);
                    budget = budget.saturating_sub(affected.len() + extra.len() + 1);

                    if budget == 0 || stop() {
                        return false;
                    }

                    update(columns, rows, j, 1.);

                    if affected.iter().chain(extra).all(|&i| {
                        let r = &rows[i as usize];
                        r.error(r.value) <= 1e-8
                    }) {
                        best = j;
                    }

                    update(columns, rows, j, -1.);
                }

                update(columns, rows, best, 1.);
                moved |= old != best;
                *active = best;
            }

            changed |= moved;

            if !moved {
                break;
            }
        }

        changed
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    groups: &[(usize, Vec<usize>)],
    stop: impl Fn() -> bool,
) -> Option<Assignment> {
    if groups.iter().any(|g| g.0 != 1)
        || groups.iter().map(|g| g.1.len()).sum::<usize>() != ids.len()
    {
        return None;
    }
    let (mut rows, columns) = project(p, ids, &stop)?;
    let mut state = 42u64;
    let mut random = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize
    };

    let mut selected = groups
        .iter()
        .map(|(_, g)| g[random() % g.len()])
        .collect::<Vec<_>>();

    for &j in &selected {
        update(&columns, &mut rows, j, 1.);
    }

    let mut budget = 20_000_000usize;

    for step in 0..20_000 {
        if stop() {
            return None;
        }

        // Sample a violated row uniformly. Repeated violations get a
        // larger penalty, with decay to forget earlier assignments.
        let mut bad = None;
        let mut count = 0;
        budget = budget.checked_sub(rows.len() + selected.len())?;

        for (i, r) in rows.iter_mut().enumerate() {
            if step % 100 == 99 {
                r.weight = 0.85 * r.weight + 0.15;
            }
            if r.error(r.value) > 1e-8 {
                count += 1;

                if random().is_multiple_of(count) {
                    bad = Some(i);
                }

                if step % 5 == 0 {
                    r.weight += 1.;
                }
            }
        }

        let Some(i) = bad else {
            return Some(Assignment {
                columns,
                rows,
                selected,
            });
        };

        // Remove one contributor before comparing alternatives. Every
        // candidate then pays only its own change in weighted violation.
        let mut pick = None;
        let mut choices = 0;
        let positive = rows[i].value > rows[i].hi;

        for (k, &j) in selected.iter().enumerate() {
            let (rs, vs) = columns.row(j);

            if let Ok(t) = rs.binary_search(&(i as u32))
                && (vs[t] > 0.) == positive
            {
                choices += 1;

                if random().is_multiple_of(choices) {
                    pick = Some(k);
                }
            }
        }

        let k = pick.unwrap_or_else(|| random() % groups.len());
        let old = selected[k];
        update(&columns, &mut rows, old, -1.);

        let mut best = f64::INFINITY;

        for &j in &groups[k].1 {
            if j == old {
                continue;
            }
            let (rs, vs) = columns.row(j);
            budget = budget.checked_sub(rs.len() + 1)?;
            let mut score = 0.5 * random() as f64 / (u32::MAX as f64 + 1.);

            for (&r, &v) in rs.iter().zip(vs) {
                let r = &rows[r as usize];
                score += r.weight * (r.error(r.value + v) - r.error(r.value));
            }
            if score < best {
                best = score;
                selected[k] = j;
            }
        }
        update(&columns, &mut rows, selected[k], 1.);
    }
    None
}
