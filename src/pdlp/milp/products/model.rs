use super::{Budget, Loss, Model, Switch};
use crate::{Problem, Sense};

#[derive(Clone, Copy, PartialEq)]
enum Role {
    Unknown,
    Bit(usize),
    Product(usize, usize),
    Shared(usize),
    Threshold,
}

fn shows(p: &Problem, row: usize, terms: &[(usize, f64)], rhs: f64) -> bool {
    let (indices, values) = p.constraints().row(row);
    indices.len() == terms.len()
        && p.row_bounds().upper()[row] == rhs
        && terms.iter().all(|&(j, v)| {
            indices
                .iter()
                .zip(values)
                .any(|(&k, &x)| k as usize == j && x == v)
        })
}

// For b in {0,1}, 0 <= z <= M*b, z <= x and x-z <= M*(1-b)
// imply z = b*x and both x and z lie in [0,M].
pub(super) fn read(p: &Problem, ids: &[usize]) -> Option<Model> {
    let n = p.num_vars();
    let a = p.constraints();
    let bounds = p.row_bounds();
    let costs = p.objective();

    if p.sense() != Sense::Minimize
        || !(1..=96).contains(&ids.len())
        || n < ids.len() + 2
        || n > 2048
        || p.num_rows() > 2048
        || a.nnz() > 24000
        || p.var_bounds().lower().iter().any(|&v| v != 0.)
        || costs.iter().chain(a.values()).any(|x| x.abs() > 1e40)
        || p.offset().abs() > 1e40
        || bounds
            .lower()
            .iter()
            .chain(bounds.upper())
            .any(|x| x.is_finite() && x.abs() > 1e40)
    {
        return None;
    }

    let mut role = vec![Role::Unknown; n];
    let mut switches = Vec::new();

    for (i, &j) in ids.iter().enumerate() {
        if p.var_bounds().upper()[j] != 1. || role[j] != Role::Unknown {
            return None;
        }
        role[j] = Role::Bit(i);
        switches.push(Switch {
            bit: j,
            product: [None; 2],
            losses: Vec::new(),
        });
    }

    let columns = a.transpose();
    let mut shared = [None; 2];
    let mut cap = [0.; 2];

    for r in 0..p.num_rows() {
        let (cols, vs) = a.row(r);

        if bounds.upper()[r] != 0. || cols.len() != 2 {
            continue;
        }

        let k = usize::from(vs[0] != 1.);
        let z = cols[k] as usize;
        let bit = cols[1 - k] as usize;
        let max = -vs[1 - k];
        let Role::Bit(i) = role[bit] else { continue };

        if vs[k] != 1. || max <= 0. || role[z] != Role::Unknown {
            continue;
        }

        let rows = columns.row(z).0;

        for &idx in rows {
            let (pair, _) = a.row(idx as usize);

            if pair.len() != 2 {
                continue;
            }
            let other = pair[usize::from(pair[0] as usize == z)] as usize;

            if !matches!(role[other], Role::Unknown | Role::Shared(_))
                || !shows(p, idx as usize, &[(z, 1.), (other, -1.)], 0.)
                || !rows
                    .iter()
                    .any(|&r| shows(p, r as usize, &[(other, 1.), (z, -1.), (bit, max)], max))
            {
                continue;
            }
            let axis = match role[other] {
                Role::Shared(axis) => {
                    cap[axis] = f64::min(cap[axis], max);
                    axis
                }
                _ => {
                    let axis = shared.iter().position(Option::is_none)?;
                    shared[axis] = Some(other);
                    cap[axis] = max;
                    role[other] = Role::Shared(axis);
                    axis
                }
            };

            if switches[i].product[axis].replace(z).is_some() {
                return None;
            }
            role[z] = Role::Product(i, axis);
            break;
        }
    }

    shared[0]?;

    let mut threshold = None;
    let mut slacks = Vec::new();

    for j in 0..n {
        if role[j] == Role::Unknown {
            let (rows, values) = columns.row(j);

            if costs[j] < 1. {
                return None;
            }
            if rows.len() == 1 && values[0] == 1. {
                slacks.push((rows[0] as usize, j));
            } else {
                if threshold.replace(j).is_some() {
                    return None;
                }
                role[j] = Role::Threshold;
            }
        }
    }
    let threshold = threshold?;

    for (r, slack) in slacks {
        if !bounds.lower()[r].is_finite() {
            return None;
        }
        let mut loss = Loss {
            slack,
            offset: bounds.lower()[r],
            ..Loss::default()
        };

        let mut group = None;
        let mut has_threshold = false;
        let (cols, vs) = a.row(r);

        for (&j, &v) in cols.iter().zip(vs) {
            let j = j as usize;
            let index = match role[j] {
                Role::Threshold if v == 1. => {
                    has_threshold = true;
                    continue;
                }
                Role::Shared(axis) => {
                    loss.shared[axis] = -v;
                    continue;
                }
                Role::Product(i, axis) => {
                    loss.active[axis] = -v;
                    i
                }
                Role::Bit(i) => {
                    loss.jump = -v;
                    i
                }
                Role::Unknown if j == slack => continue,
                _ => return None,
            };

            if group.replace(index).is_some_and(|old| old != index) {
                return None;
            }
        }

        if !has_threshold {
            return None;
        }

        switches[group?].losses.push(loss);
    }

    let mut budget = Budget {
        columns: vec![[0.; 2]; ids.len()],
        upper: [0.; 2],
    };

    let mut count = 0;

    for r in 0..p.num_rows() {
        let (cols, vs) = a.row(r);

        if cols.is_empty()
            || !cols
                .iter()
                .all(|&j| matches!(role[j as usize], Role::Bit(_)))
        {
            continue;
        }

        let sign = if bounds.upper()[r].is_finite() {
            budget.upper[count] = bounds.upper()[r];
            1.
        } else if bounds.lower()[r].is_finite() {
            budget.upper[count] = -bounds.lower()[r];
            -1.
        } else {
            continue;
        };

        for (&j, &v) in cols.iter().zip(vs) {
            if let Role::Bit(i) = role[j as usize] {
                budget.columns[i][count] = sign * v;
            }
        }

        count += 1;

        if count == 2 {
            break;
        }
    }

    Some(Model {
        cap,
        shared,
        threshold,
        switches,
        budget,
    })
}
