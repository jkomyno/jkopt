use super::super::units::quotient;
use super::{Budget, Loss, Model, Switch};
use crate::{Problem, Sense};

#[derive(Clone, Copy, PartialEq)]
enum Role {
    Unknown,
    Bit(usize),
    Product(usize, usize),
    Shared(usize),
    Private(usize, f64),
    Threshold,
}

// Index each z <= M*b and z <= x once. An x - z + M*b <= M
// row identifies both lookups, even when M is one. Sorting by
// the two row numbers preserves the original choice of products.
fn facets(p: &Problem, roles: &[Role], stop: impl Fn() -> bool) -> Option<Vec<(usize, usize)>> {
    let a = p.constraints();
    // Both dimensions are bounded by 2048. Index only the two
    // columns and the original row, leaving coefficients in the CSR.
    let sides = p.row_bounds().upper();
    let pairs = a
        .row_ptr()
        .windows(2)
        .zip(sides)
        .filter(|(range, rhs)| **rhs == 0. && range[1] - range[0] == 2)
        .count();

    if pairs < 2 {
        return Some(Vec::new());
    }
    let mut upper = Vec::with_capacity(pairs);

    for (r, &rhs) in sides.iter().enumerate() {
        if r.is_multiple_of(128) && stop() {
            return None;
        }
        let (cols, vs) = a.row(r);

        if rhs == 0. && cols.len() == 2 {
            let k = usize::from(vs[0] < 0.);

            if vs[k] > 0. && vs[1 - k] < 0. && roles[cols[k] as usize] == Role::Unknown {
                upper.push((cols[k] as u16, cols[1 - k] as u16, r as u16));
            }
        }
    }

    upper.sort_unstable();
    let locate = |z: u32, other: u32, ratio: f64| {
        let start = upper.partition_point(|&key| key < (z as u16, other as u16, 0));

        for &(i, j, r) in &upper[start..] {
            if u32::from(i) != z || u32::from(j) != other {
                break;
            }

            let (_, values) = a.row(r as usize);
            let k = usize::from(values[0] < 0.);

            if quotient(-values[1 - k], values[k]) == Some(ratio) {
                return Some(r as usize);
            }
        }
        None
    };

    let mut found = Vec::with_capacity(upper.len() / 2);

    for (r, &rhs) in sides.iter().enumerate() {
        if r.is_multiple_of(128) && stop() {
            return None;
        }
        let (cols, vs) = a.row(r);

        if cols.len() != 3 || rhs <= 0. {
            continue;
        }

        let mut z = None;
        let mut x = None;
        let mut bit = None;

        for (&j, &v) in cols.iter().zip(vs) {
            match roles[j as usize] {
                Role::Bit(_) if v == rhs => bit = Some(j),
                Role::Unknown if v > 0. => x = Some((j, v)),
                Role::Unknown if v < 0. => z = Some((j, -v)),
                _ => {}
            }
        }

        if let (Some((z, unit)), Some((x, weight)), Some(bit)) = (z, x, bit)
            && weight == unit
            && let Some(cap) = quotient(rhs, unit).filter(|v| *v <= 1e40)
            && let Some(gate) = locate(z, bit, cap)
            && let Some(link) = locate(z, x, 1.)
        {
            found.push((gate, link));
        }
    }

    found.sort_unstable();
    found.dedup();
    Some(found)
}

// For b in {0,1}, 0 <= z <= M*b, z <= x and x-z <= M*(1-b)
// imply z = b*x and both x and z lie in [0,M].
pub(super) fn read(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Model> {
    let n = p.num_vars();
    let a = p.constraints();
    let bounds = p.row_bounds();
    let costs = p.objective();

    if p.sense() != Sense::Minimize
        || !(1..=super::MAX_SWITCHES).contains(&ids.len())
        || n < ids.len() + 2
        || n > 2048
        || p.num_rows() > 2048
        || a.nnz() > 24000
        || p.var_bounds().lower().iter().any(|&v| v != 0.)
        // Outside the switches, two factors and at most two
        // products per switch, every column is priced at least
        // one. This includes the mandatory common threshold.
        || costs.iter().filter(|&&c| c >= 1.).count() < n.saturating_sub(3 * ids.len() + 2).max(1)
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
    let mut switches = Vec::with_capacity(ids.len());

    for (i, &j) in ids.iter().enumerate() {
        if p.var_bounds().upper()[j] != 1. || role[j] != Role::Unknown {
            return None;
        }
        role[j] = Role::Bit(i);
        switches.push(Switch {
            bit: j,
            product: [None; 2],
            losses: 0..0,
        });
    }

    let mut shared = [None; 2];
    let mut cap = [0.; 2];

    for (gate, link) in facets(p, &role, &stop)? {
        let (cols, vs) = a.row(gate);
        let k = usize::from(vs[0] < 0.);
        let z = cols[k] as usize;
        let Role::Bit(i) = role[cols[1 - k] as usize] else {
            return None;
        };

        let max = quotient(-vs[1 - k], vs[k])?;
        let (pair, _) = a.row(link);
        let other = pair[usize::from(pair[0] as usize == z)] as usize;

        if role[z] != Role::Unknown {
            continue;
        }
        let axis = match role[other] {
            Role::Shared(axis) => {
                cap[axis] = f64::min(cap[axis], max);
                axis
            }
            Role::Unknown => {
                let axis = shared.iter().position(Option::is_none)?;
                shared[axis] = Some(other);
                cap[axis] = max;
                role[other] = Role::Shared(axis);
                axis
            }
            _ => continue,
        };

        if switches[i].product[axis].replace(z).is_some() {
            return None;
        }
        role[z] = Role::Product(i, axis);
    }
    shared[0]?;

    if stop() {
        return None;
    }

    // One incidence is a possible private slack. A second incidence
    // identifies the common threshold. These slots already have room
    // for both the row number and coefficient.
    let mut threshold = None;

    for r in 0..p.num_rows() {
        let (cols, vs) = a.row(r);

        for (&j, &unit) in cols.iter().zip(vs) {
            let j = j as usize;

            match role[j] {
                Role::Unknown if costs[j] >= 1. => role[j] = Role::Private(r, unit),
                Role::Private(..) if threshold.is_none() => {
                    threshold = Some(j);
                    role[j] = Role::Threshold;
                }
                Role::Unknown | Role::Private(..) => return None,
                _ => {}
            }
        }
    }
    let threshold = threshold?;

    if role.contains(&Role::Unknown) {
        return None;
    }

    let n = role
        .iter()
        .filter(|r| matches!(r, Role::Private(..)))
        .count();
    let mut losses = Vec::with_capacity(n);

    for (slack, &kind) in role.iter().enumerate() {
        let Role::Private(r, unit) = kind else {
            continue;
        };
        // The private slack identifies the side giving the loss floor.
        // Express the row in slack units only if every ratio is exact.
        let rhs = if unit > 0. {
            bounds.lower()[r]
        } else {
            bounds.upper()[r]
        };

        let exact = |v| quotient(v, unit).filter(|x| x.abs() <= 1e40);
        let mut loss = Loss {
            slack: slack as u16,
            offset: exact(rhs)?,
            ..Loss::default()
        };

        let mut group = None;
        let mut has_threshold = false;
        let (cols, vs) = a.row(r);

        for (&j, &v) in cols.iter().zip(vs) {
            let v = exact(v)?;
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
                Role::Private(..) if j == slack => continue,
                _ => return None,
            };

            if group.replace(index).is_some_and(|old| old != index) {
                return None;
            }
        }

        if !has_threshold {
            return None;
        }

        loss.switch = group? as u8;
        losses.push(loss);
    }

    // One contiguous block in switch order keeps the previous
    // column order within each switch, including ties in loss value.
    losses.sort_unstable_by_key(|r| (r.switch, r.slack));
    let mut next = 0;

    for (i, s) in switches.iter_mut().enumerate() {
        let start = next;

        while next < losses.len() && losses[next].switch as usize == i {
            next += 1;
        }
        s.losses = start..next;
    }

    let mut budget = Budget {
        columns: vec![[0.; 2]; ids.len()],
        upper: [0.; 2],
    };

    let mut first = None;

    for r in 0..p.num_rows() {
        let (cols, vs) = a.row(r);

        if cols.is_empty()
            || !cols
                .iter()
                .all(|&j| matches!(role[j as usize], Role::Bit(_)))
        {
            continue;
        }

        let (sign, side) = if bounds.upper()[r].is_finite() {
            (1., bounds.upper()[r])
        } else if bounds.lower()[r].is_finite() {
            (-1., -bounds.lower()[r])
        } else {
            continue;
        };

        // Two parallel inequalities can consume both resource slots.
        // Price the stronger original row and leave the other slot
        // open. Exact cross products also cover non-dyadic ratios.
        if let Some((i, direction)) = first {
            let (other, values) = a.row(i);
            let compare = |x: f64, y: f64| {
                crate::scalar::products::product_sum_sign(
                    [[x, vs[0].abs()], [-y, values[0].abs()]].into_iter(),
                )
            };

            if cols == other
                && values[0] != 0.
                && vs[0] != 0.
                && values
                    .iter()
                    .zip(vs)
                    .all(|(&x, &y)| compare(direction * x, sign * y).is_eq())
            {
                if !compare(budget.upper[0], side).is_gt() {
                    continue;
                }

                first = None;
            }
        }

        let count = usize::from(first.is_some());
        budget.upper[count] = side;

        for (&j, &v) in cols.iter().zip(vs) {
            if let Role::Bit(i) = role[j as usize] {
                budget.columns[i][count] = sign * v;
            }
        }

        if first.replace((r, sign)).is_some() {
            break;
        }
    }

    Some(Model {
        cap,
        shared,
        threshold,
        switches,
        losses,
        budget,
    })
}
