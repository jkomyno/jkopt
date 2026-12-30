use super::super::units::quotient;
use super::{Bin, Model, Problem};
use crate::Sense;

// All terms except one in a placement column have the form s_i w,
// where the desired load shares sum to 1. Its own term is (s_j - 1)w.
// Two different destinations and one common share fix the scale.
fn shares(columns: &[f64], m: usize, owners: &[Option<usize>]) -> Option<(usize, Vec<usize>)> {
    let a = owners.iter().position(Option::is_some)?;
    let b = owners.iter().position(|o| o.is_some() && *o != owners[a])?;
    let i = owners[a]?;
    let j = owners[b]?;
    let v = &columns[a * m..][..m];
    let u = &columns[b * m..][..m];
    let shared = (0..v.len()).find(|&r| r != i && r != j && u[r] > 0.)?;
    let weight = v[shared] / u[shared] * u[i] - v[i];

    if !weight.is_finite() || weight <= 0. {
        return None;
    }

    let rates: Vec<_> = v
        .iter()
        .enumerate()
        .map(|(r, &x)| x / weight + f64::from(r == i))
        .collect();

    if rates.iter().any(|&r| !(0.0..1.0).contains(&r)) {
        return None;
    }
    let d = denominator(&rates)?;
    let parts: Vec<_> = rates
        .iter()
        .map(|&s| (s * d as f64).round() as usize)
        .collect();

    if parts.contains(&0) || parts.iter().sum::<usize>() != d {
        return None;
    }

    Some((d, parts))
}

fn denominator(values: &[f64]) -> Option<usize> {
    (1..=1024).find(|&d| {
        values.iter().all(|&x| {
            let v = x * d as f64;
            (v - v.round()).abs() <= 1e-7
        })
    })
}

impl Model {
    pub(super) fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();
        let extra = n.checked_sub(ids.len())?;

        if !(6..=32).contains(&extra)
            || !extra.is_multiple_of(2)
            || ids.len() > 320
            || p.num_rows() > 640
            || p.sense() != Sense::Minimize
            || p.offset() != 0.
            || p.var_bounds().lower().iter().any(|&v| v != 0.)
        {
            return None;
        }
        let m = extra / 2;

        let mut bits = vec![false; n];

        for &j in ids {
            if bits[j] || p.objective()[j] != 0. || p.var_bounds().upper()[j] != 1. {
                return None;
            }
            bits[j] = true;
        }

        let mut losses = Vec::new();

        let mut slacks = vec![false; n];

        let mut job = vec![None; n];
        let mut jobs = 0;
        let mut limits = Vec::new();

        for r in 0..p.num_rows() {
            let (cols, vs) = p.constraints().row(r);
            let lo = p.row_bounds().lower()[r];
            let hi = p.row_bounds().upper()[r];

            if cols.is_empty() {
                continue;
            }

            if cols.iter().all(|&j| bits[j as usize]) {
                if vs.iter().any(|&v| v != 1.) {
                    continue;
                }

                if lo == 1. && hi == 1. {
                    for &j in cols {
                        if job[j as usize].replace(jobs).is_some() {
                            return None;
                        }
                    }

                    jobs += 1;
                } else if (0.0..=20.).contains(&hi) {
                    limits.push((r, hi.floor() as usize));
                }
            } else if lo == 0. && hi == 0. {
                let mut pair = [None; 2];
                let mut unit = None;

                for (&j, &a) in cols.iter().zip(vs) {
                    let j = j as usize;

                    if bits[j] {
                        continue;
                    }

                    if slacks[j]
                        || a == 0.
                        || unit.replace(a.abs()).is_some_and(|s| s != a.abs())
                        || p.objective()[j] != 1.
                        || pair[usize::from(a < 0.)].replace(j).is_some()
                    {
                        return None;
                    }
                    slacks[j] = true;
                }

                losses.push((r, [pair[0]?, pair[1]?], unit?));
            }
        }

        if losses.len() != m || !(2..=20).contains(&jobs) || jobs * m != ids.len() {
            return None;
        }
        let mut columns = vec![0.; n * m];

        for (i, &(r, _, unit)) in losses.iter().enumerate() {
            let (cols, vs) = p.constraints().row(r);

            for (&j, &a) in cols.iter().zip(vs) {
                if bits[j as usize] {
                    columns[j as usize * m + i] = quotient(a, unit)?;
                }
            }
        }

        // A nonzero placement contributes its entire weight minus
        // one share to its own bin. Its magnitude is the sum of all
        // other shares, hence larger than any of them for m >= 3.
        // Use one placement to orient whole rows. Only the pricing
        // model changes signs. Reconstruction uses the original rows.
        let first = columns
            .chunks_exact(m)
            .find(|c| c.iter().all(|&a| a != 0.))?;

        let own = (0..m).max_by(|&a, &b| first[a].abs().total_cmp(&first[b].abs()))?;
        let mut reverse = 0u16;

        for (i, &v) in first.iter().enumerate() {
            if (v < 0.) != (i == own) {
                reverse |= 1 << i;
            }
        }

        let mut owner = vec![None; n];

        for &j in ids {
            for (i, a) in columns[j * m..][..m].iter_mut().enumerate() {
                if reverse & (1 << i) != 0 {
                    *a = -*a;
                }
                if *a < 0. && owner[j].replace(i).is_some() {
                    return None;
                }
            }
        }

        let (d, parts) = shares(&columns, m, &owner)?;
        let mut bins: Vec<_> = parts
            .into_iter()
            .zip(losses)
            .map(|(part, (row, slack, unit))| Bin {
                part,
                row,
                slack,
                unit,
                capacity: jobs,
                columns: vec![usize::MAX; jobs],
                weight: vec![0; jobs],
            })
            .collect();

        // A zero-weight placement has no coefficient. A capacity row
        // or the last missing destination can still identify it.
        for &(r, _) in &limits {
            let cols = p.constraints().row(r).0;
            let Some(i) = cols.iter().find_map(|&j| owner[j as usize]) else {
                continue;
            };

            if cols.len() == jobs
                && cols
                    .iter()
                    .all(|&j| owner[j as usize].is_none_or(|k| k == i))
            {
                for &j in cols {
                    owner[j as usize] = Some(i);
                }
            }
        }

        for &j in ids {
            if let Some(i) = owner[j] {
                let target = &mut bins[i].columns[job[j]?];

                if *target != usize::MAX {
                    return None;
                }

                *target = j;
            }
        }

        for &j in ids {
            if owner[j].is_none() {
                let k = job[j]?;
                let i = bins.iter().position(|b| b.columns[k] == usize::MAX)?;
                bins[i].columns[k] = j;
                owner[j] = Some(i);
            }
        }

        for (r, limit) in limits {
            let cols = p.constraints().row(r).0;
            let i = owner[cols[0] as usize]?;

            if cols.len() == jobs && cols.iter().all(|&j| owner[j as usize] == Some(i)) {
                bins[i].capacity = bins[i].capacity.min(limit);
            }
        }

        let weights: Vec<_> = ids
            .iter()
            .map(|&j| {
                let i = owner[j].unwrap();
                -columns[j * m + i] * d as f64 / (d - bins[i].part) as f64
            })
            .collect();
        let unit = denominator(&weights)?;
        let scale = (unit * d) as f64;
        let mut error = 0.;

        // The fit is only a proposal. Charge every coefficient's
        // absolute discrepancy, including unselected placements.
        for (&j, w) in ids.iter().zip(weights) {
            let i = owner[j]?;
            let weight = (w * unit as f64).round() as usize;

            if weight > 512 {
                return None;
            }
            bins[i].weight[job[j]?] = weight;

            for (g, b) in bins.iter().enumerate() {
                let want = weight as f64 * (b.part as f64 - if g == i { d as f64 } else { 0. });
                let delta = columns[j * m + g].mul_add(scale, -want).abs().next_up();
                error = (error + delta).next_up();
            }
        }
        if !error.is_finite() || error >= 0.25 {
            return None;
        }

        Some(Model {
            jobs,
            bins,
            scale,
            error,
            denominator: d,
        })
    }
}
