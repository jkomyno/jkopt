//! Bound a shared peak by projecting one-of-many choices onto two loads.
//! Each job that cannot avoid both loads must contribute to at least one.
//! Charge the larger load of each placement, then minimize over placements.

use super::Problem;

fn split(left: usize, right: usize, shared: &[usize]) -> usize {
    let total: usize = shared.iter().sum();
    let average = (left + right + total).div_ceil(2);
    let lower = average.max(left).max(right);

    if lower != average || total > 4096 {
        return lower;
    }

    // Subset sums for the left load. The complement goes to the right.
    let mut sums = vec![false; total + 1];
    sums[0] = true;
    let mut end = 0;

    for &w in shared {
        for j in (0..=end).rev() {
            sums[j + w] |= sums[j];
        }
        end += w;
    }

    sums.iter()
        .enumerate()
        .filter(|&(_, &ok)| ok)
        .map(|(i, _)| (left + i).max(right + total - i))
        .min()
        .unwrap()
}

fn pair(
    groups: &[Vec<usize>],
    a: &[usize],
    b: &[usize],
    mut left: usize,
    mut right: usize,
) -> usize {
    let mut shared = Vec::new();

    for group in groups {
        let mut weight = usize::MAX;
        let (mut mandatory_left, mut mandatory_right) = (true, true);

        for &j in group {
            mandatory_left &= a[j] != 0;
            mandatory_right &= b[j] != 0;
            weight = weight.min(a[j].max(b[j]));
        }

        if mandatory_left {
            left += group.iter().map(|&j| a[j]).min().unwrap();
        }

        if mandatory_right {
            right += group.iter().map(|&j| b[j]).min().unwrap();
        }

        if !mandatory_left && !mandatory_right && weight > 0 {
            shared.push(weight);
        }
    }

    split(left, right, &shared)
}

pub(super) fn bound(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<f64> {
    let n = p.num_vars();
    let vars = p.var_bounds();

    if n > 1024
        || p.num_rows() > 128
        || p.offset() != 0.
        || p.sense() != crate::Sense::Minimize
        || stop()
    {
        return None;
    }

    let mut prices = (0..n)
        .filter(|&j| p.objective()[j] != 0. && (vars.lower()[j] != 0. || vars.upper()[j] != 0.));
    let h = prices.next()?;

    if prices.next().is_some() || p.objective()[h] != 1. || vars.lower().iter().any(|&v| v < 0.) {
        return None;
    }

    let mut available = vec![false; n];

    for &j in ids {
        available[j] = j != h;
    }

    let mut groups = Vec::new();
    let mut loads = Vec::new();
    let bounds = p.row_bounds();

    for i in 0..p.num_rows() {
        let (cols, vs) = p.constraints().row(i);

        if bounds.lower()[i] == 1.
            && bounds.upper()[i] == 1.
            && !cols.is_empty()
            && vs.iter().all(|&x| x == 1.)
            && cols.iter().all(|&j| available[j as usize])
        {
            let group: Vec<_> = cols.iter().map(|&j| j as usize).collect();

            for &j in &group {
                available[j] = false;
            }
            groups.push(group);
        } else if (-65535. ..=0.).contains(&bounds.upper()[i])
            && bounds.upper()[i].fract() == 0.
            && cols
                .iter()
                .zip(vs)
                .any(|(&j, &x)| j as usize == h && x == -1.)
        {
            let mut load = vec![0; n];

            for (&j, &x) in cols.iter().zip(vs) {
                if j as usize != h {
                    if !(0. ..=65535.).contains(&x) || x.fract() != 0. {
                        return None;
                    }
                    load[j as usize] = x as usize;
                }
            }
            // Presolve moves the contribution of fixed placements to the RHS.
            loads.push((load, (-bounds.upper()[i]) as usize));
        }
    }

    if groups.is_empty() || groups.len() > 64 || loads.len() > 64 {
        return None;
    }

    let mut best = 0;

    for (i, a) in loads.iter().enumerate() {
        for b in &loads[..i] {
            if stop() {
                return None;
            }

            best = best.max(pair(&groups, &a.0, &b.0, a.1, b.1));
        }
    }
    (best > 0).then_some(best as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fixed_loads_and_integer_choices_are_both_required() {
        use crate::{Bounds, Csr};
        let p = Problem::minimize(
            vec![0., 0., 1.],
            Csr::from_triplets(
                3,
                3,
                [
                    (0, 0, 1.),
                    (0, 1, 1.),
                    (1, 0, 4.),
                    (1, 2, -1.),
                    (2, 1, 4.),
                    (2, 2, -1.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![1., f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![1., -2., -2.],
            )
            .unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        assert_eq!(bound(&p, &[0, 1], || false), Some(6.));
        assert_eq!(bound(&p, &[], || false), None);
        assert_eq!(bound(&p, &[0, 1], || true), None);
    }

    #[test]
    fn pair_bounds_respect_every_placement_including_joint_or_optional_loads() {
        let groups = vec![vec![0, 1], vec![2, 3], vec![4, 5]];

        for code in 0..4096 {
            let a: Vec<_> = (0..6)
                .map(|i| if code & (1 << i) != 0 { 3 + i / 2 } else { 0 })
                .collect();

            let b: Vec<_> = (0..6)
                .map(|i| if code & (64 << i) != 0 { 3 + i / 2 } else { 0 })
                .collect();

            let optimum = (0..8)
                .map(|mask| {
                    let mut x = 0;
                    let mut y = 0;

                    for i in 0..3 {
                        let j = 2 * i + ((mask >> i) & 1);
                        x += a[j];
                        y += b[j];
                    }
                    x.max(y)
                })
                .min()
                .unwrap();
            assert!(pair(&groups, &a, &b, 0, 0) <= optimum);
        }

        assert_eq!(split(0, 0, &[3, 3, 3]), 6);
    }
}
