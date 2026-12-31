//! Search alternatives with at most one positive coefficient per row.
//! Each move is a necessary increase for every solution of that arm.
//! A completed search bounds all assignments from below, even when
//! rounding makes a move too small to satisfy the original inequality.

use super::{
    AXES, Extent, GROUPS, Group, Incumbent, LIMIT, Problem, WIDTH, point, product, quotient, sum,
};

struct Search {
    cost: f64,
    best: [f64; AXES],
    budget: usize,
    differences: bool,
    touch: [u128; AXES],
    // Only the assigned mask makes an entry live. Returning to the
    // parent drops the new choice without copying or clearing it.
    selected: [u8; GROUPS],
}

fn increase(m: &Extent, g: &Group, k: usize, mut lo: [f64; WIDTH]) -> Option<[f64; WIDTH]> {
    for f in &m.faces[m.arms[k].faces.clone()] {
        if let Some((i, j)) = f.difference {
            let (i, j) = (i as usize, j as usize);
            lo[i] = lo[i].max(sum(lo[j], f.rhs).0);

            if lo[i] > m.axes[g.axes[i]].hi {
                return None;
            }

            continue;
        }

        let mut rhs = f.rhs;
        let mut positive = None;

        for (i, &a) in f.a.iter().enumerate() {
            if a > 0. {
                positive = Some((i, a));
            } else {
                rhs = sum(rhs, -product(a, lo[i]).1).0;
            }
        }
        if let Some((i, a)) = positive {
            // Cap growth along cycles. A clipped lower bound can only
            // weaken the search, and keeps subsequent products finite.
            lo[i] = lo[i].max(quotient(rhs, a).0.min(LIMIT * LIMIT));

            if lo[i] > m.axes[g.axes[i]].hi {
                return None;
            }
        } else if rhs > 0. {
            return None;
        }
    }
    Some(lo)
}

impl Search {
    // Close the fixed choices before considering another split. A
    // change on pass n of a difference system implies a positive cycle.
    // Without one, removing cycles can only increase a path's rounded
    // lower bound and n-1 passes already cover all simple paths.
    // The parent is stable, so only the new arm needs to run first.
    fn propagate(
        &mut self,
        m: &Extent,
        x: &mut [f64; AXES],
        assigned: u128,
        mut work: u128,
    ) -> bool {
        let limit = if self.differences { m.axes.len() } else { 48 };

        for _ in 0..limit {
            let mut changed = 0u128;

            while work != 0 {
                let t = work.trailing_zeros() as usize;
                work &= work - 1;
                let g = &m.groups[t];
                let lo = g.axes.map(|j| x[j]);
                let k = g.arms.start + self.selected[t] as usize;
                let Some(next) = increase(m, g, k, lo) else {
                    return false;
                };

                if next != lo {
                    for (&j, &value) in g.axes[..g.support.count_ones() as usize].iter().zip(&next)
                    {
                        if x[j] != value {
                            x[j] = value;
                            changed |= self.touch[j];
                        }
                    }
                }
            }
            work = changed & assigned;

            if work == 0 {
                return true;
            }
        }

        // Other affine recurrences can converge more slowly. Leave
        // their status undecided when this search runs out of work.
        if !self.differences {
            self.budget = 0;
        }
        false
    }

    fn visit(
        &mut self,
        m: &Extent,
        x: &mut [f64; AXES],
        assigned: u128,
        pending: u128,
        stop: &mut impl FnMut() -> bool,
    ) {
        if assigned.count_ones() > 64 || self.budget == 0 || stop() {
            self.budget = 0;
            return;
        }
        self.budget -= 1;

        if !self.propagate(m, x, assigned, pending) {
            return;
        }
        let mut peak = m.peak.lo;
        let mut cost = 0.;

        for (j, v) in m.axes.iter().enumerate() {
            cost = sum(cost, product(v.cost, x[j]).0).0;

            if v.tail.is_finite() {
                peak = peak.max(sum(x[j], v.tail).0);
            }
        }
        cost = sum(cost, product(m.peak.cost, peak).0).0;

        if cost >= self.cost {
            return;
        }

        // Resolve forced alternatives first. Otherwise favor groups
        // where even the two cheapest moves are expensive together.
        let mut split = None;
        let mut best = (true, f64::INFINITY);

        'groups: for (t, g) in m.groups.iter().enumerate() {
            if assigned & (1 << t) != 0 {
                continue;
            }

            let lo = g.axes.map(|j| x[j]);
            let mut active = 0u32;
            let mut first = 0;
            let mut gain = f64::INFINITY;
            let mut second = f64::INFINITY;

            for k in g.arms.clone() {
                let Some(next) = increase(m, g, k, lo) else {
                    continue;
                };

                if next == lo {
                    continue 'groups;
                }

                // The selected coordinates are distinct. Charge each
                // necessary increase once, then add any increase of T.
                let mut price = cost;
                let mut finish = peak;

                for i in 0..g.support.count_ones() as usize {
                    let v = m.axes[g.axes[i]];

                    if next[i] > lo[i] {
                        if v.tail.is_finite() {
                            finish = finish.max(sum(next[i], v.tail).0);
                        }

                        price = sum(price, product(v.cost, sum(next[i], -lo[i]).0).0).0;
                    }
                }
                if finish > peak {
                    price = sum(price, product(m.peak.cost, sum(finish, -peak).0).0).0;
                }
                if price >= self.cost {
                    continue;
                }

                active |= 1 << (k - g.arms.start);

                if price < gain {
                    second = gain;
                    gain = price;
                    first = k - g.arms.start;
                } else {
                    second = second.min(price);
                }
            }
            if active == 0 {
                return;
            }
            let score = if active.is_power_of_two() {
                (false, -gain)
            } else {
                (true, -(gain + second))
            };

            if score < best {
                split = Some((t, active, first));
                best = score;
            }
        }

        let Some((t, mut active, first)) = split else {
            self.cost = cost;
            self.best = *x;
            return;
        };

        // Try the cheapest move first. The child propagates that arm
        // together with all earlier choices before the next decision.
        let mut choice = first;

        while active != 0 && self.budget > 0 {
            active &= !(1 << choice);
            let mut next = *x;
            self.selected[t] = choice as u8;
            self.visit(m, &mut next, assigned | (1 << t), 1 << t, stop);
            choice = active.trailing_zeros() as usize;
        }
    }
}

pub(super) fn find(
    m: &Extent,
    p: &Problem,
    ids: &[usize],
    mut stop: impl FnMut() -> bool,
) -> Option<(Incumbent, f64)> {
    if m.faces
        .iter()
        .any(|f| f.a.iter().filter(|&&a| a > 0.).count() > 1)
    {
        return None;
    }

    let mut x = [0.; AXES];

    for (j, v) in m.axes.iter().enumerate() {
        x[j] = v.lo;
    }

    // When the peak dominates the total individual prices, fixing its
    // value can sharply restrict many coordinates at once. Switch to
    // that search earlier. Otherwise let propagation spend up to three
    // quarters of the common budget on difference choices.
    let differences = m.faces.iter().all(|f| f.difference.is_some());
    let mut search = Search {
        touch: m.incident(),
        cost: f64::INFINITY,
        best: x,
        budget: if differences && m.peak.cost < m.axes.iter().map(|a| a.cost).sum::<f64>() {
            3 * super::VISITS / 4
        } else {
            super::VISITS / 4
        },
        differences,
        selected: [0; GROUPS],
    };
    search.visit(m, &mut x, 0, 0, &mut stop);

    // When the search runs out of work, let the grid try its own order.
    if search.budget == 0 || !search.cost.is_finite() {
        return None;
    }

    Some((point(m, p, ids, |j| search.best[j])?, search.cost))
}
