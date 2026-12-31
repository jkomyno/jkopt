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
    // Revisit a selected arm when one of its inputs changes.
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
    fn visit(&mut self, m: &Extent, x: &[f64; AXES], depth: usize, stop: &impl Fn() -> bool) {
        if depth > 48 || self.budget == 0 || stop() {
            self.budget = 0;
            return;
        }
        self.budget -= 1;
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

        // Resolve forced alternatives first. Break ties in favor of
        // the group whose cheapest move raises the price most.
        let mut split = None;
        let mut best = (u32::MAX, f64::INFINITY);

        'groups: for (t, g) in m.groups.iter().enumerate() {
            let lo = g.axes.map(|j| x[j]);
            let mut active = 0u32;
            let mut first = 0;
            let mut gain = f64::INFINITY;
            let fixed = self.selected[t] as usize;
            let arms = if fixed < g.arms.len() {
                let k = g.arms.start + fixed;
                k..k + 1
            } else {
                g.arms.clone()
            };

            for k in arms {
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
                    gain = price;
                    first = k - g.arms.start;
                }
            }
            if active == 0 {
                return;
            }
            let score = (active.count_ones(), -gain);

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

        let g = &m.groups[t];
        let saved = self.selected[t];
        let lo = g.axes.map(|j| x[j]);

        // Try the cheapest move first. This only changes search order.
        let mut choice = first;
        while active != 0 && self.budget > 0 {
            active &= !(1 << choice);
            let Some(raised) = increase(m, g, g.arms.start + choice, lo) else {
                self.budget = 0;
                return;
            };

            let mut next = *x;

            for (&j, &value) in g.axes[..g.support.count_ones() as usize]
                .iter()
                .zip(&raised)
            {
                next[j] = value;
            }

            self.selected[t] = choice as u8;
            self.visit(m, &next, depth + 1, stop);
            self.selected[t] = saved;
            choice = active.trailing_zeros() as usize;
        }
    }
}

pub(super) fn find(
    m: &Extent,
    p: &Problem,
    ids: &[usize],
    stop: &impl Fn() -> bool,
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
    let mut search = Search {
        cost: f64::INFINITY,
        best: x,
        budget: 1024,
        selected: [u8::MAX; GROUPS],
    };
    search.visit(m, &x, 0, stop);

    // When the search runs out of work, let the grid try its own order.
    if search.budget == 0 || !search.cost.is_finite() {
        return None;
    }

    Some((point(m, p, ids, |j| search.best[j])?, search.cost))
}
