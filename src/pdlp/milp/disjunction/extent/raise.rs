//! A primal search for alternatives with at most one positive coefficient
//! per inequality. From a lower corner any deficient row tells us which
//! coordinate has to increase. Jumps can miss through rounding or a work
//! limit. Only the separate interval proof is allowed to exclude solutions.

use super::{AXES, Extent, GROUPS, Group, Incumbent, Problem, WIDTH, point};

struct Search {
    cost: f64,
    best: [f64; AXES],
    budget: usize,
    // Revisiting a group must enforce the previously selected alternative.
    selected: [u8; GROUPS],
}

fn increase(m: &Extent, g: &Group, k: usize, mut lo: [f64; WIDTH]) -> Option<[f64; WIDTH]> {
    for f in &m.faces[m.arms[k].faces.clone()] {
        if let Some((i, j)) = f.difference {
            let (i, j) = (i as usize, j as usize);
            lo[i] = lo[i].max(lo[j] + f.rhs);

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
                rhs -= a * lo[i];
            }
        }
        if let Some((i, a)) = positive {
            lo[i] = lo[i].max(rhs / a);

            if lo[i] > m.axes[g.axes[i]].hi || !lo[i].is_finite() {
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
            cost += v.cost * x[j];
            peak = peak.max(x[j] + v.tail);
        }
        cost += m.peak.cost * peak;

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

                active |= 1 << (k - g.arms.start);
                let mut price = cost;
                let mut finish = peak;

                for i in 0..g.support.count_ones() as usize {
                    let v = m.axes[g.axes[i]];
                    finish = finish.max(next[i] + v.tail);
                    price += v.cost * (next[i] - lo[i]);
                }
                gain = gain.min(price + (finish - peak) * m.peak.cost);
            }
            if active == 0 || gain >= self.cost {
                return;
            }
            let score = (active.count_ones(), -gain);

            if score < best {
                split = Some((t, active));
                best = score;
            }
        }

        let Some((t, mut active)) = split else {
            self.cost = cost;
            self.best = *x;
            return;
        };

        let g = &m.groups[t];
        let saved = self.selected[t];
        let lo = g.axes.map(|j| x[j]);

        while active != 0 && self.budget > 0 {
            let choice = active.trailing_zeros() as usize;
            active &= active - 1;
            let Some(raised) = increase(m, g, g.arms.start + choice, lo) else {
                continue;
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
        }
    }
}

pub(super) fn find(
    m: &Extent,
    p: &Problem,
    ids: &[usize],
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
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

    point(m, p, ids, |j| search.best[j])
}
