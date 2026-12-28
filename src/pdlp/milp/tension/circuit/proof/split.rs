//! Branch on the signed length of a circuit. Each chord supplies a
//! disjunction, including chords eliminated from the LP. An eliminated
//! chord of width w changes an allowed multiple of P to an interval
//! of width w ending at that multiple.

use super::{LIMIT, MAX, Model, Point, Row, project::Projection};

pub(super) struct Circuit {
    pub(super) row: Row,
    pub(super) lag: i32,
    price: f64,
    gains: [f64; 2],
    counts: [u32; 2],
}

pub(super) struct Choice {
    pub(super) index: usize,
    pub(super) fraction: f64,
    lo: i32,
    hi: i32,
}

impl Choice {
    pub(super) fn branch(&self, splits: &[Circuit], high: bool) -> Row {
        let mut r = splits[self.index].row;

        if high {
            r.rhs = self.hi;
        } else {
            r.rhs = -self.lo;

            for t in &mut r.terms[..r.len as usize] {
                t.coeff = -t.coeff;
            }
        }
        r
    }

    pub(super) fn record(&self, splits: &mut [Circuit], high: bool, gain: f64, closed: bool) {
        let c = &mut splits[self.index];
        let k = usize::from(high);
        let distance = if high {
            1. - self.fraction
        } else {
            self.fraction
        };

        // A cutoff truncates the observation. A small residual gap
        // should not teach us that an expensive split was cheap.
        if !closed || gain >= c.price * distance {
            c.gains[k] += gain.max(0.) / distance.max(0.03);
            c.counts[k] += 1;
        }
    }
}

pub(super) fn choose(splits: &[Circuit], period: i32, x: &Point) -> Option<Choice> {
    let mut best = None;
    let mut score = -1.;

    for (index, c) in splits.iter().enumerate() {
        let rhs = c.row.rhs;
        let q = (c.row.activity(x) - f64::from(rhs)) / f64::from(period);

        if !q.is_finite() || q.abs() > 1e6 {
            return None;
        }

        let gap = 1. - f64::from(c.lag) / f64::from(period);
        let distance = q - q.floor();

        if distance < 1e-6 || distance > gap - 1e-6 {
            continue;
        }
        let fraction = distance / gap;
        let estimate = |k: usize| (c.price + c.gains[k]) / (1. + f64::from(c.counts[k]));
        let merit = (fraction * estimate(0)) * ((1. - fraction) * estimate(1));

        if merit > score {
            score = merit;
            let lo = rhs + q.floor() as i32 * period;
            best = Some(Choice {
                index,
                fraction,
                lo,
                hi: lo + period - c.lag,
            });
        }
    }

    best
}

pub(super) fn circuits(model: &Model, projection: &Projection) -> Vec<Circuit> {
    let n = model.edges.len();
    let mut seen = [false; LIMIT];

    let mut paths = vec![[0_i8; MAX]; model.n];
    seen[0] = true;

    for _ in 1..model.n {
        for (i, e) in model.edges.iter().enumerate() {
            if projection.tree[i] && seen[e.a] != seen[e.b] {
                let (u, v, s) = if seen[e.a] {
                    (e.a, e.b, 1)
                } else {
                    (e.b, e.a, -1)
                };
                paths[v] = paths[u];
                paths[v][i] = s;
                seen[v] = true;
            }
        }
    }

    let peak = model.edges.iter().map(|e| e.price).max().unwrap_or(0);
    let floor = (peak / 40).max(1);
    let mut out = Vec::with_capacity(n);

    'chord: for (i, e) in model.edges.iter().enumerate() {
        if projection.tree[i] || !seen[e.a] || !seen[e.b] {
            continue;
        }

        let mut row = Row::new(0);
        let mut cost = 0.;
        let mut lag = 0;

        for (j, edge) in model.edges.iter().enumerate() {
            let sign = i32::from(paths[e.a][j] - paths[e.b][j]) + i32::from(i == j);

            if sign == 0 {
                continue;
            }
            row.rhs -= sign * edge.origin;

            if let Some(k) = projection.index[j] {
                if row.push(k, sign).is_none() {
                    continue 'chord;
                }

                cost += f64::from(edge.width + 1) / f64::from(edge.price + floor);
            } else {
                debug_assert_eq!((i, sign), (j, 1));
                lag = edge.width;
            }
        }

        if let Some(row) = row.finish() {
            let price = 0.25 * f64::from(model.period - lag) * f64::from(model.period) / cost;
            out.push(Circuit {
                row,
                lag,
                price,
                gains: [0.; 2],
                counts: [0; 2],
            });
        }
    }

    out
}
