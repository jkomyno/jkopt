//! Quadratic shipping with binary opening costs. At fixed open sites,
//! minimize sum(q_ij * x_ij^2) subject to unit demand for each j.
//! Cauchy-Schwarz gives 1 / sum_open(1/q_ij), attained by shipping
//! proportional to 1/q_ij. Extra restrictions can only raise this bound.

use super::{Problem, Sense};

struct Arc {
    flow: usize,
    cost: usize,
    scale: usize,
    perspective: bool,
    weight: f64,
}

pub(super) struct Network {
    fixed: Vec<f64>,
    arcs: Vec<Arc>, // site-major
    demands: usize,
}

// Match either 2h = 1 or 2h = y with a binary y, x <= y,
// and (a(h+t), +/-a(h-t), x) in Q. Then t >= x²/(2a²) when open.
pub(super) fn detect(p: &Problem, ints: &[usize]) -> Option<Network> {
    let n = ints.len();
    let m = p.cones().len();

    if p.sense() != Sense::Minimize
        || !(2..=64).contains(&n)
        || !m.is_multiple_of(n)
        || m > 65536
        || p.cones()[0].offset().len() != 3
    {
        return None;
    }
    let size = p.num_vars();
    let mut site = vec![None; size];

    let mut capped = vec![false; size];

    let mut used = vec![false; size];
    let mut fixed = Vec::new();

    for (i, &j) in ints.iter().enumerate() {
        if site[j].replace(i).is_some() || p.var_bounds().lower()[j] < 0. || p.objective()[j] < 0. {
            return None;
        }
        capped[j] = p.var_bounds().upper()[j] <= 1.;
        used[j] = true;
        fixed.push(p.objective()[j]);
    }

    let mut links = vec![None; size];

    let mut scale = vec![None; size];

    let mut demand = vec![None; size];
    let mut count = 0;

    for r in 0..p.num_rows() {
        let (cols, vals) = p.constraints().row(r);
        let hi = p.row_bounds().upper()[r];
        let eq = hi == p.row_bounds().lower()[r];

        if hi == 1. {
            match (cols, vals) {
                ([j], [1.]) => capped[*j as usize] = true,
                ([j], [2.]) if eq => scale[*j as usize] = Some(None),
                _ if eq && cols.len() == n && vals.iter().all(|&a| a == 1.) => {
                    for &j in cols {
                        if demand[j as usize].replace(count).is_some() {
                            return None;
                        }
                    }

                    count += 1;
                }
                _ => {}
            }
        } else if hi == 0.
            && let ([j, k], [a, b]) = (cols, vals)
        {
            let (j, k, a, b) = if *a < 0. {
                (*j as usize, *k as usize, *a, *b)
            } else {
                (*k as usize, *j as usize, *b, *a)
            };

            if a == -1.
                && let Some(i) = site[j]
            {
                if b == 1. {
                    links[k] = Some(i);
                } else if eq && b == 2. {
                    scale[k] = Some(Some(i));
                }
            }
        }
    }

    if count != m / n || ints.iter().any(|&j| !capped[j]) {
        return None;
    }

    let mut arcs: Vec<Option<Arc>> = (0..m).map(|_| None).collect();

    for cone in p.cones() {
        let (j, k, flow, factor) = super::rotated(p, cone)?;
        let i = links[flow]?;
        let (h, t) = if scale[j].is_some() { (j, k) } else { (k, j) };
        let gate = scale[h]?;

        if gate.is_some_and(|s| s != i)
            || p.var_bounds().lower()[flow] < 0.
            || p.objective()[flow] != 0.
            || p.objective()[h] != 0.
            || p.objective()[t] <= 0.
        {
            return None;
        }
        for j in [flow, h, t] {
            if std::mem::replace(&mut used[j], true) {
                return None;
            }
        }
        let weight = ((0.5 * factor * factor).next_up() / p.objective()[t]).next_up();

        if !(1e-40..=1e40).contains(&weight) {
            return None;
        }
        arcs[i * count + demand[flow]?] = Some(Arc {
            flow,
            cost: t,
            scale: h,
            perspective: gate.is_some(),
            weight,
        });
    }

    if p.objective()
        .iter()
        .enumerate()
        .any(|(j, &c)| c != 0. && !used[j])
    {
        return None;
    }

    Some(Network {
        fixed,
        arcs: arcs.into_iter().collect::<Option<_>>()?,
        demands: count,
    })
}

struct Node {
    y: Vec<f64>,
    free: u64,
    bound: f64,
}

pub(super) struct Search {
    pub point: Vec<f64>,
    pub bound: f64,
    pub nodes: u64,
}

impl Network {
    fn sites(&self) -> impl Iterator<Item = &[Arc]> {
        self.arcs.chunks_exact(self.demands)
    }

    fn totals(&self, y: &[f64]) -> Vec<f64> {
        let mut s = vec![0.; self.demands];

        for (row, &v) in self.sites().zip(y) {
            for (a, total) in row.iter().zip(&mut s) {
                *total += v * a.weight;
            }
        }

        s
    }

    // Coordinate Newton steps only propose a tangent. Bound validity is
    // independent of convergence, including when a step clips to a box face.
    fn relax(&self, node: &mut Node) -> (f64, Vec<f64>) {
        let mut s = self.totals(&node.y);

        for _ in 0..6 {
            for (i, row) in self.sites().enumerate() {
                if node.free & (1 << i) == 0 {
                    continue;
                }
                let mut slope = self.fixed[i];
                let mut curve = 0.;

                for (a, &t) in row.iter().zip(&s) {
                    if t <= 0. {
                        slope = -1.;
                        curve = 1.;
                        break;
                    }
                    let q = a.weight / t;
                    slope -= q / t;
                    curve += 2. * q * q / t;
                }

                let y = &mut node.y[i];
                let new = (*y - slope / curve).clamp(0., 1.);

                for (a, t) in row.iter().zip(&mut s) {
                    *t += (new - *y) * a.weight;
                }

                *y = new;
            }
        }

        // 1/s >= 2z - s z² for any z. Minimize this affine lower
        // bound independently over each unfixed opening variable.
        let mut lb = 0_f64;

        for t in &mut s {
            let z = if *t > 0. { t.recip() } else { 0. };
            lb = (lb + 2. * z).next_down();
            *t = (z * z).next_up();
        }

        let mut prices = Vec::new();

        for (i, row) in self.sites().enumerate() {
            let mut price = self.fixed[i];

            for (a, &zz) in row.iter().zip(&s) {
                price = (-a.weight).mul_add(zz, price).next_down();
            }
            if node.free & (1 << i) != 0 {
                lb = (lb + price.min(0.)).next_down();
            } else if node.y[i] == 1. {
                lb = (lb + price).next_down();
            }

            prices.push(price);
        }
        node.bound = node.bound.max(lb);
        (lb, prices)
    }

    pub(super) fn solve(
        &self,
        p: &Problem,
        ints: &[usize],
        limit: u64,
        stop: impl Fn() -> bool,
    ) -> Option<Search> {
        let n = ints.len();
        let mut stack = vec![Node {
            y: vec![0.5; n],
            free: u64::MAX >> (64 - n),
            bound: 0.,
        }];

        let mut open = vec![1.; n];
        let mut best = self.fixed.iter().sum::<f64>()
            + self.totals(&open).iter().map(|t| t.recip()).sum::<f64>();

        let mut lower = f64::INFINITY;
        let mut nodes = 0;

        while nodes < limit && !stop() {
            let Some(mut node) = stack.pop() else { break };
            nodes += 1;
            let (lb, price) = self.relax(&mut node);

            if !lb.is_finite() {
                return None;
            }

            if node.bound >= best {
                lower = lower.min(node.bound);
                continue;
            }

            let y: Vec<_> = node.y.iter().map(|v| v.round()).collect();
            let mut value = self.fixed.iter().zip(&y).map(|(f, v)| f * v).sum::<f64>();

            for t in self.totals(&y) {
                value += t.recip();
            }
            if value < best {
                best = value;
                open = y;
            }
            // Discard a side only if its conditional lower bound already
            // exceeds the incumbent. Keep the minimum of all terminal bounds.
            if node.free == 0 || node.bound >= best - 1e-11 * best.abs().max(1.) {
                if node.y.contains(&1.) || node.free != 0 {
                    lower = lower.min(node.bound);
                }

                continue;
            }

            let mut split = None;
            let mut score = -1.;

            for (i, &cost) in price.iter().enumerate() {
                let bit = 1 << i;

                if node.free & bit == 0 {
                    continue;
                }

                let forced = (lb + cost.abs()).next_down();

                if forced >= best {
                    lower = lower.min(forced);
                    node.free &= !bit;
                    node.y[i] = if cost < 0. { 1. } else { 0. };
                    continue;
                }
                let priority = node.y[i] * (1. - node.y[i]);

                if priority > score {
                    score = priority;
                    split = Some(i);
                }
            }
            let Some(i) = split else {
                stack.push(node);
                continue;
            };
            node.free &= !(1 << i);
            let first = node.y[i].round();
            node.y[i] = 1. - first;
            let mut other = Node {
                y: node.y.clone(),
                free: node.free,
                bound: node.bound,
            };
            other.y[i] = first;
            stack.push(node);
            stack.push(other);
        }
        if !best.is_finite() || nodes == 0 {
            return None;
        }

        for node in stack {
            lower = lower.min(node.bound);
        }

        let mut point = vec![0.; p.num_vars()];
        let totals = self.totals(&open);

        for ((row, &j), v) in self.sites().zip(ints).zip(open) {
            point[j] = v;

            for (arc, &t) in row.iter().zip(&totals) {
                let x = v * arc.weight / t;
                point[arc.flow] = x;
                point[arc.scale] = if arc.perspective { 0.5 * v } else { 0.5 };
                point[arc.cost] = x * x / (arc.weight * p.objective()[arc.cost]);
            }
        }
        Some(Search {
            point,
            bound: (lower + p.offset()).next_down(),
            nodes,
        })
    }
}
