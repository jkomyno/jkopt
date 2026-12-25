//! Lower bounds on sums of sparse ratios over binary variables. Enumerate
//! only local configurations. Reassign linear costs between local tables
//! and one cardinality constraint to tighten the decomposed minimum.

use super::{Problem, Sense, seed::equality};

struct Group {
    vars: Vec<usize>,
    denominator: Vec<f64>,
    numerator: Vec<f64>,
    constant: f64,
    base: f64,
}

struct Table {
    values: Vec<f64>,
    vars: Vec<usize>,
    prices: Vec<f64>,
}

impl Group {
    fn table(&self) -> Option<Table> {
        let mut values = Vec::with_capacity(1 << self.vars.len());

        for mask in 0..1_usize << self.vars.len() {
            let mut num = self.constant;
            let mut den = self.base;
            let mut bits = mask;

            while bits != 0 {
                let k = bits.trailing_zeros() as usize;
                num = (num + self.numerator[k]).next_down().max(0.);
                den = (den + self.denominator[k]).next_up();
                bits &= bits - 1;
            }
            if den <= 0. || !den.is_finite() || !num.is_finite() {
                return None;
            }
            values.push((num / den).next_down());
        }

        Some(Table {
            values,
            prices: vec![0.; self.vars.len()],
            vars: self.vars.clone(),
        })
    }
}

struct Partition {
    tables: Vec<Table>,
    cap: usize,
    incident: Vec<Vec<(usize, usize)>>,
    groups: Vec<Group>,
}

// t = d + a'y > 0, (s(t+u), +/-s(t-u), b*y_i) in Q implies
// c*u >= c*(b/(2s))²*y_i / t. A fixed tail gives a constant numerator.
// Ignore all other rows. Require distinct, nonnegative epigraph costs.
fn partition(p: &Problem, ints: &[usize]) -> Option<Partition> {
    let n = ints.len();

    if p.sense() != Sense::Minimize || !(2..=256).contains(&n) {
        return None;
    }
    let mut ids = vec![None; p.num_vars()];

    let mut capped = vec![false; n];

    for (i, &j) in ints.iter().enumerate() {
        if ids[j].replace(i).is_some() || p.var_bounds().lower()[j] < 0. {
            return None;
        }
        capped[i] = p.var_bounds().upper()[j] <= 1.;
    }

    let mut cap = n;
    let mut groups = Vec::new();

    let mut denominators = vec![None; p.num_vars()];

    let mut copy = vec![None; p.num_vars()];
    let mut size = 0;

    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);
        let hi = p.row_bounds().upper()[r];

        if cols.len() == n
            && cols.iter().all(|&j| ids[j as usize].is_some())
            && a.iter().all(|&v| v == 1.)
            && hi >= 1.
        {
            cap = cap.min(hi as usize);
        }
        if let ([j], [1.]) = (cols, a)
            && let Some(i) = ids[*j as usize]
            && hi <= 1.
        {
            capped[i] = true;
        }

        if equality(p, r).is_none() {
            continue;
        }

        match (cols, a) {
            ([j], [1.]) => copy[*j as usize] = Some((None, hi)),
            ([j, k], [v, w]) if hi == 0. && (*v == -1. || *w == -1.) => {
                let (i, t, value) = if *w == -1. {
                    (*j, *k, *v)
                } else {
                    (*k, *j, *w)
                };
                copy[t as usize] = Some((Some(i as usize), value));

                if value == 1. {
                    copy[i as usize] = Some((Some(t as usize), value));
                }
            }
            _ if hi > 0. && (3..=15).contains(&cols.len()) => {
                let mut g = Group {
                    vars: vec![],
                    denominator: vec![],
                    numerator: vec![],
                    constant: 0.,
                    base: hi,
                };

                let mut out = None;

                for (&j, &v) in cols.iter().zip(a) {
                    if let Some(i) = ids[j as usize] {
                        g.vars.push(i);
                        g.denominator.push(-v);
                        g.numerator.push(0.);
                    } else if v == 1. && out.is_none() {
                        out = Some(j as usize);
                    } else {
                        return None;
                    }
                }
                size += 1 << g.vars.len();

                if size > 500_000 {
                    return None;
                }

                denominators[out?] = Some(groups.len());
                groups.push(g);
            }
            _ => {}
        }
    }

    if groups.is_empty() || capped.contains(&false) {
        return None;
    }

    let mut used = vec![false; p.num_vars()];

    for c in p.cones() {
        let (j, k, t, factor) = super::rotated(p, c)?;
        let (Some(j), 1.) = copy[j]? else { return None };
        let (Some(k), 1.) = copy[k]? else { return None };
        let (den, epi) = if denominators[j].is_some() {
            (j, k)
        } else {
            (k, j)
        };

        let g = &mut groups[denominators[den]?];
        let (gate, h) = copy[t]?;

        if std::mem::replace(&mut used[epi], true) || p.objective()[epi] < 0. {
            return None;
        }

        let ratio = (h.abs() / factor).next_down().max(0.);
        let cost = ((ratio * ratio).next_down().max(0.) * p.objective()[epi])
            .next_down()
            .max(0.);

        let target = if let Some(j) = gate {
            let i = ids[j]?;
            let k = g.vars.iter().position(|&s| s == i)?;
            &mut g.numerator[k]
        } else {
            &mut g.constant
        };
        *target = (*target + cost).next_down().max(0.);
    }

    if p.objective()
        .iter()
        .enumerate()
        .any(|(j, &c)| !used[j] && c != 0. && (c < 0. || p.var_bounds().lower()[j] < 0.))
    {
        return None;
    }

    let mut incident = vec![Vec::new(); n];
    let mut tables = Vec::new();

    for (r, g) in groups.iter().enumerate() {
        for (k, &i) in g.vars.iter().enumerate() {
            incident[i].push((r, k));
        }
        tables.push(g.table()?);
    }
    Some(Partition {
        tables,
        cap,
        incident,
        groups,
    })
}

impl Table {
    fn difference(&self, k: usize) -> f64 {
        let mut off = f64::INFINITY;
        let mut on = f64::INFINITY;

        for chunk in self.values.chunks_exact(2 << k) {
            let (a, b) = chunk.split_at(1 << k);
            off = a.iter().copied().fold(off, f64::min);
            on = b.iter().copied().fold(on, f64::min);
        }
        on - off
    }

    fn shift(&mut self, k: usize, v: f64) {
        self.prices[k] += v;

        for chunk in self.values.chunks_exact_mut(2 << k) {
            for a in &mut chunk[1 << k..] {
                *a += v;
            }
        }
    }
}

fn smallest(cost: &mut [f64], cap: usize) -> f64 {
    cost.sort_unstable_by(f64::total_cmp);
    cost.iter()
        .take(cap)
        .fold(0., |s, &a| (s + a.min(0.)).next_down())
}

pub(super) fn bound(
    p: &Problem,
    ints: &[usize],
    target: f64,
    limit: u64,
    nodes: u64,
    stop: impl Fn() -> bool,
) -> Option<(f64, u64, u64)> {
    let Partition {
        mut tables,
        cap,
        incident,
        groups,
    } = partition(p, ints)?;

    let mut unary = vec![0.; ints.len()];
    let mut diffs = vec![];
    let mut others = vec![];
    let mut sweeps = 0;

    while sweeps < limit.min(128) && !stop() {
        sweeps += 1;

        for (i, edges) in incident.iter().enumerate() {
            if edges.is_empty() {
                continue;
            }

            if stop() {
                break;
            }

            others.clear();
            others.extend_from_slice(&unary);
            others[i] = 0.;
            let cutoff = (*others.select_nth_unstable_by(cap - 1, f64::total_cmp).1).min(0.);
            let global = unary[i] - cutoff;

            diffs.clear();
            diffs.extend(edges.iter().map(|&(r, k)| tables[r].difference(k)));
            let avg = (global + diffs.iter().sum::<f64>()) / (1 + edges.len()) as f64;

            for (&(r, k), &diff) in edges.iter().zip(&diffs) {
                tables[r].shift(k, avg - diff);
                unary[i] -= avg - diff;
            }
        }

        let estimate = p.offset()
            + tables
                .iter()
                .map(|t| t.values.iter().copied().fold(f64::INFINITY, f64::min))
                .sum::<f64>()
            + smallest(&mut unary.clone(), cap);

        if estimate >= target {
            break;
        }
    }
    // Rebuild using outward arithmetic. Prices cancel exactly in real
    // arithmetic. Heuristic sweep roundoff cannot improve the reported bound.

    let mut lb = p.offset();

    unary.fill(0.);

    for (term, group) in tables.iter().zip(&groups) {
        let base = group.table()?;

        for (&j, &v) in term.vars.iter().zip(&term.prices) {
            if !v.is_finite() {
                return None;
            }
            unary[j] = (unary[j] - v).next_down();
        }

        let mut best = f64::INFINITY;

        for (mut mask, mut value) in base.values.into_iter().enumerate() {
            while mask != 0 {
                value = (value + term.prices[mask.trailing_zeros() as usize]).next_down();
                mask &= mask - 1;
            }
            best = best.min(value);
        }
        lb = (lb + best).next_down();
    }
    lb = (lb + smallest(&mut unary, cap)).next_down();
    let mut search = Search {
        groups: &groups,
        target,
        lower: f64::INFINITY,
        remaining: nodes.min(limit.saturating_sub(sweeps)),
        stop: &stop,
        offset: p.offset(),
    };
    let budget = search.remaining;

    if lb < target
        && cap <= 16
        && cap < ints.len()
        && groups
            .iter()
            .all(|g| g.base.is_normal() && g.denominator.iter().all(|&d| d >= 0.))
        && search.visit(
            &mut vec![false; ints.len()],
            &(0..ints.len()).collect::<Vec<_>>(),
            cap,
        )
    {
        lb = lb.max(search.lower);
    }
    let used = budget - search.remaining;
    Some((lb, sweeps + used, used.max(1)))
}

struct Search<'a> {
    groups: &'a [Group],
    target: f64,
    lower: f64,
    remaining: u64,
    stop: &'a dyn Fn() -> bool,
    offset: f64,
}

impl Search<'_> {
    // At N/D >= q, adding items B gives at least
    // q + sum_B (n_i - q*d_i) / (D + sum_B d_i).
    // For negative terms use only d_i in the denominator increment.
    // For positive terms use every possible increment instead.
    fn visit(&mut self, open: &mut [bool], choices: &[usize], left: usize) -> bool {
        if self.remaining == 0 || (self.stop)() {
            return false;
        }
        self.remaining -= 1;
        let mut value = self.offset;

        let mut price = vec![0.; open.len()];

        for g in self.groups {
            let mut num = g.constant;
            let mut den = g.base;
            let mut low = g.base;
            let mut high = g.base;

            for (k, &i) in g.vars.iter().enumerate() {
                high = (high + g.denominator[k]).next_up();

                if open[i] {
                    num = (num + g.numerator[k]).next_down().max(0.);
                    den = (den + g.denominator[k]).next_up();
                    low = (low + g.denominator[k]).next_down();
                }
            }
            let q = (num / den).next_down().max(0.);
            value = (value + q).next_down();

            if left == 0 {
                continue;
            }

            for (k, &i) in g.vars.iter().enumerate() {
                let d = g.denominator[k];
                let c = (-q).mul_add(d, g.numerator[k]).next_down();
                let div = if c < 0. { (low + d).next_down() } else { high };
                price[i] = (price[i] + (c / div).next_down()).next_down();
            }
        }

        let mut order = choices.to_vec();
        order.sort_unstable_by(|&i, &j| price[i].total_cmp(&price[j]));

        for (k, &i) in order.iter().enumerate() {
            let lb = order[k..]
                .iter()
                .take(left)
                .fold(value, |v, &j| (v + price[j].min(0.)).next_down());

            if left == 0 || lb >= self.target {
                self.lower = self.lower.min(lb);
                return true;
            }

            open[i] = true;
            let done = self.visit(open, &order[k + 1..], left - 1);
            open[i] = false;

            if !done {
                return false;
            }
        }

        self.lower = self.lower.min(value);
        true
    }
}

#[cfg(test)]
mod tests {
    use super::{Group, Search};

    #[test]
    fn partial_ratio_bounds_preserve_every_cardinality_optimum() {
        for seed in 0..28 {
            let groups: Vec<_> = (0..6)
                .map(|k| Group {
                    vars: (0..4).map(|j| (k + 2 * j) % 9).collect(),
                    numerator: (0..4)
                        .map(|j| ((k * 17 + j * 13 + seed) % 11) as f64 / 4.)
                        .collect(),
                    denominator: (0..4)
                        .map(|j| ((k * 3 + j * 11 + seed) % 17) as f64 / 8.)
                        .collect(),
                    constant: (k + 1) as f64,
                    base: 0.25 + (seed % 4) as f64,
                })
                .collect();

            let cap = 1 + seed % 5;
            let optimum = (0_u32..512)
                .filter(|s| s.count_ones() as usize <= cap)
                .map(|s| {
                    groups
                        .iter()
                        .map(|g| {
                            let mut n = g.constant;
                            let mut d = g.base;

                            for (k, &i) in g.vars.iter().enumerate() {
                                if s & (1 << i) != 0 {
                                    n += g.numerator[k];
                                    d += g.denominator[k];
                                }
                            }
                            n / d
                        })
                        .sum::<f64>()
                })
                .fold(f64::INFINITY, f64::min);

            let mut search = Search {
                groups: &groups,
                target: optimum - 1e-8,
                lower: f64::INFINITY,
                remaining: 1024,
                stop: &|| false,
                offset: 0.,
            };
            assert!(search.visit(&mut [false; 9], &(0..9).collect::<Vec<_>>(), cap));
            assert!(search.lower <= optimum + 1e-12 && search.lower >= optimum - 1.1e-8);
        }
    }
}
