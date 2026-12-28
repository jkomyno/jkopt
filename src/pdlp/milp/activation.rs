//! Primal packing for nonnegative production variables with binary activation.
//! Resource prices supply an independent bound, even if the packing fails.

mod bound;
mod split;

use super::{Problem, certificate};
use crate::Csr;

struct Packing<'a> {
    p: &'a Problem,
    columns: Csr<f64>,
    switch: Vec<usize>,
    units: Vec<usize>,
}

impl<'a> Packing<'a> {
    fn read(p: &'a Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();
        let b = p.var_bounds();
        let a = p.constraints();
        let rows = p.row_bounds();

        if ids.is_empty()
            || ids.len().checked_mul(2)? != n
            || n > 131072
            || a.nnz() > 1_000_000
            || b.lower().iter().any(|&v| v != 0.)
            || rows.lower().iter().any(|&v| v > 0.)
            || rows.upper().iter().any(|&v| v < 0.)
        {
            return None;
        }
        let binary = super::binary_mask(b, ids)?;

        let mut switch = vec![usize::MAX; n];
        let mut units = vec![];

        for (i, &rhs) in rows.upper().iter().enumerate() {
            let (js, vs) = a.row(i);

            if let Some(k) = vs.iter().position(|&v| v < 0.) {
                if js.len() != 2 || rhs != 0. || vs[1 - k] <= 0. {
                    return None;
                }
                let (x, z) = (js[1 - k] as usize, js[k] as usize);

                if binary[x] || !binary[z] || switch[x] != usize::MAX || switch[z] != usize::MAX {
                    return None;
                }
                switch[x] = z;
                switch[z] = x;
            } else if rhs.is_finite()
                && !js.is_empty()
                && vs.iter().all(|&v| v == 1.)
                && js.iter().all(|&j| !binary[j as usize])
            {
                units.push(i);
            }
        }

        if switch.contains(&usize::MAX) {
            return None;
        }

        Some(Self {
            p,
            columns: a.transpose(),
            switch,
            units,
        })
    }

    // A greedy dual cover. Overpricing a nonnegative column is allowed.
    fn bound(&self) -> Option<f64> {
        let p = self.p;
        let mut prices = vec![0.; p.num_rows()];
        let mut need: Vec<_> = p
            .objective()
            .iter()
            .map(|v| -p.sense().sign() * v)
            .collect();

        let mut order = self.units.clone();
        let ratio = |i: usize| p.row_bounds().upper()[i] / p.constraints().row(i).0.len() as f64;

        // Break ties consistently across copies of the same resource.
        // Otherwise different blocks can leave different fractions of a
        // budget uncovered, preventing a complete dual cover.
        let mut group = vec![0u64; p.num_vars()];
        let widest = self
            .units
            .iter()
            .map(|&i| p.constraints().row(i).0.len())
            .max()
            .unwrap_or_default();

        for &i in &self.units {
            let cols = p.constraints().row(i).0;

            if cols.len() == widest {
                for &j in cols {
                    group[j as usize] = i as u64 + 1;
                }
            }
        }

        let key = |i| {
            p.constraints()
                .row(i)
                .0
                .iter()
                .map(|&j| group[j as usize])
                .sum::<u64>()
        };
        order.sort_by_cached_key(|&i| (ratio(i).to_bits(), key(i)));

        for i in order {
            let cols = p.constraints().row(i).0;

            if cols.iter().all(|&j| need[j as usize] > 0.) {
                let cost = cols.iter().map(|&j| need[j as usize]).fold(0., f64::max);
                prices[i] = -cost;

                for &j in cols {
                    need[j as usize] = 0.;
                }
            }
        }

        certificate::lower_bound(p, p.var_bounds(), &prices)
    }

    // Apply both parts of a placement before checking the affected rows.
    // Some rows use the switch and the associated quantity together.
    fn adjust(&self, j: usize, value: f64, slack: &mut [f64], sign: f64) -> bool {
        let mut ok = value <= self.p.var_bounds().upper()[j];

        for (col, v) in [(self.switch[j], 1.), (j, value)] {
            let (is, a) = self.columns.row(col);

            for (&i, &w) in is.iter().zip(a) {
                let r = &mut slack[i as usize];
                *r -= sign * w * v;
                ok &= *r >= 0.;
            }
        }

        ok
    }

    // Remove the widest disjoint resource rows and find independent
    // components in the remaining incidence graph. Each component must
    // contain exactly one quantity from each removed row.
    fn groups(&self, stop: &impl Fn() -> bool) -> Option<(Vec<Vec<usize>>, f64, f64)> {
        let p = self.p;
        let a = p.constraints();
        let rhs = p.row_bounds().upper();
        let width = self.units.iter().map(|&i| a.row(i).0.len()).max()?;

        let mut budget = Vec::new();

        let mut owner = vec![usize::MAX; p.num_vars()];
        let mut count = 0;
        let mut total = 0.;
        let mut cap = f64::INFINITY;

        for &i in &self.units {
            let js = a.row(i).0;

            if js.len() == width {
                if count > 0 && rhs[i] != total {
                    return None;
                }
                total = rhs[i];
                budget.push(i);

                for &j in js {
                    let j = j as usize;

                    if owner[j] != usize::MAX {
                        return None;
                    }
                    owner[j] = count;
                }

                count += 1;
            } else {
                cap = cap.min(rhs[i]);
            }
        }
        if !(2..=128).contains(&count)
            || count * width * 2 != p.num_vars()
            || !(0. < cap && cap < total)
        {
            return None;
        }
        let blocks = super::blocks::split(p, &self.columns, &budget, width, stop)?;
        let mut lanes = Vec::with_capacity(blocks.len());

        for block in blocks {
            let mut lane = vec![usize::MAX; count];

            for col in block.cols {
                if owner[col] != usize::MAX {
                    let slot = &mut lane[owner[col]];

                    if *slot != usize::MAX {
                        return None;
                    }

                    *slot = col;
                }
            }

            if lane.contains(&usize::MAX) {
                return None;
            }
            lanes.push(lane);
        }

        Some((lanes, total, cap))
    }

    // A first-fit incumbent for irregular networks. Reserve the switch
    // before computing the largest feasible amount from residual capacity.
    fn greedy(&self, ids: &[usize], stop: &impl Fn() -> bool) -> Vec<f64> {
        let mut x = vec![0.; self.p.num_vars()];
        let mut slack = self.p.row_bounds().upper().to_vec();
        let profit = |j: usize| -self.p.sense().sign() * self.p.objective()[j];
        let mut order = ids.to_vec();
        order.sort_by(|&i, &j| profit(self.switch[j]).total_cmp(&profit(self.switch[i])));

        for z in order {
            if stop() {
                break;
            }

            let j = self.switch[z];
            let (rows, weights) = self.columns.row(z);

            for (&i, &w) in rows.iter().zip(weights) {
                slack[i as usize] -= w;
            }

            let (is, a) = self.columns.row(j);
            let mut v = self.p.var_bounds().upper()[j];

            for (&i, &w) in is.iter().zip(a) {
                if w > 0. {
                    v = v.min(slack[i as usize] / w);
                }
            }

            for (&i, &w) in rows.iter().zip(weights) {
                slack[i as usize] += w;
            }
            if v > 0. && v.is_finite() && profit(j) * v + profit(z) > 0. {
                if self.adjust(j, v, &mut slack, 1.) {
                    x[j] = v;
                    x[z] = 1.;
                } else {
                    self.adjust(j, v, &mut slack, -1.);
                }
            }
        }
        x
    }

    // Repack a few active quantities and let their alternatives take the
    // released capacity. Unit coefficients make the residual updates exact.
    fn repack(
        &self,
        ids: &[usize],
        mut x: Vec<f64>,
        bound: Option<f64>,
        budgets: &[usize],
        stop: &impl Fn() -> bool,
    ) -> Vec<f64> {
        let p = self.p;
        let price = p.objective()[self.switch[ids[0]]];
        let sign = p.sense().sign();
        let rhs = p.row_bounds().upper();

        if price * sign >= 0.
            || stop()
            || ids.len() > 512
            || rhs.len() > 4096
            || rhs.iter().any(|&v| v > 1e6 || v.fract() != 0.)
            || self
                .columns
                .values()
                .iter()
                .any(|&v| v.abs() > 1e6 || v.fract() != 0.)
            || ids.iter().any(|&z| {
                let j = self.switch[z];
                p.objective()[z] != 0.
                    || p.objective()[j] != price
                    || p.var_bounds().upper()[j].is_finite()
                    || self.columns.row(j).1.iter().any(|&v| v != 1.)
            })
        {
            return x;
        }
        let mut slack = rhs.to_vec();
        let mut value = 0.;

        for &z in ids {
            let j = self.switch[z];

            if x[z] > 0. {
                self.adjust(j, x[j], &mut slack, 1.);
                value += x[j];
            }
        }
        let mut best = value;
        let mut point = x.clone();
        let mut order = ids.to_vec();
        let mut next = super::random_index(123);
        let mut saved = slack.clone();
        let mut previous = x.clone();
        let runs = (40_000_000 / self.columns.nnz()).min(16_384);

        let mut work = runs * ids.len();

        while work > 0 {
            if stop() || bound == Some(sign * price * best) {
                break;
            }

            saved.copy_from_slice(&slack);
            previous.copy_from_slice(&x);

            let before = value;

            for _ in 0..=next(ids.len() / 6 + 1) {
                let z = ids[next(ids.len())];
                let j = self.switch[z];

                if x[z] > 0. {
                    self.adjust(j, x[j], &mut slack, -1.);
                    value -= x[j];
                    x[j] = 0.;
                    x[z] = 0.;
                }
            }

            // After removals, every closed budget can be skipped.
            // Quantities only increase until the next removal.
            if !budgets.is_empty() {
                order.clear();

                for &r in budgets {
                    if slack[r] > 0. {
                        order.extend(
                            p.constraints()
                                .row(r)
                                .0
                                .iter()
                                .map(|&j| self.switch[j as usize]),
                        );
                    }
                }
            }

            work = work.saturating_sub(order.len().max(ids.len() / 8).max(1));

            for i in 1..order.len() {
                order.swap(i, next(i + 1));
            }

            for &z in &order {
                let j = self.switch[z];
                let (rows, weights) = self.columns.row(z);

                if x[z] == 0. {
                    for (&i, &w) in rows.iter().zip(weights) {
                        slack[i as usize] -= w;
                    }
                }

                let cols = self.columns.row(j).0;
                let v = cols
                    .iter()
                    .map(|&i| slack[i as usize])
                    .fold(f64::INFINITY, f64::min);

                if v > 0. && rows.iter().all(|&i| slack[i as usize] >= 0.) {
                    for &i in cols {
                        slack[i as usize] -= v;
                    }

                    x[z] = 1.;
                    x[j] += v;
                    value += v;
                } else if x[z] == 0. {
                    for (&i, &w) in rows.iter().zip(weights) {
                        slack[i as usize] += w;
                    }
                }
            }

            if value > best {
                best = value;
                point.copy_from_slice(&x);
            }

            // Allow occasional downhill moves to leave a local maximum.
            if value < before && next(100) > 2 {
                value = before;
                slack.copy_from_slice(&saved);
                x.copy_from_slice(&previous);
            }
        }

        point
    }

    fn schedule(&self, stop: &impl Fn() -> bool) -> Option<Vec<f64>> {
        let (lanes, total, cap) = self.groups(stop)?;
        let first = lanes.first()?;
        let mut graph = vec![0u128; first.len()];

        let mut x = vec![0.; self.p.num_vars()];
        let mut slack = self.p.row_bounds().upper().to_vec();

        for (g, &j) in first.iter().enumerate() {
            if stop() {
                return None;
            }

            slack.copy_from_slice(self.p.row_bounds().upper());
            self.adjust(j, cap, &mut slack, 1.);

            for (h, &k) in first[..g].iter().enumerate() {
                let ok = self.adjust(k, cap, &mut slack, 1.);
                self.adjust(k, cap, &mut slack, -1.);

                if !ok {
                    graph[g] |= 1 << h;
                    graph[h] |= 1 << g;
                }
            }
        }
        let mut colors = color(&graph);
        colors.sort_by_key(|bits| std::cmp::Reverse(bits.count_ones()));

        slack.copy_from_slice(self.p.row_bounds().upper());
        let mut remaining = vec![total; colors.len()];

        for lane in &lanes {
            if stop() {
                return None;
            }

            let mut room = cap;

            for (&mask, left) in colors.iter().zip(&mut remaining) {
                let v = room.min(*left);

                if v > 0. {
                    let mut ok = true;

                    for i in bits(mask) {
                        ok &= self.adjust(lane[i], v, &mut slack, 1.);
                    }
                    if !ok {
                        for i in bits(mask) {
                            self.adjust(lane[i], v, &mut slack, -1.);
                        }

                        continue;
                    }

                    for i in bits(mask) {
                        let j = lane[i];
                        x[j] = v;
                        x[self.switch[j]] = 1.;
                    }

                    *left -= v;
                    room -= v;

                    if room == 0. {
                        break;
                    }
                }
            }
        }

        if remaining.iter().any(|&v| v > 0.)
            && let Some(point) = self.combine(&lanes, &graph, total, cap, stop)
        {
            return Some(point);
        }

        Some(x)
    }
}

fn bits(mut mask: u128) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let j = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        Some(j)
    })
}

// Saturation-degree ordering favors groups blocked by the most colors.
// One u128 holds all groups competing for a single resource.
fn color(graph: &[u128]) -> Vec<u128> {
    let mut groups = Vec::new();
    let mut left = u128::MAX >> (128 - graph.len());

    while let Some(i) = bits(left).max_by_key(|&i| {
        let hit = groups.iter().filter(|&&g| graph[i] & g != 0).count();
        (hit, graph[i].count_ones(), std::cmp::Reverse(i))
    }) {
        left ^= 1 << i;

        if let Some(group) = groups.iter_mut().find(|g| **g & graph[i] == 0) {
            *group |= 1 << i;
        } else {
            groups.push(1 << i);
        }
    }

    groups
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<(super::Incumbent, Option<f64>)> {
    let packing = Packing::read(p, ids)?;
    let mut bound = packing.bound();
    let priced = bound::certify(&packing, ids, &stop);
    let mut budgets = &[][..];

    if let Some((price, rows)) = &priced {
        bound = Some(bound.map_or(*price, |b| b.max(*price)));
        budgets = rows;
    }

    let sign = p.sense().sign();
    let mut best = packing
        .schedule(&stop)
        .and_then(|x| super::candidate(p, x, ids, 0.));

    if best
        .as_ref()
        .is_none_or(|point| Some(sign * point.objective) != bound)
        && let Some(point) = super::candidate(
            p,
            packing.repack(ids, packing.greedy(ids, &stop), bound, budgets, &stop),
            ids,
            0.,
        )
        && best
            .as_ref()
            .is_none_or(|prev| sign * point.objective < sign * prev.objective)
    {
        best = Some(point);
    }

    Some((best?, bound))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, MilpStatus, Settings, solve_milp};

    #[test]
    fn split_budgets_reserve_compatible_partners() {
        // Four budgets of three must fill six blocks of capacity two.
        // The last two switches cannot share a block even at half load.
        let mut entries = Vec::new();
        let mut rhs = vec![3.; 4];

        for k in 0..6 {
            let row = rhs.len();
            rhs.extend([2., 1.]);

            for g in 0..4 {
                let j = 6 * g + k;
                entries.extend([(g, j, 1.), (row, j, 1.)]);

                if g >= 2 {
                    entries.push((row + 1, j + 24, 1.));
                }

                entries.extend([(rhs.len(), j, 1.), (rhs.len(), j + 24, -2.)]);
                rhs.push(0.);
            }
        }

        let p = Problem::maximize(
            [vec![1.; 24], vec![0.; 24]].concat(),
            Csr::from_triplets(rhs.len(), 48, entries).unwrap(),
            Bounds::at_most(rhs).unwrap(),
            Bounds::new(vec![0.; 48], [vec![2.; 24], vec![1.; 24]].concat()).unwrap(),
        )
        .unwrap();
        let result = solve_milp(&p, &(24..48).collect::<Vec<_>>(), Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.nodes, 0);
        assert_eq!(result.incumbent.unwrap().objective, 12.);
    }

    #[test]
    fn tied_resource_rows_give_a_consistent_cover_in_every_block() {
        // Three budgets of 3 over five blocks. In each block the
        // middle quantity competes separately with both of its neighbors.
        let mut entries = Vec::new();
        let mut rhs = vec![3.; 3];

        for k in 0..5 {
            for g in 0..3 {
                let j = 5 * g + k;
                entries.extend([(g, j, 1.), (rhs.len(), j, 1.), (rhs.len(), j + 15, -3.)]);
                rhs.push(0.);
            }
            for g in [k % 2, 1 - k % 2] {
                let j = 5 * g + k;
                entries.extend([(rhs.len(), j, 1.), (rhs.len(), j + 5, 1.)]);
                rhs.push(1.);
            }
        }

        for change in [false, true] {
            let scale = |i: usize| if change { [0.25, 2., 4.][i % 3] } else { 1. };
            let p = Problem::maximize(
                [vec![1.; 15], vec![0.; 15]].concat(),
                Csr::from_triplets(
                    rhs.len(),
                    30,
                    entries.iter().map(|&(i, j, v)| (i, j, v * scale(i))),
                )
                .unwrap(),
                Bounds::at_most(rhs.iter().enumerate().map(|(i, v)| v * scale(i)).collect())
                    .unwrap(),
                Bounds::new(
                    vec![0.; 30],
                    [vec![f64::INFINITY; 15], vec![1.; 15]].concat(),
                )
                .unwrap(),
            )
            .unwrap()
            .with_offset(-1.)
            .unwrap();
            let r = solve_milp(&p, &(15..30).collect::<Vec<_>>(), Settings::default(), 1).unwrap();
            assert_eq!(r.status, MilpStatus::Optimal);
            assert_eq!(r.best_bound, Some(7.));
            assert_eq!(r.incumbent.unwrap().objective, 7.);
            assert_eq!(r.nodes, 0);
            assert!(r.first_incumbent_time.is_some_and(|t| t <= r.solve_time));
        }
    }

    #[test]
    fn release_one_activation_to_fill_two_disjoint_resources() {
        let p = Problem::maximize(
            vec![1., 1., 1., 0., 0., 0.],
            Csr::from_triplets(
                5,
                6,
                [
                    (0, 0, 1.),
                    (0, 3, -1.),
                    (1, 1, 1.),
                    (1, 4, -1.),
                    (2, 2, 1.),
                    (2, 5, -1.),
                    (3, 0, 1.),
                    (3, 1, 1.),
                    (4, 0, 1.),
                    (4, 2, 1.),
                ],
            )
            .unwrap(),
            Bounds::at_most(vec![0., 0., 0., 1., 1.]).unwrap(),
            Bounds::new(
                vec![0.; 6],
                vec![f64::INFINITY, f64::INFINITY, f64::INFINITY, 1., 1., 1.],
            )
            .unwrap(),
        )
        .unwrap();
        let (point, _) = trial(&p, &[3, 4, 5], || false).unwrap();
        assert_eq!(point.objective, 2.);
        assert_eq!(point.violation, 0.);
    }

    #[test]
    fn reserve_switch_cost_and_capacity_on_an_irregular_network() {
        let p = Problem::maximize(
            vec![4., 2., -1., 0.],
            Csr::from_triplets(
                3,
                4,
                [
                    (0, 0, 1.),
                    (0, 2, -3.),
                    (1, 1, 1.),
                    (1, 3, -4.),
                    (2, 0, 2.),
                    (2, 1, 1.),
                    (2, 2, 2.),
                ],
            )
            .unwrap(),
            Bounds::at_most(vec![0., 0., 7.]).unwrap(),
            Bounds::new(vec![0.; 4], vec![4., 4., 1., 1.]).unwrap(),
        )
        .unwrap();
        let (point, lower) = trial(&p, &[2, 3], || false).unwrap();
        assert_eq!(point.x, [2.5, 0., 1., 0.]);
        assert_eq!(point.objective, 9.);
        assert!(lower.unwrap() < -9.);
    }
}
