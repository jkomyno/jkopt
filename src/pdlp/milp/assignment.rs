//! Eliminate pair variables from small binary quadratic assignments.
//! The MILP stays linear at the API boundary. Reconstruct and check the
//! minimizing permutation against the original rows before reporting it.

use super::{Incumbent, Problem, candidate};

const MAX: usize = 10;
const CELLS: usize = MAX * MAX;
// At most 10 placements and 45 pairs. The doubled bounds fit in u32.
const MAX_COST: f64 = 1_000_000.;

struct Model {
    n: usize,
    // Diagonal entries name the placements, off-diagonals their products.
    column: Vec<[usize; CELLS]>,
    cost: Vec<[u32; CELLS]>,
}

// Two orthogonal partitions of the same n² placements force a
// permutation. The rows disjoint from the first belong to its family.
fn grid(p: &Problem, n: usize) -> Option<Vec<usize>> {
    let a = p.constraints();
    let mut rows = Vec::new();

    let mut first = vec![false; p.num_vars()];

    for (i, &b) in p.row_bounds().lower().iter().enumerate() {
        if b == 1. {
            let (cols, v) = a.row(i);

            if cols.len() != n || v.iter().any(|&v| v != 1.) {
                return None;
            }
            if rows.is_empty() {
                for &j in cols {
                    first[j as usize] = true;
                }
            }
            rows.push(i);
        } else if b != 0. {
            return None;
        }
    }

    if rows.len() != 2 * n {
        return None;
    }

    let (left, right): (Vec<_>, Vec<_>) = rows
        .iter()
        .copied()
        .partition(|&i| i == rows[0] || a.row(i).0.iter().all(|&j| !first[j as usize]));

    if left.len() != n {
        return None;
    }

    let mut coord = vec![usize::MAX; p.num_vars()];

    for (i, r) in left.into_iter().enumerate() {
        for &j in a.row(r).0 {
            if std::mem::replace(&mut coord[j as usize], i) != usize::MAX {
                return None;
            }
        }
    }

    let mut cells = vec![usize::MAX; n * n];

    for (k, r) in right.into_iter().enumerate() {
        for &j in a.row(r).0 {
            let i = std::mem::replace(&mut coord[j as usize], usize::MAX);

            if i >= n || std::mem::replace(&mut cells[i * n + k], j as usize) != usize::MAX {
                return None;
            }
        }
    }
    Some(cells)
}

impl Model {
    fn recognize(p: &Problem, integers: &[usize]) -> Option<Self> {
        let bounds = p.row_bounds();

        if p.sense() != crate::Sense::Minimize
            || p.num_rows() > 2 * MAX + 2 * CELLS * (MAX - 1)
            || bounds.lower() != bounds.upper()
        {
            return None;
        }

        let n = (2..=MAX).find(|&n| p.num_vars() == n * n + n * n * (n - 1) * (n - 1) / 2)?;

        if !super::binary(p, integers)
            || p.objective()
                .iter()
                .any(|&c| c.fract() != 0. || !(0.0..=MAX_COST).contains(&c))
        {
            return None;
        }
        let cells = grid(p, n)?;

        let mut placement = vec![None; p.num_vars()];

        for (u, &j) in cells.iter().enumerate() {
            placement[j] = Some(u);
        }

        let mut links = [0; CELLS];
        let mut equations = Vec::new();

        let mut owners = vec![[usize::MAX; 4]; p.num_vars()];

        for (i, &rhs) in bounds.lower().iter().enumerate() {
            if rhs != 0. {
                continue;
            }

            let (cols, values) = p.constraints().row(i);

            if cols.len() != n {
                return None;
            }

            let mut owner = None;

            for (&j, &v) in cols.iter().zip(values) {
                if v == -1. && owner.is_none() {
                    owner = Some(placement[j as usize]?);
                } else if v != 1. || placement[j as usize].is_some() {
                    return None;
                }
            }
            let u = owner?;
            links[u] += 1;
            equations.push((u, i));

            for &j in cols {
                if placement[j as usize].is_none() {
                    *owners[j as usize].iter_mut().find(|v| **v == usize::MAX)? = u;
                }
            }
        }

        // Summing the 2(n-1) links of a placement gives
        // 2 sum_v y_uv = 2(n-1) x_u. Every product occurs twice
        // at each endpoint. Unselected placements force all their
        // products to zero. For a selected one, exactly n-1 distinct
        // other selected endpoints remain, so all those products are one.
        if links[..n * n].iter().any(|&v| v != 2 * (n - 1)) {
            return None;
        }
        let mut column = vec![[usize::MAX; CELLS]; n * n];

        let mut cost = vec![[0; CELLS]; n * n];

        for (j, ends) in owners.iter_mut().enumerate() {
            let (u, v) = if let Some(u) = placement[j] {
                (u, u)
            } else {
                ends.sort_unstable();
                let [u, b, v, d] = *ends;

                if u != b
                    || v != d
                    || v == usize::MAX
                    || u / n == v / n
                    || u % n == v % n
                    || column[u][v] != usize::MAX
                {
                    return None;
                }
                (u, v)
            };
            column[u][v] = j;
            column[v][u] = j;
            cost[u][v] = p.objective()[j] as u32;
            cost[v][u] = cost[u][v];
        }
        // Conversely, every permutation must satisfy each link. Its
        // n-1 other endpoints must cover all compatible placements of
        // one facility or all compatible users of one location.
        for (u, i) in equations {
            let mut facilities = 0u16;
            let mut locations = 0u16;

            for &j in p.constraints().row(i).0 {
                let j = j as usize;

                if placement[j].is_some() {
                    continue;
                }
                let [a, _, b, _] = owners[j];
                let v = if a == u { b } else { a };
                facilities |= 1 << (v / n);
                locations |= 1 << (v % n);
            }
            if !facilities.is_power_of_two() && !locations.is_power_of_two() {
                return None;
            }
        }

        // The dimension check and uniqueness exhaust all compatible pairs.
        Some(Self { n, column, cost })
    }

    fn point(&self, p: &Problem, integers: &[usize], order: &[usize]) -> Option<Incumbent> {
        let mut x = vec![0.; p.num_vars()];

        for (i, &u) in order.iter().enumerate() {
            for &v in &order[..=i] {
                x[self.column[u][v]] = 1.;
            }
        }
        candidate(p, x, integers, 0.)
    }

    // For placement u and remaining location mask S, minimize the cost of
    // its incident edges to the last |S| other facilities, bijectively.
    // Different placements can choose different bijections in this bound.
    fn stars(&self, stop: &impl Fn() -> bool) -> Option<Vec<u32>> {
        let n = self.n;
        let mut table = vec![0; (n * n) << n];

        for u in 0..n * n {
            if stop() {
                return None;
            }

            let costs = &mut table[u << n..][..1 << n];

            for mask in 1usize..1 << n {
                if mask & (1 << (u % n)) != 0 {
                    continue;
                }
                let row = n - mask.count_ones() as usize;
                let row = row - usize::from(row <= u / n);
                let mut best = u32::MAX;

                for k in bits(mask) {
                    best = best.min(self.cost[u][row * n + k] + costs[mask ^ (1 << k)]);
                }
                costs[mask] = best;
            }
        }
        Some(table)
    }
}

pub(super) fn bits(mut mask: usize) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let k = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        Some(k)
    })
}

struct Search<'a> {
    model: &'a Model,
    stars: Vec<u32>,
    path: [usize; MAX],
    best: [usize; MAX],
    limit: u32,
    visits: usize,
}

impl Search<'_> {
    fn visit(
        &mut self,
        mask: usize,
        cost: u32,
        prices: &[u32; CELLS],
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        self.visits += 1;

        if self.visits.is_multiple_of(256) && stop() {
            return None;
        }
        if mask == 0 {
            self.limit = cost;
            self.best = self.path;
            return Some(());
        }
        let n = self.model.n;
        let depth = n - mask.count_ones() as usize;
        // Each future pair occurs at both endpoints. Placement costs
        // and interactions with already fixed choices are counted once.
        let mut bound = 2 * cost;

        for row in depth..n {
            let mut min = u32::MAX;

            for k in bits(mask) {
                let u = row * n + k;
                min = min.min(2 * prices[u] + self.stars[(u << n) + (mask ^ (1 << k))]);
            }
            bound += min;

            if bound >= 2 * self.limit {
                return Some(());
            }
        }

        for k in bits(mask) {
            let u = depth * n + k;
            let value = cost + prices[u];

            if value >= self.limit {
                continue;
            }
            self.path[depth] = u;
            let mut child = *prices;

            for (x, &v) in child.iter_mut().zip(&self.model.cost[u]) {
                *x += v;
            }
            self.visit(mask ^ (1 << k), value, &child, stop)?;
        }
        Some(())
    }
}

pub(super) fn solve(
    p: &Problem,
    integers: &[usize],
    stop: impl Fn() -> bool,
    mut found: impl FnMut(),
) -> Option<(Incumbent, bool)> {
    let model = Model::recognize(p, integers)?;
    let n = model.n;
    let mut best = [0; MAX];
    let mut prices = [0; CELLS];
    let mut limit = 0;

    for (u, price) in prices.iter_mut().enumerate().take(n * n) {
        *price = model.cost[u][u];
    }
    for i in 0..n {
        let u = i * n + i;
        best[i] = u;

        for &v in &best[..=i] {
            limit += model.cost[u][v];
        }
    }
    let initial = model.point(p, integers, &best[..n])?;

    found();

    let Some(stars) = model.stars(&stop) else {
        return Some((initial, false));
    };
    let mut search = Search {
        model: &model,
        stars,
        path: [0; MAX],
        best,
        limit,
        visits: 0,
    };
    let complete = search.visit((1 << n) - 1, 0, &prices, &stop).is_some();
    let point = model.point(p, integers, &search.best[..n])?;
    Some((point, complete))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpMethod, MilpStatus, solve_milp};

    fn instance(n: usize, seed: u64, broken: bool) -> (Problem, Vec<Vec<u32>>) {
        let size = n * n;
        let mut matrix = vec![vec![0; size]; size];
        let mut random = seed;
        let mut cost = Vec::new();
        let mut entries = Vec::new();

        let mut rhs = vec![1.; 2 * n];

        let mut link = vec![vec![0; 2 * n]; size];

        for (u, links) in link.iter_mut().enumerate() {
            for (axis, r) in links.iter_mut().enumerate() {
                if axis != u / n && axis != n + u % n {
                    *r = rhs.len();
                    rhs.push(0.);
                }
            }
        }

        // Interleave placement and pair columns.
        for u in 0..size {
            entries.extend([(u / n, cost.len(), 1.), (n + u % n, cost.len(), 1.)]);

            for &r in &link[u] {
                if r != 0 {
                    entries.push((r, cost.len(), -1.));
                }
            }

            for (v, value) in matrix[u].iter_mut().enumerate().skip(u) {
                if u != v {
                    if u / n == v / n || u % n == v % n {
                        continue;
                    }
                    for (a, b) in [(u, v), (v, u)] {
                        for r in [link[a][b / n], link[a][n + b % n]] {
                            entries.push((r, cost.len(), 1.));
                        }
                    }
                }

                random = random.wrapping_mul(6364136223846793005).wrapping_add(1);
                *value = (random >> 32) as u32 % 101;
                cost.push(f64::from(*value));
            }
        }

        if broken {
            entries.pop();
        }

        let vars = Bounds::new(vec![0.; cost.len()], vec![1.; cost.len()]).unwrap();
        let a = Csr::from_triplets(rhs.len(), cost.len(), entries).unwrap();
        (
            Problem::minimize(cost, a, Bounds::equal_to(rhs).unwrap(), vars)
                .unwrap()
                .with_offset(-12.)
                .unwrap(),
            matrix,
        )
    }

    fn enumerate(order: &mut [usize], i: usize, c: &[Vec<u32>]) -> u32 {
        if i == order.len() {
            let mut cost = 0;

            for (j, &a) in order.iter().enumerate() {
                for (k, &b) in order.iter().enumerate().skip(j) {
                    cost += c[j * order.len() + a][k * order.len() + b];
                }
            }
            return cost;
        }

        let mut best = u32::MAX;

        for j in i..order.len() {
            order.swap(i, j);
            best = best.min(enumerate(order, i + 1, c));
            order.swap(i, j);
        }
        best
    }

    #[test]
    fn subset_bounds_preserve_the_exhaustive_permutation_minimum() {
        for n in 2..=7 {
            for seed in 0..12 {
                let (p, c) = instance(n, seed, false);
                let expected = enumerate(&mut (0..n).collect::<Vec<_>>(), 0, &c);
                let cols = (0..p.num_vars()).rev().collect::<Vec<_>>();
                let result = solve_milp(&p, &cols, Default::default(), 1).unwrap();
                assert_eq!(result.method, MilpMethod::QuadraticAssignment);
                assert_eq!(result.status, MilpStatus::Optimal);
                assert_eq!(result.best_bound, Some(f64::from(expected) - 12.));
                assert_eq!(result.incumbent.unwrap().violation, 0.);
            }
        }
    }

    #[test]
    fn repeated_endpoint_counts_alone_do_not_certify_a_permutation() {
        let (p, _) = instance(3, 1, false);
        let cols = (0..p.num_vars()).collect::<Vec<_>>();
        let model = Model::recognize(&p, &cols).unwrap();
        let mut entries = Vec::new();
        let mut changed = 0;

        // These links retain the multiplicity of every pair but would
        // forbid both permutations using facility 0 at location 1.
        for i in 0..p.num_rows() {
            let (js, vs) = p.constraints().row(i);
            let owner = model.column[1][1];

            if p.row_bounds().lower()[i] == 0. && js.contains(&(owner as u32)) {
                let pair = if changed < 2 { [3, 8] } else { [5, 6] };

                entries.push((i, owner, -1.));
                entries.extend(pair.map(|v| (i, model.column[1][v], 1.)));
                changed += 1;
            } else {
                entries.extend(js.iter().zip(vs).map(|(&j, &v)| (i, j as usize, v)));
            }
        }
        assert_eq!(changed, 4);
        let malformed = Problem::minimize(
            p.objective().to_vec(),
            Csr::from_triplets(p.num_rows(), p.num_vars(), entries).unwrap(),
            p.row_bounds().clone(),
            p.var_bounds().clone(),
        )
        .unwrap();
        assert!(Model::recognize(&malformed, &cols).is_none());
    }

    #[test]
    fn interrupted_assignment_keeps_a_feasible_point_without_a_proof() {
        let (p, _) = instance(5, 7, false);
        let cols = (0..p.num_vars()).collect::<Vec<_>>();
        let (point, complete) = solve(&p, &cols, || true, || {}).unwrap();
        assert!(!complete);
        assert_eq!(point.violation, 0.);
        let (bad, _) = instance(5, 7, true);
        assert!(Model::recognize(&bad, &cols).is_none());
    }
}
