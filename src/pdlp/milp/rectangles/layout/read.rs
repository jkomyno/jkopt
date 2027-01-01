//! Infer the pairing of the two axes by intersecting the incident
//! choices. Every priced variable must have both supporting rows of
//! an absolute distance. Any other input rows are relaxed for the
//! lower bound and checked again on the reconstructed point.

use super::super::geometry::{
    Literal, Separation, Spatial, agree, choice, difference, integer, select,
};
use super::{K, Layout, Problem};
use crate::Sense;

#[derive(Clone, Copy, PartialEq, Eq)]
enum Role {
    Cost,
    Integer,
    Switch,
    Position(usize, usize),
}

#[derive(Clone, Copy)]
struct Distance {
    axis: usize,
    a: usize,
    b: usize,
    signs: u8,
}

pub(super) struct Model {
    pub(super) layout: Layout,
    coordinates: [[usize; K]; 2],
    edges: Vec<Option<Separation>>,
    groups: Vec<[Literal; 4]>,
    prices: Vec<Option<Distance>>,
}

impl Model {
    pub(super) fn parse(p: &Problem, ids: &[usize]) -> Option<Self> {
        // Four switches per pair, plus two coordinates per rectangle.
        let count = (3..K).find(|&n| 2 * n * n == ids.len())?;
        let n = p.num_vars();

        if n <= ids.len()
            || n > 1024
            || p.num_rows() > 8192
            || p.sense() != Sense::Minimize
            || p.offset() != 0.
        {
            return None;
        }
        let bounds = p.var_bounds();

        let mut roles = vec![Role::Cost; n];

        for &j in ids {
            if p.objective()[j] != 0. {
                return None;
            }
            roles[j] = Role::Integer;
        }

        let pairs = count * (count - 1) / 2;
        let mut groups = Vec::with_capacity(pairs);

        for i in 0..p.num_rows() {
            if let Some(group) = choice::<4>(p, i) {
                for &j in &group {
                    let j = j.column();

                    if roles[j] == Role::Cost || bounds.lower()[j] != 0. || bounds.upper()[j] != 1.
                    {
                        return None;
                    }
                    roles[j] = Role::Switch;
                }
                groups.push(group);
            }
        }

        if groups.len() < pairs || roles.iter().filter(|&&r| r == Role::Switch).count() != 4 * pairs
        {
            return None;
        }

        let mut edges = vec![None; n];

        for i in 0..p.num_rows() {
            let (cols, _) = p.constraints().row(i);

            if cols.len() != 3
                || cols
                    .iter()
                    .filter(|&&j| roles[j as usize] == Role::Integer)
                    .count()
                    != 2
            {
                continue;
            }

            if let Some(z) = cols
                .iter()
                .map(|&j| j as usize)
                .find(|&j| roles[j] == Role::Switch)
            {
                if edges[z].is_some() {
                    return None;
                }
                edges[z] = Some(difference(p, i, Some(z))?);
            }
        }

        // Every rectangle is compared to every other one. Neighbors
        // of any one coordinate therefore label one complete axis.
        let (pivot, _) = groups.first()?[0].edge(&edges)?.endpoints();

        let mut primary = vec![0u32; n];
        primary[pivot] = 1;
        let mut used = 1;

        for e in edges.iter().flatten() {
            let (from, to) = e.endpoints();

            if from == pivot && primary[to] == 0 {
                if used >= count {
                    return None;
                }
                primary[to] = 1 << used;
                used += 1;
            }
        }
        if used != count {
            return None;
        }

        let mut space = Spatial::new(n)?;
        let mut seen = [0u32; K];

        for group in &groups {
            let mut pair = 0u32;

            for &z in group {
                let (from, to) = z.edge(&edges)?.endpoints();
                pair |= primary[from] | primary[to];
            }
            if pair.count_ones() != 2 {
                return None;
            }
            let i = pair.trailing_zeros() as usize;
            seen[i] |= pair & !(1 << i);

            for &z in group {
                space.record(p, z.edge(&edges)?, pair)?;
            }
        }

        if seen.iter().map(|x| x.count_ones() as usize).sum::<usize>() != pairs {
            return None;
        }

        let mut columns = [[None; K]; 2];
        let size = space.assign(|i, k, j| agree(&mut columns[k][i + 1], j))?;

        for e in edges.iter().flatten() {
            let (from, to) = e.endpoints();

            if space.owners(from) == space.owners(to) {
                return None;
            }
        }

        let mut layout = Layout {
            n: count + 1,
            axes: Default::default(),
        };

        let mut coordinates = [[0; K]; 2];

        for k in 0..2 {
            layout.axes[k].width[0] = i32::from(size[k]);

            for i in 1..layout.n {
                let col = columns[k][i]?;
                roles[col] = Role::Position(k, i);
                coordinates[k][i] = col;
                layout.axes[k].width[i] = i32::from(space.width(p, col)?);
            }
        }

        let mut model = Self {
            layout,
            coordinates,
            edges,
            groups,
            prices: vec![None; n],
        };
        model.read_prices(p, &roles)?;
        Some(model)
    }

    fn read_prices(&mut self, p: &Problem, roles: &[Role]) -> Option<()> {
        let bounds = p.row_bounds();

        for row in 0..p.num_rows() {
            let (cols, vs) = p.constraints().row(row);

            if !(2..=3).contains(&cols.len()) {
                continue;
            }

            let mut term = None;
            let mut axis = None;
            let (mut from, mut to) = (0, 0);

            for (&j, &v) in cols.iter().zip(vs) {
                let j = j as usize;

                match roles[j] {
                    Role::Cost if term.is_none() && v.abs() == 1. => term = Some((j, v)),
                    Role::Position(k, i) if v.abs() == 1. => {
                        agree(&mut axis, k)?;

                        if v == 1. {
                            from = i;
                        } else {
                            to = i;
                        }
                    }
                    _ => {
                        term = None;
                        break;
                    }
                }
            }
            let (Some((j, sign)), Some(k)) = (term, axis) else {
                continue;
            };

            if from == to || (cols.len() == 3 && (from == 0 || to == 0)) {
                return None;
            }
            let rhs = if sign > 0. {
                bounds.lower()[row]
            } else {
                std::mem::swap(&mut from, &mut to);
                -bounds.upper()[row]
            };

            let offset = |i: usize| {
                // Each center is x - lower + width / 2. The
                // enclosing rectangle is anchored at the origin.
                let lower = if i == 0 {
                    0.
                } else {
                    p.var_bounds().lower()[self.coordinates[k][i]]
                };
                f64::from(self.layout.axes[k].width[i]) - 2. * lower
            };

            if 2. * rhs != offset(to) - offset(from) {
                return None;
            }
            let (a, b) = (from.min(to), from.max(to));
            let price = self.prices[j].get_or_insert(Distance {
                axis: k,
                a,
                b,
                signs: 0,
            });

            if (price.axis, price.a, price.b) != (k, a, b) {
                return None;
            }
            price.signs |= if from == a { 1 } else { 2 };
        }
        for (j, &role) in roles.iter().enumerate() {
            if role != Role::Cost {
                continue;
            }

            let d = self.prices[j]?;
            let weight = integer(p.objective()[j])?;

            if d.signs != 3 || weight <= 0 {
                return None;
            }

            let costs = &mut self.layout.axes[d.axis].weight;
            costs[d.a][d.b] += i64::from(weight);
            costs[d.b][d.a] += i64::from(weight);
        }
        Some(())
    }

    pub(super) fn expand(&self, p: &Problem, positions: [[i32; K]; 2]) -> Option<Vec<f64>> {
        let mut x = vec![0.; self.edges.len()];

        for (k, axis) in positions.iter().enumerate() {
            for (i, &pos) in axis.iter().enumerate().take(self.layout.n).skip(1) {
                let j = self.coordinates[k][i];
                x[j] = p.var_bounds().lower()[j] + f64::from(pos);
            }
        }

        for (j, d) in self.prices.iter().enumerate() {
            if let Some(d) = d {
                let center =
                    |i: usize| 2 * positions[d.axis][i] + self.layout.axes[d.axis].width[i];
                x[j] = f64::from((center(d.a) - center(d.b)).abs()) / 2.;
            }
        }
        select(&mut x, &self.groups, &self.edges)?;
        Some(x)
    }
}
