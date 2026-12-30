//! Recover the vertices from the two degree equations of each link.
//! Match each flow to a capacity row, a link and its conservation
//! equations. No information is taken from model names or ordering.

use super::super::{binary_mask, degrees};
use super::{LINKS, Model, N, Problem};
use crate::Sense;

fn entries(p: &Problem, i: usize) -> impl Iterator<Item = (usize, f64)> {
    let (js, vs) = p.constraints().row(i);
    js.iter().zip(vs).map(|(&j, &v)| (j as usize, v))
}

// Read either sign of sum(positive terms) - c y <= 0.
fn limit(p: &Problem, i: usize) -> Option<(usize, f64, f64)> {
    let b = p.row_bounds();

    for (sign, rhs) in [(1., b.upper()[i]), (-1., b.lower()[i])] {
        if rhs != 0. {
            continue;
        }

        let mut neg = entries(p, i).filter(|&(_, v)| v * sign < 0.);

        if let Some((j, v)) = neg.next()
            && neg.next().is_none()
        {
            return Some((j, -sign * v, sign));
        }
    }
    None
}

impl Model {
    pub(super) fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        if ids.is_empty()
            || ids.len() > N * (N - 1)
            || p.num_vars() > 2048
            || p.num_rows() > 4096
            || p.constraints().nnz() > 32_768
            || p.sense() != Sense::Minimize
            || p.offset() != 0.
            || p.var_bounds().lower().iter().any(|&v| v < 0.)
        {
            return None;
        }

        let z = p.objective().iter().position(|&v| v != 0.)?;

        if p.objective()[z] != 1. || p.objective()[z + 1..].iter().any(|&v| v != 0.) {
            return None;
        }
        let integer = binary_mask(p.var_bounds(), ids)?;
        let b = p.row_bounds();
        let a = p.constraints();

        let degrees: Vec<_> = (0..p.num_rows())
            .filter(|&i| {
                let (cols, vs) = a.row(i);
                b.lower()[i] == b.upper()[i]
                    && (2..N).contains(&cols.len())
                    && (1.0..=cols.len() as f64).contains(&b.lower()[i])
                    && b.lower()[i].fract() == 0.
                    && vs.iter().all(|&v| v == 1.)
                    && cols
                        .iter()
                        .all(|&j| p.var_bounds().upper()[j as usize] <= 1.)
            })
            .collect();

        let n = degrees.len() / 2;

        if !(3..=N).contains(&n) || degrees.len() != 2 * n {
            return None;
        }
        let mut pairs = degrees::pairs(p, &degrees)?;

        if degrees.iter().any(|&i| a.row(i).0.len() != n - 1) {
            return None;
        }

        for send in 0..2 {
            let whole = |pair: &[usize; 2]| entries(p, pair[send]).all(|(j, _)| integer[j]);
            pairs.sort_by_key(|pair| !whole(pair));
            let fixed = pairs.iter().take_while(|pair| whole(pair)).count();

            if fixed == 0 || fixed * (n - 1) != ids.len() {
                continue;
            }

            let mut model = Self {
                n,
                fixed,
                out: [0; N],
                incoming: [0; N],
                edge: [[usize::MAX; N]; N],
                demand: [[0; N]; N],
                columns: super::cycle::Columns {
                    peak: z,
                    ..Default::default()
                },
            };

            let mut endpoint = vec![None; p.num_vars()];

            for (s, pair) in pairs.iter().enumerate() {
                model.out[s] = b.lower()[pair[send]] as u8;
                model.incoming[s] = b.lower()[pair[1 - send]] as u8;

                for (j, _) in entries(p, pair[send]) {
                    endpoint[j] = Some((s, n));
                }
            }
            for (t, pair) in pairs.iter().enumerate() {
                for (j, _) in entries(p, pair[1 - send]) {
                    let (s, _) = endpoint[j]?;
                    model.edge[s][t] = j;
                    endpoint[j] = Some((s, t));
                }
            }

            if model.out[..fixed]
                .iter()
                .copied()
                .map(u32::from)
                .sum::<u32>()
                <= LINKS
                && model.read_flows(p, &endpoint, z).is_some()
            {
                return Some(model);
            }
        }
        None
    }

    fn read_flows(
        &mut self,
        p: &Problem,
        endpoint: &[Option<(usize, usize)>],
        peak: usize,
    ) -> Option<()> {
        let n = self.n;
        let a = p.constraints();

        let mut loads = vec![false; p.num_vars()];

        let mut gates = vec![None; p.num_vars()];

        for i in 0..p.num_rows() {
            if a.row(i).0.len() != 2 {
                continue;
            }
            let Some((j, c, sign)) = limit(p, i) else {
                continue;
            };

            let (k, v) = entries(p, i).find(|&(q, _)| q != j)?;

            if j == peak && v * sign == c {
                loads[k] = true;
            }

            if endpoint[j].is_some() && v * sign > 0. {
                gates[k] = Some(j);
            }
        }
        let mut flow = vec![None; p.num_vars()];

        let mut covered = vec![false; p.num_vars()];

        for i in 0..p.num_rows() {
            if a.row(i).0.len() != n {
                continue;
            }
            let Some((j, c, sign)) = limit(p, i) else {
                continue;
            };

            if !loads[j] {
                continue;
            }

            let mut link = None;

            for (k, v) in entries(p, i).filter(|&(k, _)| k != j) {
                let x = gates[k]?;

                if sign * v != c
                    || link.replace(x).is_some_and(|prior| prior != x)
                    || flow[k].replace(endpoint[x]?).is_some()
                {
                    return None;
                }
            }

            let x = link?;

            if std::mem::replace(&mut covered[x], true) {
                return None;
            }
            let (s, t) = endpoint[x]?;
            self.columns.load[s][t] = j as u16;
        }

        if covered.iter().filter(|&&b| b).count() != n * (n - 1) {
            return None;
        }

        // One commodity per source. At each other vertex, all incoming
        // links carry its traffic. Only a return to the source is absent.
        let mut seen = [[false; N]; N];

        let mut received = vec![false; p.num_vars()];

        let mut owner = vec![None; p.num_vars()];

        for i in 0..p.num_rows() {
            let b = p.row_bounds();

            if b.lower()[i] != b.upper()[i]
                || a.row(i).0.len() != 2 * n - 3
                || !entries(p, i).all(|(j, _)| flow[j].is_some())
            {
                continue;
            }
            let rhs = b.upper()[i];
            let sign = if entries(p, i).filter(|&(_, v)| v == 1.).count() == n - 1 {
                1.
            } else {
                -1.
            };

            if !(0.0..=1e6).contains(&(sign * rhs)) || rhs.fract() != 0. {
                return None;
            }

            let mut vtx = None;
            let (mut into, mut out) = (0u16, 0u16);

            for (j, w) in entries(p, i) {
                let (s, t) = flow[j]?;
                let local = if w == sign {
                    if std::mem::replace(&mut received[j], true) {
                        return None;
                    }

                    into |= 1 << s;
                    t
                } else if w == -sign {
                    out |= 1 << t;
                    s
                } else {
                    return None;
                };

                if vtx.replace(local).is_some_and(|prev| prev != local) {
                    return None;
                }
            }

            let t = vtx?;

            if into.count_ones() as usize != n - 1 || out.count_ones() as usize != n - 2 {
                return None;
            }
            let s = (into ^ out).trailing_zeros() as usize;

            if std::mem::replace(&mut seen[s][t], true) {
                return None;
            }
            self.demand[s][t] = (sign * rhs) as u32;

            for (j, _) in entries(p, i) {
                if owner[j].replace(s).is_some_and(|k| k != s) {
                    return None;
                }
                let (u, v) = flow[j]?;
                self.columns.flow[s][u][v] = j as u16;
            }
        }

        (seen.iter().flatten().filter(|&&v| v).count() == n * (n - 1)).then_some(())
    }
}
