//! Construct a feasible placement for a zero-cost packing model. Infer
//! edge lengths from disjunctive difference rows. All geometry is a
//! heuristic and only a point checked on the input model can escape.

use super::{Incumbent, Problem, candidate};
use std::collections::BTreeSet;

#[derive(Clone, Copy)]
struct Edge {
    width: i64,
    change: i64,
    rotation: Option<usize>,
    limit: i64,
}

struct Box3 {
    columns: [usize; 3],
    edges: [Edge; 3],
    kind: usize,
}

struct Placement {
    low: [i64; 3],
    high: [i64; 3],
}

fn number(x: f64) -> Option<i64> {
    (x.abs() <= 1_000_000. && x.fract() == 0.).then_some(x as i64)
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();
    let dimensions = n.checked_sub(ids.len())?;

    if !(6..=192).contains(&dimensions)
        || !dimensions.is_multiple_of(3)
        || ids.len() < 6
        || n > 16384
        || p.num_rows() > 32768
        || p.constraints().nnz() > 262144
        || p.objective().iter().any(|&c| c != 0.)
        || stop()
    {
        return None;
    }
    let mut integer = vec![false; n];

    for &j in ids {
        integer[j] = true;
    }

    let mut gate = vec![false; n];
    let mut groups = Vec::new();

    for (i, &upper) in p.row_bounds().upper().iter().enumerate() {
        let (cols, a) = p.constraints().row(i);

        if upper == 5.
            && cols.len() == 6
            && a.iter().all(|&v| v == 1.)
            && cols.iter().all(|&j| integer[j as usize])
        {
            for &j in cols {
                gate[j as usize] = true;
            }
            groups.push(cols);
        }
    }

    if groups.is_empty() {
        return None;
    }

    let mut edges = vec![None; n];

    let mut pair = vec![None; n];

    // A zero gate requires to - from >= width + change * rotation.
    for (i, &lower) in p.row_bounds().lower().iter().enumerate() {
        let (cols, a) = p.constraints().row(i);

        if !(3..=4).contains(&cols.len()) || !lower.is_finite() {
            continue;
        }

        let (mut from, mut to, mut switch) = (None, None, None);
        let mut edge = Edge {
            width: number(lower)?,
            change: 0,
            rotation: None,
            limit: 0,
        };

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if gate[j] {
                edge.limit = number(v)?;
                switch = Some(j);
            } else if integer[j] {
                edge.rotation = Some(j);
                edge.change = number(-v)?;
            } else if v == -1. {
                from = Some(j);
            } else if v == 1. {
                to = Some(j);
            }
        }
        if let Some(z) = switch {
            let (i, j) = (from?, to?);
            edges[i] = Some(edge);
            pair[z] = Some((i, j));
        }
    }

    let mut points = BTreeSet::new();

    for group in groups {
        let mut axes = BTreeSet::new();

        for &z in group {
            let (i, j) = pair[z as usize]?;
            axes.insert((i.min(j), i.max(j)));
        }
        let [(a, b), (c, d), (e, f)]: [_; 3] =
            axes.into_iter().collect::<Vec<_>>().try_into().ok()?;
        points.insert([a, c, e]);
        points.insert([b, d, f]);
    }
    if points.len() * 3 != dimensions {
        return None;
    }

    let mut boxes = Vec::new();
    let mut kinds = Vec::new();

    for columns in points {
        let [i, j, k] = columns;
        let edges = [edges[i]?, edges[j]?, edges[k]?];
        let shape = edges.map(|e| (e.width, e.change));
        let kind = kinds.iter().position(|s| s == &shape).unwrap_or_else(|| {
            kinds.push(shape);
            kinds.len() - 1
        });
        boxes.push(Box3 {
            columns,
            edges,
            kind,
        });
    }

    if kinds.len() > 5 {
        return None;
    }

    boxes.sort_by_key(|b| std::cmp::Reverse(b.edges.iter().map(|e| e.width).product::<i64>()));

    for mask in 0..1usize << kinds.len() {
        for axes in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            if stop() {
                return None;
            }

            if let Some(mut x) = place(&boxes, n, mask, axes) {
                for (z, link) in pair.iter().enumerate() {
                    if let Some((i, j)) = *link {
                        let edge = edges[i]?;
                        let width = edge.width as f64
                            + edge.change as f64 * edge.rotation.map_or(0., |r| x[r]);
                        x[z] = f64::from(x[j] - x[i] < width);
                    }
                }

                if let Some(point) = candidate(p, x, ids, 0.) {
                    return Some(point);
                }
            }
        }
    }
    None
}

fn place(boxes: &[Box3], n: usize, mask: usize, axes: [usize; 3]) -> Option<Vec<f64>> {
    let mut x = vec![0.; n];
    let mut corners = vec![[0; 3]];
    let mut placed = Vec::<Placement>::new();

    for b in boxes {
        let bit = ((mask >> b.kind) & 1) as i64;
        let size = b.edges.map(|e| e.width + e.change * bit);
        let index = corners
            .iter()
            .enumerate()
            .filter(|&(_, low)| {
                (0..3).all(|d| size[d] > 0 && low[d] + size[d] <= b.edges[d].limit)
                    && placed.iter().all(|other| {
                        (0..3).any(|d| low[d] >= other.high[d] || low[d] + size[d] <= other.low[d])
                    })
            })
            .min_by_key(|(_, low)| axes.map(|d| low[d]))?
            .0;
        let low = corners.swap_remove(index);
        let high = std::array::from_fn(|d| low[d] + size[d]);

        for d in 0..3 {
            x[b.columns[d]] = low[d] as f64;

            if let Some(r) = b.edges[d].rotation {
                x[r] = bit as f64;
            }

            let mut next = low;
            next[d] = high[d];
            corners.push(next);
        }

        placed.push(Placement { low, high });
    }

    Some(x)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    #[test]
    fn rotation_must_fit_and_obey_unrelated_rows() {
        // Two 3 by 1 by 1 boxes in a 2 by 3 by 1 container.
        // Coordinates are columns 0..6 and rotations are 6 and 7.
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();

        for i in 0..2 {
            for (d, (length, delta, limit)) in [(3., -2., 2.), (1., 2., 3.), (1., 0., 1.)]
                .into_iter()
                .enumerate()
            {
                let j = 2 * d + i;
                let r = lo.len();
                entries.extend([(r, j, 1.), (r, 6 + i, delta)]);
                lo.push(f64::NEG_INFINITY);
                hi.push(limit - length);
                entries.extend([
                    (r + 1, j, -1.),
                    (r + 1, 2 * d + 1 - i, 1.),
                    (r + 1, 6 + i, -delta),
                    (r + 1, 8 + j, limit),
                ]);
                lo.push(length);
                hi.push(f64::INFINITY);
            }
        }
        let group = lo.len();
        entries.extend((8..14).map(|j| (group, j, 1.)));
        lo.push(f64::NEG_INFINITY);
        hi.push(5.);
        entries.push((group + 1, 6, 1.));
        lo.push(f64::NEG_INFINITY);
        hi.push(1.);

        let ids = (6..14).collect::<Vec<_>>();
        let mut p = Problem::minimize(
            vec![0.; 14],
            Csr::from_triplets(lo.len(), 14, entries).unwrap(),
            Bounds::new(lo.clone(), hi.clone()).unwrap(),
            Bounds::new(vec![0.; 14], vec![1.; 14]).unwrap(),
        )
        .unwrap();

        let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.nodes, 0);
        let point = result.incumbent.unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(&point.x[6..8], &[1., 1.]);
        assert_eq!((point.x[0] - point.x[1]).abs(), 1.);
        hi[group + 1] = 0.;
        p.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
        assert!(solve(&p, &ids, || false).is_none());
    }
}
