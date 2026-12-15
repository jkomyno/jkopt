//! A Golomb ruler has strictly increasing integer marks starting at
//! zero, with distinct positive pairwise differences. The lower bound
//! applies only after recovering every required disequality.

use super::{Incumbent, Indicator, Problem, complete, verify};
use std::collections::BTreeSet;

type Form = [i32; 9];

fn difference(a: Form, b: Form) -> Form {
    std::array::from_fn(|i| a[i] - b[i])
}

// A mark or an explicit difference of two marks can appear in a
// comparison. Expand either spelling in the same mark coordinates.
fn expressions(p: &Problem, marks: &[usize]) -> Vec<Option<Form>> {
    let mut forms = vec![None; p.num_vars()];

    for (i, &j) in marks.iter().enumerate() {
        let mut unit = [0; 9];
        unit[i] = 1;
        forms[j] = Some(unit);
    }

    let rows = p.row_bounds();

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);

        if cols.len() != 3
            || rows.lower()[i] != 0.
            || rows.upper()[i] != 0.
            || v.iter().any(|c| c.abs() != 1.)
        {
            continue;
        }

        let Some(k) = cols.iter().position(|&x| !marks.contains(&(x as usize))) else {
            continue;
        };
        let a = (k + 1) % 3;
        let b = (k + 2) % 3;

        if let Some(x) = marks.iter().position(|&j| j == cols[a] as usize)
            && let Some(y) = marks.iter().position(|&j| j == cols[b] as usize)
        {
            let mut form = [0; 9];
            form[x] = (-v[a] * v[k]) as i32;
            form[y] = (-v[b] * v[k]) as i32;
            forms[cols[k] as usize] = Some(form);
        }
    }

    forms
}

fn forced(p: &Problem, gates: &[Indicator], forms: &[Option<Form>]) -> Vec<Option<Form>> {
    let rows = p.row_bounds();

    let mut slack = vec![None; p.num_vars()];

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);

        if !(2..=5).contains(&cols.len())
            || rows.lower()[i] != -1.
            || rows.upper()[i] != -1.
            || v.iter().any(|c| c.abs() > 2. || c.fract() != 0.)
        {
            continue;
        }

        let Some(k) = cols.iter().position(|&x| forms[x as usize].is_none()) else {
            continue;
        };

        if v[k] != -1. {
            continue;
        }

        let mut form = [0; 9];
        let mut known = true;

        for (t, &j) in cols.iter().enumerate() {
            if t == k {
                continue;
            }

            let Some(x) = forms[j as usize] else {
                known = false;
                break;
            };

            for (c, a) in form.iter_mut().zip(x) {
                *c += a * v[t] as i32;
            }
        }

        if known {
            slack[cols[k] as usize] = Some(form);
        }
    }
    // A zero switch requires 1 + form <= 0. At form = 0 the
    // switch must therefore be one.
    let mut triggers = vec![None; p.num_vars()];

    for g in gates {
        let (cols, v) = p.constraints().row(g.row);

        if !g.value && g.upper == 0. && v == [1.] {
            triggers[g.column] = slack[cols[0] as usize];
        }
    }
    triggers
}

fn distinct(p: &Problem, gates: &[Indicator], marks: &[usize]) -> bool {
    let rows = p.row_bounds();
    let vars = p.var_bounds();
    let mut cap = vars.upper().to_vec();

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);

        if v.iter().all(|&a| a == 1.) && cols.iter().all(|&j| vars.lower()[j as usize] >= 0.) {
            for &j in cols {
                cap[j as usize] = cap[j as usize].min(rows.upper()[i]);
            }
        }
    }
    // If scale * z equals a capped column with cap < scale, z < 1.
    let mut below = vec![false; p.num_vars()];

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);

        if cols.len() != 2 || rows.lower()[i] != 0. || rows.upper()[i] != 0. {
            continue;
        }
        for k in 0..2 {
            if v[k] < 0. && v[1 - k] == 1. && cap[cols[1 - k] as usize] < -v[k] {
                below[cols[k] as usize] = true;
            }
        }
    }
    let triggers = forced(p, gates, &expressions(p, marks));
    let mut excluded = BTreeSet::new();

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);

        if cols.len() != 3 || rows.upper()[i] != 1. {
            continue;
        }

        let Some(k) = v.iter().position(|&c| c == -1.) else {
            continue;
        };
        let a = (k + 1) % 3;
        let b = (k + 2) % 3;

        // Both switches being one would require z >= 1.
        if v[a] == 1.
            && v[b] == 1.
            && below[cols[k] as usize]
            && let Some(x) = triggers[cols[a] as usize]
            && let Some(y) = triggers[cols[b] as usize]
            && x == y.map(|c| -c)
        {
            excluded.insert(x);
            excluded.insert(y);
        }
    }

    let mut positions = vec![[0; 9]];
    let mut distances = Vec::new();

    for i in 0..marks.len() {
        let mut pos = [0; 9];
        pos[i] = 1;

        for &prev in &positions {
            let d = difference(pos, prev);

            if distances
                .iter()
                .any(|&other| !excluded.contains(&difference(d, other)))
            {
                return false;
            }
            distances.push(d);
        }
        positions.push(pos);
    }
    true
}

fn place(
    marks: &mut [usize],
    k: usize,
    cap: usize,
    used: u128,
    budget: &mut usize,
    stop: &impl Fn() -> bool,
) -> Option<bool> {
    *budget = budget.checked_sub(1)?;

    if (*budget).is_multiple_of(256) && stop() {
        return None;
    }

    let left = marks.len() - k - 1;
    // Reserve the smallest unused distances for the remaining
    // consecutive gaps. At most 45 positive distances can be used.
    let mut gaps = !used & !1;
    let mut reserve = 0;

    for _ in 0..left {
        reserve += gaps.trailing_zeros() as usize;
        gaps &= gaps - 1;
    }
    let Some(end) = cap.checked_sub(reserve) else {
        return Some(false);
    };

    for x in marks[k - 1] + 1..=end {
        let mut taken = used;
        let mut valid = true;

        for &prev in &marks[..k] {
            let bit = 1_u128 << (x - prev);

            if taken & bit != 0 {
                valid = false;
                break;
            }
            taken |= bit;
        }
        if !valid {
            continue;
        }

        marks[k] = x;

        if left == 0 {
            // Reflection preserves all distances. Try the orientation
            // with the shorter end gap first.
            if x - marks[k - 1] > marks[1] {
                return Some(true);
            }
        } else if place(marks, k + 1, cap, taken, budget, stop)? {
            return Some(true);
        }
    }
    Some(false)
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    gates: &[Indicator],
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let cost = p.objective();
    let last = cost.iter().position(|&v| v != 0.)?;

    if cost[last] * p.sense().sign() != 1.
        || cost[last + 1..].iter().any(|&v| v != 0.)
        || p.offset() != 0.
    {
        return None;
    }
    let n = p.num_vars();
    let mut next = vec![None; n];

    let mut incoming = vec![false; n];

    let mut integer = vec![false; n];

    for &j in ids {
        integer[j] = true;
    }

    for i in 0..p.num_rows() {
        let (cols, v) = p.constraints().row(i);

        if cols.len() != 2
            || p.row_bounds().lower()[i].is_finite()
            || p.row_bounds().upper()[i] != -1.
            || v[0].abs() != 1.
            || v[1] != -v[0]
        {
            continue;
        }
        let k = usize::from(v[0] < 0.);
        let a = cols[k] as usize;
        let b = cols[1 - k] as usize;

        if next[a].replace(b).is_some() || std::mem::replace(&mut incoming[b], true) {
            return None;
        }
    }
    let mut lo = p.var_bounds().lower().to_vec();
    let mut hi = p.var_bounds().upper().to_vec();
    let mut budget = 2_000_000;
    let mut certified = None;

    for (first, &has_parent) in incoming.iter().enumerate() {
        if has_parent || next[first].is_none() {
            continue;
        }
        let mut chain = vec![first];
        let mut j = first;

        while let Some(k) = next[j] {
            chain.push(k);

            if chain.len() > 9 {
                return None;
            }

            j = k;
        }

        if lo[first] < 1.
            || !(1. ..=127.).contains(&hi[j])
            || chain.iter().any(|&j| !integer[j])
            || stop()
        {
            return None;
        }
        let mut marks = vec![0; chain.len() + 1];
        let cap = hi[j] as usize;

        if j == last {
            if !distinct(p, gates, &chain) {
                return None;
            }
            // Only a complete failure at a shorter span excludes it.
            // Exhaustion or cancellation abandons the entire attempt.
            for length in chain.len() * marks.len() / 2..=cap {
                if place(&mut marks, 1, length, 0, &mut budget, stop)? {
                    certified = Some(length);
                    break;
                }
            }
        } else if !place(&mut marks, 1, cap, 0, &mut budget, stop)? {
            return None;
        }
        for (&j, &v) in chain.iter().zip(&marks[1..]) {
            lo[j] = v as f64;
            hi[j] = lo[j];
        }
    }

    let length = certified?;

    complete(p, gates, &mut lo, &mut hi, stop)?;
    let point = verify(p, ids, gates, lo, 0.)?;
    (p.sense().sign() * point.objective == length as f64).then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp_with_indicators};

    fn example(cap: f64) -> (Problem, Vec<Indicator>, Vec<usize>) {
        let mut entries = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();
        let mut add = |terms: Vec<(usize, f64)>, l: f64, h: f64| {
            let i = lo.len();
            lo.push(l);
            hi.push(h);
            entries.extend(terms.into_iter().map(|(j, c)| (i, j, c)));

            i
        };

        let inf = f64::INFINITY;
        let mut variables = vec![1., 0.];
        let mut upper = vec![6., 6.];
        let mut ids = vec![0, 1];
        let mut gates = Vec::new();
        add(vec![(0, 1.), (1, -1.)], -inf, -1.);

        // With marks 0,a,b the distances are a, b and b-a.
        // Only the middle comparison rules out the shorter 0,1,2.
        for (i, (x, y)) in [(1., -1.), (2., -1.), (1., 0.)].into_iter().enumerate() {
            let z = variables.len();
            variables.extend([0., 0., 0., 0., -20., -20.]);
            upper.extend([1., 1., 1., 2., 20., 20.]);
            ids.extend(z..z + 3);
            add(vec![(z, 1.), (z + 1, 1.), (z + 2, -1.)], -inf, 1.);
            add(vec![(z + 2, -2.), (z + 3, 1.)], 0., 0.);
            add(vec![(z + 3, 1.)], -inf, if i == 1 { cap } else { 1. });

            for (k, s) in [1., -1.].into_iter().enumerate() {
                let aux = z + 4 + k;
                add(vec![(0, x * s), (1, y * s), (aux, -1.)], -1., -1.);
                let row = add(vec![(aux, 1.)], -inf, inf);
                gates.push(Indicator {
                    row,
                    column: z + k,
                    value: false,
                    lower: -inf,
                    upper: 0.,
                });
            }
        }
        let mut c = vec![0.; variables.len()];
        c[1] = 1.;
        let p = Problem::minimize(
            c,
            Csr::from_triplets(lo.len(), variables.len(), entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(variables, upper).unwrap(),
        )
        .unwrap();
        (p, gates, ids)
    }

    #[test]
    fn each_comparison_needs_both_switches_and_a_strict_cap() {
        let (p, mut gates, ids) = example(1.);
        let solve = |p, g: &[Indicator]| {
            solve_milp_with_indicators(p, &ids, g, Settings::default(), 100).unwrap()
        };
        let result = solve(&p, &gates);
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.best_bound, Some(3.));
        assert_eq!(result.nodes, 0);
        assert!(trial(&p, &ids, &gates, &|| true).is_none());
        let (loose, _, _) = example(2.);
        assert!(trial(&loose, &ids, &gates, &|| false).is_none());
        assert_eq!(solve(&loose, &gates).best_bound, Some(2.));
        gates.remove(2);
        assert!(trial(&p, &ids, &gates, &|| false).is_none());
        assert_eq!(solve(&p, &gates).best_bound, Some(2.));
    }

    #[test]
    fn interrupted_search_cannot_exclude_a_span() {
        let mut marks = [0; 5];
        assert_eq!(place(&mut marks, 1, 11, 0, &mut 1, &|| false), None);
        assert_eq!(
            place(&mut marks, 1, 10, 0, &mut 10000, &|| false),
            Some(false)
        );
        assert_eq!(
            place(&mut marks, 1, 11, 0, &mut 10000, &|| false),
            Some(true)
        );
    }

    #[test]
    fn every_small_span_matches_subset_enumeration() {
        for cap in 2..=16 {
            let mut possible = [false; 7];

            for bits in 0_u32..1 << cap {
                let count = bits.count_ones() as usize + 1;

                if !(3..=6).contains(&count) {
                    continue;
                }

                let marks = (0..=cap)
                    .filter(|&x| x == 0 || bits & (1 << (x - 1)) != 0)
                    .collect::<Vec<_>>();
                let distances = marks
                    .iter()
                    .enumerate()
                    .flat_map(|(i, &x)| marks[..i].iter().map(move |&y| x - y))
                    .collect::<BTreeSet<_>>();
                possible[count] |= distances.len() == count * (count - 1) / 2;
            }

            for (count, &expected) in possible.iter().enumerate().skip(3) {
                let mut marks = vec![0; count];
                assert_eq!(
                    place(&mut marks, 1, cap, 0, &mut 100_000, &|| false),
                    Some(expected),
                    "marks={count}, cap={cap}"
                );
            }
        }
    }
}
