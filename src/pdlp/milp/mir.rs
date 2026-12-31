//! Mixed-integer rounding on input rows and reconstructed tableau equations.
//! Floating-point values guide separation, never the validity of a cut.

use super::super::{Backend, BasisStatus, Solver};
use super::copy_prefix;
use crate::{Bounds, Csr, Problem};

mod aggregate;
mod cover;
mod demand;
mod flow;
pub(super) mod half;
mod implied;
mod lots;
mod periodic;

pub(super) type Cut = ((Vec<u32>, Vec<f64>), f64);

const LIMIT: f64 = 1048576.;

fn small(v: f64) -> bool {
    v.abs() <= LIMIT && v.fract() == 0.
}

// Translate each variable to its distance from a finite integral endpoint.
// With denominator d and remainder r, multiply the MIR cut by d-r.
// Continuous terms with positive coefficient can only tighten the source.
fn round(
    p: &Problem,
    integer: &[bool],
    x: &[f64],
    coefficients: &mut [i128],
    (mut rhs, d): (i128, i128),
    width: usize,
    ends: &mut Vec<(usize, i128, i128)>,
) -> Option<Cut> {
    let n = p.num_vars();

    ends.clear();

    for (j, c) in coefficients.iter_mut().enumerate() {
        if *c == 0 {
            continue;
        }

        let (bounds, k, v) = if j < n {
            (p.var_bounds(), j, x[j])
        } else {
            (p.row_bounds(), j - n, p.constraints().row_dot(j - n, x))
        };
        let (l, u) = (bounds.lower()[k], bounds.upper()[k]);
        let (b, s) = if small(l) && (!small(u) || v - l <= u - v) {
            (l, 1)
        } else if small(u) {
            (u, -1)
        } else {
            return None;
        };

        let b = b as i128;
        rhs -= *c * b;

        if l == u {
            *c = 0;
            continue;
        }

        *c *= s;
        ends.push((j, b, s));
    }

    let r = rhs.rem_euclid(d);

    if r == 0 {
        return None;
    }
    rhs = rhs.div_euclid(d) * (d - r);

    // Zero and fixed terms have no distance left to round.
    for &(j, b, s) in ends.iter() {
        let a = &mut coefficients[j];
        let value = if integer[j] {
            a.div_euclid(d) * (d - r) + (a.rem_euclid(d) - r).max(0)
        } else {
            (*a).min(0)
        };
        *a = s * value;
        rhs += *a * b;
    }

    // Eliminate activity variables by exact substitution. With <=2^20
    // entries and inputs, endpoints and multipliers bounded by 2^20,
    // both scatter passes and the translations stay below 2^103.
    for i in 0..coefficients.len() - n {
        let c = coefficients[n + i];

        if c != 0 {
            let (js, vs) = p.constraints().row(i);

            for (&j, &v) in js.iter().zip(vs) {
                coefficients[j as usize] += c * v as i128;
            }
        }
    }

    if rhs.abs() > 1 << 50 {
        return None;
    }
    let mut violation = -(rhs as f64);
    let mut largest = 1f64;
    let mut count = 0;

    for (j, &c) in coefficients[..n].iter().enumerate() {
        if c == 0 {
            continue;
        }
        if c.abs() > 1 << 40 {
            return None;
        }
        largest = largest.max((c as f64).abs());
        count += 1;

        if count > width {
            return None;
        }

        violation += c as f64 * x[j];
    }
    if count == 0 || violation <= 1e-6 * largest {
        return None;
    }

    // Most identities fail the width or violation check. Reserve
    // exactly once for each surviving column and value array.
    let mut js = Vec::with_capacity(count);
    let mut vs = Vec::with_capacity(count);

    for (j, &c) in coefficients[..n].iter().enumerate() {
        if c != 0 {
            js.push(j as u32);
            vs.push(c as f64);
        }
    }
    Some(((js, vs), rhs as f64))
}

/// Root separation rounds continue while the LP objective still rises.
pub(super) struct Rounds {
    left: usize,
    first: f64,
    last: f64,
    stalls: usize,
    done: bool,
}

impl Rounds {
    const LIMIT: usize = 50;
    // A round stalls when it adds less than this share of the total gain.
    const SHARE: f64 = 1e-3;
    const STALLS: usize = 3;

    pub(super) fn new(enabled: bool) -> Self {
        Self {
            left: if enabled { Self::LIMIT } else { 0 },
            first: f64::NEG_INFINITY,
            last: f64::NEG_INFINITY,
            stalls: 0,
            done: false,
        }
    }

    /// Records the root objective, minimized, and reports whether to separate again.
    pub(super) fn proceed(&mut self, objective: f64) -> bool {
        if self.left == 0 {
            return false;
        }
        self.left -= 1;

        if self.first == f64::NEG_INFINITY {
            self.first = objective;
        }
        let total = (objective - self.first).max(1e-9 * objective.abs().max(1.));

        if objective - self.last > Self::SHARE * total {
            self.stalls = 0;
        } else {
            self.stalls += 1;
        }
        self.last = objective;
        self.stalls < Self::STALLS
    }

    /// Ends separation, and reports whether it ran and has just ended.
    pub(super) fn stop(&mut self) -> bool {
        self.left = 0;
        self.first > f64::NEG_INFINITY && !std::mem::replace(&mut self.done, true)
    }
}

/// Removes appended cuts whose activities are basic. They
/// have zero prices, so the LP optimum and its basis stay the same.
pub(super) fn prune(solver: &mut Solver, rows: usize) -> Option<()> {
    let Backend::Simplex(simplex) = &solver.backend else {
        return None;
    };

    let p = solver.problem();
    let sides = simplex.basis().1;

    if !sides.get(rows..)?.contains(&BasisStatus::Basic) {
        return None;
    }

    let a = p.constraints();
    let mut height = p.num_rows();
    let mut entries = a.nnz();

    let mut keep = vec![true; height];

    for (i, &side) in sides.iter().enumerate().skip(rows) {
        if side == BasisStatus::Basic {
            keep[i] = false;
            height -= 1;
            entries -= a.row(i).0.len();
        }
    }

    // The source rows form an unchanged prefix. Copy it once and
    // reserve exactly enough space for the retained cuts.
    let first = a.row_ptr()[rows] as usize;
    let mut ptr = copy_prefix(&a.row_ptr()[..=rows], height + 1);
    let mut indices = copy_prefix(&a.col_idx()[..first], entries);
    let mut values = copy_prefix(&a.values()[..first], entries);
    let mut lower = copy_prefix(&p.row_bounds().lower()[..rows], height);
    let mut upper = copy_prefix(&p.row_bounds().upper()[..rows], height);

    for i in (rows..p.num_rows()).filter(|&i| keep[i]) {
        let (js, vs) = a.row(i);
        indices.extend_from_slice(js);
        values.extend_from_slice(vs);
        ptr.push(u32::try_from(indices.len()).ok()?);
        lower.push(p.row_bounds().lower()[i]);
        upper.push(p.row_bounds().upper()[i]);
    }
    let matrix = Csr::from_raw_parts(height, p.num_vars(), ptr, indices, values).ok()?;
    super::revise_rows(solver, matrix, Bounds::new(lower, upper).ok()?, Some(&keep))
}

// Cuts per round, and the largest cosine between two of them.
const ROUND: usize = 100;
const PARALLEL: f64 = 0.9;

// Keep every exact cut, then add the most efficacious candidates that are
// not nearly parallel to a cut taken. Each separator checks violation.
fn select(x: &[f64], mut chosen: Vec<Cut>, candidates: Vec<Cut>) -> Vec<Cut> {
    if candidates.is_empty() {
        return chosen;
    }

    let norm = |vs: &[f64]| vs.iter().map(|v| v * v).sum::<f64>().sqrt();
    let mut scored: Vec<_> = candidates
        .into_iter()
        .map(|cut| {
            let ((js, vs), b) = &cut;
            let activity: f64 = js.iter().zip(vs).map(|(&j, v)| v * x[j as usize]).sum();

            ((activity - b) / norm(vs), cut)
        })
        .collect();
    scored.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut dense = vec![0.; x.len()];

    for (_, cut) in scored {
        if chosen.len() == ROUND {
            break;
        }

        let ((js, vs), _) = &cut;
        let size = norm(vs);

        for (&j, &v) in js.iter().zip(vs) {
            dense[j as usize] = v / size;
        }

        let parallel = chosen.iter().any(|((ks, ws), _)| {
            ks.iter()
                .zip(ws)
                .map(|(&k, w)| w * dense[k as usize])
                .sum::<f64>()
                / norm(ws)
                > PARALLEL
        });

        for &j in js {
            dense[j as usize] = 0.;
        }

        if !parallel {
            chosen.push(cut);
        }
    }

    chosen
}

// Row and tableau trials share their temporary coefficient, endpoint
// and price storage. Release those buffers before aggregating more rows.
fn rounded(
    p: &Problem,
    simplex: &super::super::simplex::Simplex,
    ids: &[usize],
    x: &[f64],
    rows: usize,
    width: usize,
    stop: &impl Fn() -> bool,
) -> Option<(Vec<Cut>, Vec<bool>)> {
    let (n, m) = (p.num_vars(), p.num_rows());
    let a = p.constraints();
    let exact: Vec<bool> = (0..m)
        .map(|i| a.row(i).1.iter().copied().all(small))
        .collect();

    let mut integer = vec![false; n + m];

    for &j in ids {
        integer[j] = true;
    }

    for i in 0..m {
        integer[n + i] = exact[i] && a.row(i).0.iter().all(|&j| integer[j as usize]);
    }

    let mut coefficients = Vec::new();
    let mut ends = Vec::new();
    let mut cuts = Vec::new();
    let mut add = |cut: Cut| {
        if !cuts.contains(&cut) {
            cuts.push(cut);
        }
        cuts.len() >= 8
    };

    // Single-row MIR on non-unit coefficients. Try divisors near the
    // largest integer coefficient on each side of the row.
    let bounds = p.row_bounds();
    let mut trials = 0;

    // On subsequent pure integer rounds keep the source prefix fixed
    // so changes of basis do not promote late cuts into the row budget.
    let fixed_prefix = m > rows && simplex.retains_pricing();

    'rows: for i in (0..m).filter(|&i| exact[i]) {
        let (js, vs) = a.row(i);
        // Feasible integral projections need no dense rounding. Only
        // count them against the budget when preserving row order.
        let fractional = js
            .iter()
            .any(|&j| integer[j as usize] && x[j as usize].fract() != 0.);

        if !fractional && !fixed_prefix {
            continue;
        }

        let d = vs.iter().map(|v| v.abs() as i128).max().unwrap_or(0);

        if d <= 1 {
            continue;
        }

        for (b, s) in [(bounds.upper()[i], 1), (-bounds.lower()[i], -1)] {
            if !small(b) {
                continue;
            }

            if trials >= 64 || stop() {
                break 'rows;
            }
            trials += 1;

            if !fractional {
                continue;
            }

            coefficients.clear();
            coefficients.resize(n, 0);

            for (&j, &v) in js.iter().zip(vs) {
                coefficients[j as usize] = s * v as i128;
            }
            if let Some(cut) = round(
                p,
                &integer,
                x,
                &mut coefficients,
                (b as i128, d),
                width,
                &mut ends,
            ) && add(cut)
            {
                // All eight exact cut slots are occupied. Tableau
                // separation cannot replace an accepted input row.
                integer.truncate(n);
                return Some((cuts, integer));
            }
        }
    }

    // A rounded row of B^-1 provides integer multipliers for an exact
    // identity sum_i q_i (A_i x - activity_i) = 0 over rows with small
    // integer coefficients. Applying MIR to the identity yields a Gomory
    // mixed-integer cut for a fractional basic.
    let distance = |j: usize| (x[j].round() - x[j]).abs();
    let mut fractional: Vec<_> = ids
        .iter()
        .copied()
        .filter(|&j| distance(j) > 1e-5)
        .collect();
    fractional.sort_by(|&j, &k| distance(k).total_cmp(&distance(j)));

    let mut prices = Vec::new();

    for j in fractional.into_iter().take(16) {
        if stop() {
            return None;
        }

        if simplex.tableau(j, &mut prices).is_none() {
            continue;
        }

        coefficients.clear();
        coefficients.resize(n + m, 0);

        for (i, &v) in prices.iter().enumerate() {
            let q = (v * 4096.).round().clamp(-LIMIT, LIMIT) as i128;

            if q == 0 || !exact[i] {
                continue;
            }
            coefficients[n + i] = -q;
            let (js, vs) = a.row(i);

            for (&j, &v) in js.iter().zip(vs) {
                coefficients[j as usize] += q * v as i128;
            }
        }
        if let Some(cut) = round(
            p,
            &integer,
            x,
            &mut coefficients,
            (0, 4096),
            width,
            &mut ends,
        ) && add(cut)
        {
            break;
        }
    }

    integer.truncate(n);
    Some((cuts, integer))
}

/// Adds cuts violated by x. Exact MIR uses rows with small integer
/// coefficients. Complemented MIR aggregates the first rows rows.
pub(super) fn separate(
    solver: &mut Solver,
    ids: &[usize],
    x: &[f64],
    rows: usize,
    sparse: bool,
    stop: impl Fn() -> bool,
) -> Option<()> {
    let Backend::Simplex(simplex) = &solver.backend else {
        return None;
    };

    let p = solver.problem();
    let (n, m) = (p.num_vars(), p.num_rows());
    let a = p.constraints();

    if n > 20000 || m > 4096 || a.nnz() > 500_000 || stop() {
        return None;
    }

    // A dense tableau row can connect many otherwise independent
    // routes and increase fill at every reoptimization. Limit these
    // cut slots to four times the average row width on coupled loads.
    let width = if sparse {
        (4 * a.nnz() / m.max(1)).max(1)
    } else {
        usize::MAX
    };

    let (cuts, integer) = rounded(p, simplex, ids, x, rows, width, &stop)?;
    let mut candidates = aggregate::candidates(p, &integer, x, rows, &stop);

    if !stop() {
        candidates.extend(lots::candidates(p, &integer, x, rows, &stop));
    }

    if !stop() {
        candidates.extend(periodic::candidates(p, &integer, x, rows, &stop));
    }

    if !stop() {
        candidates.extend(flow::candidates(p, &integer, x, rows, &stop));
    }

    // Keep the first choice of cuts when rounding already made progress.
    if cuts.is_empty() && !stop() {
        candidates.extend(demand::candidates(p, &integer, x, rows, &stop));
    }

    // Many similar two-column cuts can crowd out useful MIR cuts.
    // Try implied bounds, then lifted covers, when separation stalls.
    if cuts.is_empty() && candidates.is_empty() && !stop() {
        candidates = implied::candidates(p, &integer, x, rows, &stop);
    }
    if cuts.is_empty() && candidates.is_empty() && !stop() {
        candidates = cover::candidates(p, &integer, x, rows, &stop);
    }

    super::partition::append_many(solver, select(x, cuts, candidates))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, Settings, Status};

    #[test]
    fn skipping_a_wide_identity_leaves_a_slot_for_the_next_cut() {
        let p = Problem::maximize(
            vec![1.; 3],
            Csr::from_triplets(2, 3, [(0, 0, 2.), (0, 1, 2.), (1, 2, 2.)]).unwrap(),
            Bounds::at_most(vec![3., 1.]).unwrap(),
            Bounds::nonnegative(3),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        let Backend::Simplex(simplex) = &solver.backend else {
            unreachable!()
        };

        for width in [1, 2] {
            let (cuts, _) = rounded(&p, simplex, &[0, 1, 2], &root.x, 2, width, &|| false).unwrap();
            assert!(cuts.iter().any(|c| c.0.0 == [2]));
            assert_eq!(cuts.iter().any(|c| c.0.0 == [0, 1]), width == 2);
            assert!(cuts.iter().all(|c| c.0.0.len() <= width));
        }
    }

    #[test]
    fn full_input_round_stops_before_reading_any_tableau_rows() {
        let n = 9;
        let problem = Problem::maximize(
            vec![1.; n],
            Csr::from_triplets(n, n, (0..n).map(|j| (j, j, 2.))).unwrap(),
            Bounds::at_most(vec![1.; n]).unwrap(),
            Bounds::nonnegative(n),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&problem, Settings::default()).unwrap();
        let root = solver.solve();
        let Backend::Simplex(simplex) = &solver.backend else {
            unreachable!()
        };

        let ids: Vec<_> = (0..n - 1).collect();
        let remaining = std::cell::Cell::new(8_usize);
        let stop = || {
            let left = remaining.get();
            remaining.set(left.saturating_sub(1));
            left == 0
        };

        // Eight distinct input rows fill the round. A further trial
        // would observe the stop and discard the complete set of cuts.
        let (cuts, integer) =
            rounded(&problem, simplex, &ids, &root.x, n, usize::MAX, &stop).unwrap();
        assert_eq!(
            integer,
            [true, true, true, true, true, true, true, true, false]
        );
        assert_eq!(cuts.len(), 8);

        for (i, ((cols, values), rhs)) in cuts.into_iter().enumerate() {
            assert_eq!(cols, [i as u32]);
            assert_eq!(values, [1.]);
            assert_eq!(rhs, 0.);
        }
    }

    #[test]
    fn reoptimize_after_repeated_additions_and_deletions_of_cut_rows() {
        let p = Problem::maximize(
            vec![1., 2.],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)]).unwrap(),
            Bounds::at_most(vec![1.5]).unwrap(),
            Bounds::new(vec![0.; 2], vec![1.; 2]).unwrap(),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        assert_eq!(solver.solve().objective, -0.5);

        for extras in [1, 128, 3, 2048, 70] {
            let mut cuts = vec![((vec![0, 1], vec![2., 2.]), 2.)];
            cuts.extend((0..extras).map(|k| ((vec![k % 2], vec![1.]), 3.)));
            super::super::partition::append_many(&mut solver, cuts).unwrap();
            let grown = solver.solve();
            assert_eq!(grown.status, Status::Optimal);
            assert_eq!(grown.objective, -1.);
            assert_eq!(grown.x, [0., 1.]);
            prune(&mut solver, 1).unwrap();
            assert_eq!(solver.problem().num_rows(), 2);
            assert_eq!(solver.problem().constraints().row_ptr(), &[0, 2, 4]);
            assert_eq!(solver.problem().constraints().values(), &[1., 1., 2., 2.]);
            assert_eq!(solver.problem().row_bounds().upper(), &[1.5, 2.]);
            assert!(prune(&mut solver, 1).is_none());
            let shrunk = solver.solve();
            assert_eq!(shrunk.status, Status::Optimal);
            assert_eq!(shrunk.objective, grown.objective);
            assert_eq!(shrunk.x, grown.x);
        }

        let old = solver.problem().clone();
        let bad = vec![((vec![0], vec![f64::NAN]), 1.)];
        assert!(super::super::partition::append_many(&mut solver, bad).is_none());
        assert_eq!(solver.problem(), &old);
        assert_eq!(solver.solve().objective, -1.);
    }

    #[test]
    fn rounding_skips_absent_columns_and_accounts_for_fixed_terms() {
        let p = Problem::minimize(
            vec![0.; 4],
            Csr::from_triplets(1, 4, [(0, 1, 1.)]).unwrap(),
            Bounds::new(vec![0.], vec![10.]).unwrap(),
            Bounds::new(
                vec![f64::NEG_INFINITY, 0., f64::NEG_INFINITY, 1.],
                vec![f64::INFINITY, 10., f64::INFINITY, 1.],
            )
            .unwrap(),
        )
        .unwrap();

        // Both the column and its row activity represent 2x + 1 <= 16.
        // Translating from the upper endpoint and rounding gives x <= 7.
        let integer = [false, true, false, true, true];
        let x = [0., 7.5, 0., 1.];

        let mut ends = Vec::new();

        for mut row in [vec![0, 2, 0, 1], vec![0, 0, 0, 1, 2]] {
            let cut = round(&p, &integer, &x, &mut row, (16, 2), usize::MAX, &mut ends);
            assert_eq!(cut, Some(((vec![1], vec![1.]), 7.)));
        }
    }

    #[test]
    fn linked_period_counts_impose_a_minimum_wait_before_branching() {
        // The signed sum of three waits is 3 modulo 6. Each pair of
        // equations admits zero waits, so the bound needs all three.
        let p = Problem::minimize(
            vec![0., 0., 1., 1., 1., 0., 0.],
            Csr::from_triplets(
                3,
                7,
                [
                    (0, 0, 1.),
                    (0, 2, 1.),
                    (0, 5, -6.),
                    (1, 0, -1.),
                    (1, 1, 1.),
                    (1, 3, 1.),
                    (2, 1, 1.),
                    (2, 4, 1.),
                    (2, 6, -6.),
                ],
            )
            .unwrap(),
            Bounds::equal_to(vec![-1., 0., -4.]).unwrap(),
            Bounds::new(vec![0.; 7], vec![5., 5., 5., 5., 5., 2., 2.]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert_eq!(root.objective, 0.);
        separate(&mut solver, &[5, 6], &root.x, 3, false, || false).unwrap();
        let lp = solver.solve();
        assert_eq!(lp.status, Status::Optimal);
        assert!((lp.objective - 3.).abs() < 1e-8, "got {}", lp.objective);
    }

    #[test]
    fn tableau_cuts_close_an_odd_cycle_without_rounding_the_lp_solution() {
        let p = Problem::maximize(
            vec![1.; 3],
            Csr::from_triplets(
                3,
                3,
                (0..3).flat_map(|i| [(i, i, 1.), (i, (i + 1) % 3, 1.)]),
            )
            .unwrap(),
            Bounds::at_most(vec![1.; 3]).unwrap(),
            Bounds::new(vec![0.; 3], vec![1.; 3]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert_eq!(root.objective, 1.5);
        separate(&mut solver, &[0, 1, 2], &root.x, 3, false, || false).unwrap();
        let lp = solver.solve();
        assert_eq!(lp.status, Status::Optimal);
        assert_eq!(lp.objective, 1.);
    }

    #[test]
    fn integral_projections_do_not_exhaust_the_row_cut_budget() {
        // A tight integral prefix fills both row budgets. Sixteen
        // half integers take all tableau positions ahead of x = 1/4.
        let mut upper = vec![2.; 2000];
        upper.push(1.);
        upper.extend([0.5; 16]);
        let m = upper.len();
        let entries = (0..2000)
            .map(|i| (i, 0, 2.))
            .chain([(2000, 1, 4.)])
            .chain((0..16).map(|i| (2001 + i, 2 + i, 1.)));

        let p = Problem::maximize(
            vec![1.; 18],
            Csr::from_triplets(m, 18, entries).unwrap(),
            Bounds::at_most(upper).unwrap(),
            Bounds::nonnegative(18),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert_eq!(root.x[1], 0.25);

        let ids = (0..18).collect::<Vec<_>>();
        separate(&mut solver, &ids, &root.x, m - 1, false, || false).unwrap();
        assert_eq!(solver.solve().x[1], 0.);

        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();

        let Backend::Simplex(simplex) = &mut solver.backend else {
            unreachable!()
        };
        simplex.retain_pricing();

        // With a previously appended row, keep the prefix fixed.
        assert!(separate(&mut solver, &ids, &root.x, m - 1, false, || false).is_none());

        separate(&mut solver, &ids, &root.x, m, false, || false).unwrap();
        let lp = solver.solve();
        assert_eq!(lp.status, Status::Optimal);
        assert_eq!(lp.x[1], 0.);
    }

    #[test]
    fn negative_half_integers_get_tableau_cuts_before_smaller_positive_fractions() {
        // The first sixteen columns would exhaust the tableau budget.
        // The three negative columns form a translated odd cycle.
        let mut entries: Vec<_> = (0..16).map(|i| (i, i, 1.)).collect();

        for i in 0..3 {
            entries.push((16 + i, 16 + i, 1.));
            entries.push((16 + i, 16 + (i + 1) % 3, 1.));
        }

        let mut upper = vec![0.25; 16];
        upper.extend([-1.; 3]);
        let p = Problem::maximize(
            vec![1.; 19],
            Csr::from_triplets(19, 19, entries).unwrap(),
            Bounds::at_most(upper).unwrap(),
            Bounds::new(vec![-1.; 19], vec![1.; 19]).unwrap(),
        )
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert_eq!(&root.x[16..], &[-0.5; 3]);
        let ids = (0..19).collect::<Vec<_>>();
        separate(&mut solver, &ids, &root.x, 19, false, || false).unwrap();
        let lp = solver.solve();
        assert_eq!(lp.status, Status::Optimal);
        assert!(lp.x[16..].iter().sum::<f64>() <= -2.);
    }

    #[test]
    fn scaled_pentagon_with_continuous_slack_closes_at_the_root() {
        // With t = 1 each row limits two adjacent choices to one.
        // Choice 0 is 1 - x[0]. The five choices can total at most two.
        let mut entries = Vec::new();
        let mut upper = vec![0.25; 5];

        for (i, bound) in upper.iter_mut().enumerate() {
            for j in [i, (i + 1) % 5] {
                if j == 0 {
                    *bound -= 0.5;
                }
                entries.push((i, j, if j == 0 { -0.5 } else { 0.5 }));
            }
            entries.push((i, 5, -0.25));
        }

        let p = Problem::maximize(
            vec![-1., 1., 1., 1., 1., 0.],
            Csr::from_triplets(5, 6, entries).unwrap(),
            Bounds::at_most(upper).unwrap(),
            Bounds::new(vec![0.; 6], vec![1.; 6]).unwrap(),
        )
        .unwrap()
        .with_offset(1.)
        .unwrap();
        let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
        let root = solver.solve();
        assert_eq!(root.objective, 2.5);
        separate(&mut solver, &[0, 1, 2, 3, 4], &root.x, 5, false, || false).unwrap();
        let lp = solver.solve();
        assert_eq!(lp.status, Status::Optimal);
        assert_eq!(lp.objective, 2.);
    }

    #[test]
    fn signed_mir_preserves_continuous_endpoints_and_every_integer_slice() {
        let p = Problem::minimize(
            vec![0.; 3],
            Csr::from_triplets(1, 3, [(0, 0, 4.), (0, 1, -3.), (0, 2, -1.)]).unwrap(),
            Bounds::at_most(vec![5.]).unwrap(),
            Bounds::new(vec![-2., -2., 0.], vec![4., 4., 8.]).unwrap(),
        )
        .unwrap();
        let ((js, vs), b) = round(
            &p,
            &[true, true, false],
            &[1.25, 0., 0.],
            &mut [4, -3, -1],
            (5, 4),
            usize::MAX,
            &mut Vec::new(),
        )
        .unwrap();

        for i in -2..=4 {
            for j in -2..=4 {
                for z in [(4 * i - 3 * j - 5).max(0), 8] {
                    if z <= 8 && 4 * i - 3 * j - z <= 5 {
                        let x = [i as f64, j as f64, z as f64];
                        assert!(
                            js.iter()
                                .zip(&vs)
                                .map(|(&k, &c)| c * x[k as usize])
                                .sum::<f64>()
                                <= b
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn seeded_cuts_preserve_all_mixed_integer_slices() {
        // Each binary assignment leaves one continuous interval. Checking
        // both endpoints proves a linear cut holds throughout that slice.
        let mut seed = 2843_u32;
        let mut draw = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            f64::from((seed >> 16) % 11) - 5.
        };

        let mut checked = 0;

        for _ in 0..256 {
            let values = (0..30).map(|k| (k / 6, k % 6, draw())).collect::<Vec<_>>();
            let p = Problem::minimize(
                (0..6).map(|_| draw()).collect(),
                Csr::from_triplets(5, 6, values).unwrap(),
                Bounds::at_most((0..5).map(|_| draw().abs()).collect()).unwrap(),
                Bounds::new(vec![0., 0., 0., 0., 0., -2.], vec![1., 1., 1., 1., 1., 3.]).unwrap(),
            )
            .unwrap();
            let mut solver = Solver::new_simplex(&p, Settings::default()).unwrap();
            let root = solver.solve();
            assert_eq!(root.status, Status::Optimal);
            let Some(()) = separate(&mut solver, &[0, 1, 2, 3, 4], &root.x, 5, false, || false)
            else {
                continue;
            };
            let q = solver.problem();
            assert!(q.num_rows() <= p.num_rows() + ROUND);

            for mask in 0..32_u32 {
                let mut x = [0.; 6];

                for (j, v) in x[..5].iter_mut().enumerate() {
                    *v = f64::from(mask >> j & 1);
                }

                let (mut lo, mut hi) = (-2_f64, 3_f64);

                for i in 0..p.num_rows() {
                    let rhs = p.row_bounds().upper()[i] - p.constraints().row_dot(i, &x);
                    let a = p.constraints().row_dot(i, &[0., 0., 0., 0., 0., 1.]);

                    if a < 0. {
                        lo = lo.max(rhs / a);
                    } else if a > 0. {
                        hi = hi.min(rhs / a);
                    } else if rhs < 0. {
                        hi = f64::NEG_INFINITY;
                    }
                }
                if lo > hi {
                    continue;
                }

                for z in [lo, hi] {
                    x[5] = z;

                    for i in p.num_rows()..q.num_rows() {
                        let rhs = q.row_bounds().upper()[i];
                        assert!(
                            q.constraints().row_dot(i, &x) <= rhs + 1e-7,
                            "mask {mask}, z {z}, cut {i}"
                        );
                        checked += 1;
                    }
                }
            }
        }
        assert!(checked > 1000);
    }
}
