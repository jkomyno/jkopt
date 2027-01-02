//! Recover a different feasible point when the nearest float to
//! an all-integer bill misses its equality. Only unfinished searches
//! may change the discrete assignment. All filters are heuristic.
//! The caller keeps its bound and checks the final gap separately.

use super::super::super::{
    Duration, Incumbent, Instant, Settings, certificate::activity_minus, take_candidate,
};
use super::{Problem, Singleton, total_column};
use crate::scalar::Dot;

const UP: u8 = 1;
const DOWN: u8 = 2;
// One byte per variable. Counts saturate at two for continuous
// columns. Only a private column can restore an individual row.
const INTEGER: u8 = 4;

fn slack(p: &Problem, flags: &[u8], i: usize) -> Option<Singleton> {
    let rows = p.row_bounds();

    if rows.lower()[i] != rows.upper()[i] {
        return None;
    }
    let (cols, a) = p.constraints().row(i);
    let k = cols.iter().position(|&j| flags[j as usize] == 1)?;

    Some(Singleton {
        row: i,
        column: cols[k] as usize,
        coefficient: a[k],
    })
}

// Filter both directions of every one-unit change in one row pass.
// A private slack can use its entire range to absorb the change.
fn filter(p: &Problem, flags: &mut [u8], i: usize, x: &[f64], tol: f64) {
    let (cols, a) = p.constraints().row(i);
    let rows = p.row_bounds();
    let mut dot = Dot::default();

    for (&j, &v) in cols.iter().zip(a) {
        dot.accumulate(v, x[j as usize]);
    }
    let mut lo = rows.lower()[i] - dot.value() - tol;
    let mut hi = rows.upper()[i] - dot.value() + tol;

    if let Some(s) = slack(p, flags, i) {
        let j = s.column;
        let l = s.coefficient * (x[j] - p.var_bounds().lower()[j]);
        let h = s.coefficient * (x[j] - p.var_bounds().upper()[j]);
        lo += l.min(h);
        hi += l.max(h);
    }

    for (&j, &v) in cols.iter().zip(a) {
        let slot = &mut flags[j as usize];

        if *slot > INTEGER {
            if v < lo || v > hi {
                *slot &= !UP;
            }

            if -v < lo || -v > hi {
                *slot &= !DOWN;
            }
        }
    }
}

fn eligible(p: &Problem, tol: f64) -> bool {
    tol > 0. && p.num_vars() <= 65536 && p.num_rows() <= 65536 && p.constraints().nnz() <= 1_000_000
}

// The sum of integer prices can fall between consecutive floats.
// Allow time to filter changes, restore slacks and check the original
// rows. Estimate those passes from measured setup time and keep at
// least seven eighths of the remaining budget for the search.
pub(in crate::pdlp::milp) fn search_time(
    p: &Problem,
    ids: &[usize],
    settings: &Settings,
    start: Instant,
) -> Option<Duration> {
    let deadline = settings.time_limit?;
    let tol = settings.tolerance.min(1e-8);
    let risk =
        eligible(p, tol) && super::coarse_total(p, ids, tol, &|| settings.expired(start)).is_some();

    let setup = start.elapsed();
    let left = deadline.saturating_sub(setup);

    Some(if risk {
        left - setup.saturating_mul(4).min(left / 8)
    } else {
        left
    })
}

pub(in crate::pdlp::milp) fn alternate(
    p: &Problem,
    ids: &[usize],
    mut x: Vec<f64>,
    tol: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let total = total_column(p)?;

    if stop() || !eligible(p, tol) {
        return None;
    }
    let rows = p.row_bounds();
    let vars = p.var_bounds();
    let (r, k) = (0..p.num_rows()).find_map(|r| {
        let k = p
            .constraints()
            .row(r)
            .0
            .binary_search(&(total as u32))
            .ok()?;
        Some((r, k))
    })?;

    if rows.lower()[r] != rows.upper()[r] {
        return None;
    }
    let (cols, a) = p.constraints().row(r);
    let pivot = a[k];
    // A scaled row must also meet the tolerance in the original
    // solver's normalized test.
    let scale = a.iter().fold(0.0_f64, |m, &v| m.max(v.abs()));
    let limit = tol * scale.min(1.);
    let miss = activity_minus(p, r, &x, rows.lower()[r]);

    if !miss.is_finite()
        || miss.abs() <= limit
        || miss.abs() > 2. * pivot.abs() * (x[total].abs().next_up() - x[total].abs())
    {
        return None;
    }

    let mut flags = vec![0u8; p.num_vars()];

    for &j in p.constraints().col_idx() {
        let slot = &mut flags[j as usize];
        *slot = (*slot + 1).min(2);
    }

    for &j in ids {
        let up = x[j] + 1.;
        let down = x[j] - 1.;
        flags[j] = INTEGER;

        if up - x[j] == 1. && up <= vars.upper()[j] {
            flags[j] |= UP;
        }
        if x[j] - down == 1. && down >= vars.lower()[j] {
            flags[j] |= DOWN;
        }
    }

    if flags[total] != 1
        || cols
            .iter()
            .any(|&j| j as usize != total && flags[j as usize] < INTEGER)
    {
        return None;
    }
    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        if i != r {
            filter(p, &mut flags, i, &x, tol);
        }
    }

    let rate = p.objective()[total];
    let sign = p.sense().sign();
    let mut best = f64::INFINITY;
    let mut choice = None;

    for (&j, &v) in cols.iter().zip(a) {
        let j = j as usize;

        if flags[j] <= INTEGER {
            continue;
        }

        for (dir, step) in [(UP, 1.), (DOWN, -1.)] {
            if flags[j] & dir == 0 {
                continue;
            }

            let delta = v * step;
            let mut bill = x[total] - delta / pivot;
            // Estimate the residual at the next price without
            // discarding low bits of the original equation.
            let error = |bill: f64| (bill - x[total]).mul_add(pivot, delta) + miss;
            bill -= error(bill) / pivot;
            let cost = rate.mul_add(bill, p.offset());

            if cost.is_finite() && sign * cost < best && error(bill).abs() <= limit {
                best = sign * cost;
                choice = Some((j, step, bill));
            }
        }
    }

    let (j, step, bill) = choice?;
    x[j] += step;
    x[total] = bill;

    for i in 0..p.num_rows() {
        if i % 256 == 0 && stop() {
            return None;
        }
        if i != r
            && p.constraints().row(i).0.binary_search(&(j as u32)).is_ok()
            && let Some(s) = slack(p, &flags, i)
        {
            s.restore(p, &mut x, p.objective(), None);
        }
    }
    take_candidate(p, rows, &mut x, ids, tol)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpSolution, MilpStatus};

    const BASE: f64 = (1_u64 << 30) as f64;
    const STEP: f64 = 1. / (1 << 24) as f64;

    // One quarter of a spacing above BASE. Turning off the
    // first bit would repair the price but break the cover.
    fn example(sign: f64, direction: f64, multiplier: f64) -> Problem {
        let objective = vec![0., 0., sign, 0.];
        let rows = Csr::from_triplets(
            2,
            4,
            [
                (0, 0, -STEP * multiplier),
                (0, 1, -(1. + 3. * STEP) * direction * multiplier),
                (0, 2, sign * multiplier),
                (1, 0, 1.),
                (1, 1, direction),
                (1, 3, -1.),
            ],
        )
        .unwrap();

        let bounds = Bounds::new(vec![BASE * multiplier, 1.], vec![BASE * multiplier, 1.]).unwrap();
        let vars = Bounds::new(
            vec![0., direction.min(0.), f64::NEG_INFINITY, 0.],
            vec![1., direction.max(0.), f64::INFINITY, f64::INFINITY],
        )
        .unwrap();

        if sign > 0. {
            Problem::minimize(objective, rows, bounds, vars)
        } else {
            Problem::maximize(objective, rows, bounds, vars)
        }
        .unwrap()
    }

    #[test]
    fn change_an_integer_and_restore_its_private_slack_together() {
        for sign in [-1., 1.] {
            for step in [-1., 1.] {
                for scale in [-4., -1., 1., 2.] {
                    let p = example(sign, step, scale);

                    let x = vec![1., 0., sign * BASE, 0.];
                    let price = BASE + 1. + 4. * STEP;
                    let best = alternate(&p, &[0, 1], x.clone(), 1e-8, || false).unwrap();
                    assert_eq!(best.x, [1., step, sign * price, 1.]);
                    assert_eq!(best.objective, price);
                    assert_eq!(best.violation, 0.);
                    assert!(alternate(&p, &[0, 1], x.clone(), 1e-8, || true).is_none());
                    assert!(alternate(&p, &[0], x, 1e-8, || false).is_none());
                }
            }
        }
    }

    #[test]
    fn only_budget_limits_may_change_the_assignment_and_keep_the_old_bound() {
        let p = example(1., 1., 1.);
        let solve = |status, bound, settings: &Settings| {
            let start = Instant::now();
            let mut answer = MilpSolution::presolve(status, Duration::ZERO);
            answer.incumbent = Some(Incumbent {
                x: vec![1., 0.],
                objective: BASE,
                violation: 0.,
            });

            answer.first_incumbent_time = Some(Duration::ZERO);
            answer.best_bound = Some(bound);
            answer.gap = Some(0.);
            answer.nodes = 7;
            answer.iterations = 19;

            answer.postsolve_projection(start, Duration::ZERO, &p, &[0, 1], settings, |mut x, _| {
                x.extend([BASE, 0.]);
                x
            })
        };

        let mut settings = Settings {
            time_limit: Some(Duration::from_secs(60)),
            ..Settings::default()
        };

        for status in [
            MilpStatus::NodeLimit,
            MilpStatus::IterationLimit,
            MilpStatus::TimeLimit,
        ] {
            let value = solve(status, BASE - 1., &settings);
            let cost = BASE + 1. + 4. * STEP;
            assert_eq!(value.status, status);
            assert_eq!(value.best_bound, Some(BASE - 1.));
            assert_eq!(value.incumbent.unwrap().objective, cost);
            assert_eq!(value.first_incumbent_time, Some(value.solve_time));
            assert_eq!(value.gap, Some((cost - (BASE - 1.)) / cost));
            assert_eq!((value.nodes, value.iterations), (7, 19));
            assert!(solve(status, BASE + 3., &settings).incumbent.is_none());
        }

        for status in [
            MilpStatus::Optimal,
            MilpStatus::Interrupted,
            MilpStatus::TimeLimit,
            MilpStatus::NumericalError,
        ] {
            let answer = solve(status, BASE, &Settings::default());
            assert!(answer.incumbent.is_none());
            assert_eq!(answer.status, MilpStatus::NumericalError);
        }

        let control = crate::Control::new();
        control.cancel();
        settings.control = Some(control);
        assert!(
            solve(MilpStatus::TimeLimit, BASE, &settings)
                .incumbent
                .is_none()
        );
        settings.control = None;
        settings.time_limit = Some(Duration::ZERO);
        assert!(
            solve(MilpStatus::TimeLimit, BASE, &settings)
                .incumbent
                .is_none()
        );
    }
}
