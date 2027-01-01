use super::*;
use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

fn generate(seed: usize, alter_cost: bool) -> (Problem, Vec<usize>, f64) {
    let period = 5 + (seed % 5) as i32;
    let mut draw = super::super::random_index(seed as u64 + 15937);
    let time = [
        0,
        draw(period as usize) as i32,
        draw(period as usize) as i32,
        draw(period as usize) as i32,
    ];

    let mut events = vec![];

    for j in 1..4 {
        let (a, b) = if draw(2) == 0 { (0, j) } else { (j, 0) };
        let base = time[b] - time[a] + period;
        let width = if j == 1 && seed.is_multiple_of(3) {
            0
        } else {
            1
        };
        events.push((a, b, base - width, base + width, 1 + draw(5) as i32));
    }
    for i in 1..4 {
        for j in i + 1..4 {
            let forbid = time[j] - time[i] + if draw(2) == 0 { 1 } else { -1 };
            events.push((i, j, forbid + 1, forbid + period - 1, 0));
        }
    }

    // Fix the common shift and enumerate every phase of each leaf.
    let mut optimum = i32::MAX;

    'assignment: for code in 0..period.pow(3) {
        let x = [
            0,
            code % period,
            code / period % period,
            code / period / period,
        ];

        let mut cost = 0;

        for &(a, b, l, h, w) in &events {
            let value = l + (x[b] - x[a] - l).rem_euclid(period);

            if value > h {
                continue 'assignment;
            }
            cost += value * w;
        }
        optimum = optimum.min(cost);
    }
    assert!(optimum < i32::MAX);

    let mut objective = vec![0.; 4];
    let mut low = vec![0.; 4];

    let mut high = vec![f64::from(period - 1); 4];
    let (mut lo, mut hi, mut matrix) = (vec![], vec![], vec![]);
    let inf = f64::INFINITY;

    for (a, b, l, h, w) in events {
        let j = objective.len();
        objective[a] -= f64::from(w);
        objective[b] += f64::from(w);
        objective.push(f64::from(period * w));
        low.push(-4.);
        high.push(4.);
        let mut row = |l: f64, h: f64, s: f64| {
            let i = lo.len();
            matrix.extend([(i, a, -s), (i, b, s), (i, j, s * f64::from(period))]);
            lo.push(l);
            hi.push(h);
        };

        let (l, h) = (f64::from(l), f64::from(h));

        match draw(3) {
            0 => row(l, h, 1.),
            1 => row(-h, -l, -1.),
            _ => {
                row(l, inf, 1.);
                row(-h, inf, -1.);
            }
        }
    }

    if alter_cost {
        objective[0] += 0.125;
    }
    let n = objective.len();
    let p = Problem::minimize(
        objective,
        Csr::from_triplets(lo.len(), n, matrix).unwrap(),
        Bounds::new(lo, hi).unwrap(),
        Bounds::new(low, high).unwrap(),
    )
    .unwrap();
    (p, (4..n).collect(), f64::from(optimum))
}

#[test]
fn signed_and_ranged_periods_match_exhaustive_phase_assignments() {
    for seed in 0..128 {
        let (p, ids, expected) = generate(seed, false);
        let point = trial(&p, &ids, || false).unwrap_or_else(|| panic!("seed {seed}"));
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, expected, "seed {seed}");
    }
}

#[test]
fn cost_identity_and_completion_are_required() {
    let (bad, ids, _) = generate(7, true);
    assert!(Model::read(&bad, &ids).is_none());
    let (p, ids, expected) = generate(7, false);
    assert!(trial(&p, &ids, || true).is_none());
    let result = solve_milp(&p, &ids, Settings::default(), 1).unwrap();
    assert_eq!(result.status, MilpStatus::Optimal);
    assert_eq!(result.incumbent.unwrap().objective, expected);
    assert_eq!(result.best_bound, Some(expected));
}

#[test]
fn phase_optimum_includes_only_exact_constants() {
    for seed in 0..128 {
        let (p, ids, expected) = generate(seed, false);
        let price = if seed % 2 == 0 { 12.25 } else { -45.125 };
        let shifted = p.clone().with_offset(price).unwrap();
        let point = trial(&shifted, &ids, || false).unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, expected + price);
        let shifted = p.with_offset(f64::EPSILON / 4.).unwrap();
        assert_eq!(
            trial(&shifted, &ids, || false).map(|p| p.objective),
            (expected == 0.).then_some(f64::EPSILON / 4.),
            "seed {seed}, cost {expected}"
        );
    }
}

#[test]
fn adjacent_legal_differences_cross_the_period_boundary() {
    for period in [2, 3, 7, 31, 60, 64] {
        let gate = Gate {
            a: 0,
            b: 1,
            period,
            allowed: (1_u64 << (period - 1)) | (1_u64 << (period / 2)),
        };

        for v in -130..=130 {
            let legal = |k: &i32| gate.allowed >> k.rem_euclid(period) & 1 != 0;
            let lo = (v - period..=v).rev().find(legal).unwrap();
            let hi = (v..=v + period).find(legal).unwrap();
            assert_eq!(gate.previous(v), lo);
            assert_eq!(gate.next(v), hi);
            assert_eq!(gate.gap(v), (lo != v).then_some((lo, hi)));
        }
    }
}
