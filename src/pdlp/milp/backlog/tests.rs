use super::*;
use crate::{Bounds, Csr};

fn model(seed: usize, paired: usize, repeat: bool) -> Problem {
    // At each date two streams can share a vehicle. Either, both
    // or neither date may forbid carrying both products at once.
    let mut entries = Vec::new();
    let mut low = Vec::new();
    let mut high = Vec::new();
    let mut row = |b: f64, eq: bool, terms: &[(usize, f64)]| {
        let i = low.len();
        let scale = if (seed + i).is_multiple_of(2) {
            1.
        } else {
            -1.
        };
        let lo = if eq { b } else { f64::NEG_INFINITY };
        low.push((scale * lo).min(scale * b));
        high.push((scale * lo).max(scale * b));
        for &(j, x) in terms {
            entries.push((i, j, scale * x));
        }
    };
    for t in 0..2 {
        let mut loads = vec![(if repeat { 8 } else { 8 + t }, -8.)];
        for k in 0..2 {
            let i = 2 * t + k;
            let mut terms = vec![(i, 1.), (4 + i, 1.)];
            if t == 1 {
                terms.push((2 + i, -1.));
            }
            row(1., true, &terms);
            loads.push((i, 1.));
            row(0., false, &[(i, 1.), (10 + i, -4.)]);
        }
        row(0., false, &loads);
        row(
            if paired & (1 << t) != 0 { 1. } else { 2. },
            false,
            &[(10 + 2 * t, 1.), (11 + 2 * t, 1.)],
        );
    }
    let mut cost = vec![0.; 14];
    for (j, p) in cost[4..10].iter_mut().enumerate() {
        *p = 1. + ((seed * (j + 1) + j * 7) % 13) as f64;
    }
    let build = if seed & 1 == 0 {
        Problem::minimize
    } else {
        for v in &mut cost {
            *v = -*v;
        }
        Problem::maximize
    };
    let mut upper = vec![f64::INFINITY; 14];
    upper[8..].fill(1.);
    build(
        cost,
        Csr::from_triplets(low.len(), 14, entries).unwrap(),
        Bounds::new(low, high).unwrap(),
        Bounds::new(vec![0.; 14], upper).unwrap(),
    )
    .unwrap()
    .with_offset(-3.25)
    .unwrap()
}

fn best(p: &Problem, paired: usize, repeat: bool) -> f64 {
    let c = p.objective();
    let mut best = f64::INFINITY;
    // Enumerate each feasible integral allocation on both dates.
    for a in 0..=1 {
        for b in 0..=1 {
            for x in 0..=2 - a {
                for y in 0..=2 - b {
                    if (paired & 1 != 0 && a * b > 0) || (paired & 2 != 0 && x * y > 0) {
                        continue;
                    }
                    let first = a + b > 0;
                    let last = x + y > 0;
                    let qty = [
                        1 - a,
                        1 - b,
                        2 - a - x,
                        2 - b - y,
                        i32::from(first || (repeat && last)),
                        i32::from(last && !repeat),
                    ];
                    let bill: f64 = qty
                        .into_iter()
                        .zip(&c[4..])
                        .map(|(q, v)| f64::from(q) * v.abs())
                        .sum();
                    best = best.min(bill);
                }
            }
        }
    }
    best + p.offset() * p.sense().sign()
}

#[test]
fn one_fee_can_pay_for_multiple_dates_and_compatible_loads() {
    let ids = (8..14).collect::<Vec<_>>();
    let mut improved = 0;
    for seed in 0..96 {
        for repeat in [false, true] {
            let mut joint = None;
            for paired in 0..4 {
                let p = model(seed, paired, repeat);
                let bound = lower(&p, &ids, || false).unwrap();
                let exact = best(&p, paired, repeat);
                assert!(bound <= exact);
                if paired == 0 {
                    assert_eq!(bound, exact);
                    joint = Some(bound);
                } else if bound > joint.unwrap() {
                    improved += 1;
                }
            }
        }
    }
    assert!(improved > 100);
}

#[test]
fn no_charge_for_uncontrolled_or_fractional_servicing() {
    let p = model(17, 3, false);
    assert!(lower(&p, &[10, 11, 12, 13], || false).is_none());
    assert!(lower(&p, &[8, 9], || true).is_none());
    assert_eq!(lower(&p, &[8, 9], || false), Some(best(&p, 0, false)));
}
