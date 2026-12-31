use super::solve;
use crate::{Bounds, Csr, Problem, pdlp::milp::random_index};

#[test]
fn shared_and_repeated_switches_match_every_assignment() {
    let mut draw = random_index(56287);

    for trial in 0..192 {
        const V: usize = 9;
        const S: usize = 6;
        let sense = if trial % 2 == 0 { 1. } else { -1. };
        let coefficients: [f64; S] = std::array::from_fn(|_| if draw(2) == 0 { -2. } else { 2. });
        let mut costs = vec![0.; V];
        costs.extend(coefficients);
        let mut limits = (0..V).map(|_| draw(19) as f64 / 4.).collect::<Vec<_>>();
        let mut arcs = Vec::new();
        let mut triplets = Vec::new();
        let mut lo = Vec::new();
        let mut hi = Vec::new();

        for u in 0..V - 1 {
            for _ in 0..1 + draw(5) {
                let v = u + 1 + draw(V - 1 - u);
                let k = draw(S);
                let gain = (1 + draw(21)) as f64 / 4.;
                let rhs = draw(25) as f64 / 4. - gain;
                let scale = [-0.125, 2., -3., 5.][draw(4)];
                let flip = coefficients[k] * sense < 0.;
                let side = (if flip { rhs + gain } else { rhs }) * scale;
                let c = if flip { gain } else { -gain };
                let i = arcs.len();
                arcs.push((u, v, k, rhs, gain));
                triplets.extend([(i, u, -scale), (i, v, scale), (i, V + k, c * scale)]);
                lo.push(if scale < 0. { side } else { f64::NEG_INFINITY });
                hi.push(if scale > 0. { side } else { f64::INFINITY });
            }
        }

        let expected = (0usize..1 << S)
            .filter(|mask| {
                let mut required = [0f64; V];

                for &(u, v, k, rhs, gain) in arcs.iter().rev() {
                    let payment = if *mask & (1 << k) == 0 { 0. } else { gain };
                    required[u] = required[u].max(required[v] - rhs - payment);
                }

                required
                    .iter()
                    .zip(&limits)
                    .all(|(value, cap)| value <= cap)
            })
            .map(usize::count_ones)
            .min()
            .unwrap();
        limits.extend([1.; S]);

        let make = if sense > 0. {
            Problem::minimize
        } else {
            Problem::maximize
        };

        let p = make(
            costs,
            Csr::from_triplets(arcs.len(), V + S, triplets).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; V + S], limits).unwrap(),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap();

        let ids = (V..V + S).rev().collect::<Vec<_>>();
        let answer = solve(&p, &ids, || false).unwrap();
        let negative = coefficients.iter().filter(|&&c| c * sense < 0.).count();
        assert_eq!(answer.violation, 0.);
        assert_eq!(
            answer.objective,
            -3. + sense * 2. * (f64::from(expected) - negative as f64),
            "{trial}"
        );
        assert_eq!(answer.objective, p.objective_value(&answer.x));
    }
}

fn last_switch(cycle: bool, side: f64) -> Problem {
    let mut entries = vec![(0, 0, -1.), (0, 1, 1.), (0, 33, -2.)];

    let mut upper = vec![side];

    if cycle {
        entries.extend([(1, 1, -1.), (1, 0, 1.)]);
        upper.push(1.);
    }

    let mut cost = vec![1.; 34];
    cost[..2].fill(0.);
    let mut bounds = vec![1.; 34];
    bounds[0] = 0.;

    Problem::minimize(
        cost,
        Csr::from_triplets(upper.len(), 34, entries).unwrap(),
        Bounds::at_most(upper).unwrap(),
        Bounds::new(vec![0.; 34], bounds).unwrap(),
    )
    .unwrap()
}

#[test]
fn boundary_switch_is_forced_even_by_a_tiny_violation() {
    let p = last_switch(false, -f64::from_bits(1));
    let ids = (2..34).collect::<Vec<_>>();
    let answer = crate::solve_milp(&p, &ids, crate::Settings::default(), 1).unwrap();
    assert_eq!(answer.status, crate::MilpStatus::Optimal);
    assert_eq!(answer.best_bound, Some(1.));
    assert_eq!(answer.iterations, 0);
    let point = answer.incumbent.unwrap();
    assert_eq!(point.x[33], 1.);
    assert_eq!(point.violation, 0.);
}

#[test]
fn cycles_failed_lifts_and_interruptions_abstain() {
    let ids = (2..34).collect::<Vec<_>>();
    let p = last_switch(false, -2.);
    assert!(solve(&p, &ids, || true).is_none());
    assert!(solve(&p, &ids[..31], || false).is_none());
    assert!(solve(&last_switch(true, -1.), &ids, || false).is_none());
    assert!(solve(&last_switch(false, -2f64.next_up()), &ids, || false).is_none());
}
