//! Cover unmet demand with deliveries or the switches they require.
//! Each balance reads backlog + deliveries >= demand + previous backlog.

use super::super::links::gated_columns;
use super::{Cut, Problem};

#[derive(Clone)]
struct Period {
    previous: Option<usize>,
    demand: f64,
    deliveries: Vec<(usize, usize)>,
}

fn period(p: &Problem, row: usize, gates: &[Option<usize>]) -> Option<(usize, Period)> {
    let (cols, values) = p.constraints().row(row);
    let bounds = p.row_bounds();
    let (demand, sign) = if bounds.lower()[row] > 0. {
        (bounds.lower()[row], 1.)
    } else {
        (-bounds.upper()[row], -1.)
    };

    if !(2..=32).contains(&cols.len()) || demand <= 0. || !super::small(demand) {
        return None;
    }

    let mut previous = None;
    let mut end = None;
    let mut deliveries = Vec::new();

    for (&j, &a) in cols.iter().zip(values) {
        let j = j as usize;

        if a.abs() != 1. || p.var_bounds().lower()[j] < 0. {
            return None;
        }
        if sign * a < 0. {
            if previous.replace(j).is_some() {
                return None;
            }
        } else if let Some(z) = gates[j] {
            deliveries.push((j, z));
        } else if end.replace(j).is_some() {
            return None;
        }
    }

    let end = end?;

    if deliveries.is_empty() || p.objective()[end] == 0. {
        return None;
    }

    Some((
        end,
        Period {
            previous,
            demand,
            deliveries,
        },
    ))
}

// In any interval charge either a delivery x or its switch z times
// cumulative demand through its period. If a charged switch is on,
// the last such switch covers all demand up to that period. Later
// balances telescope, leaving just the ending backlog. If none are
// on, every replaced delivery is zero and all balances telescope.
pub(super) fn candidates(
    p: &Problem,
    integer: &[bool],
    x: &[f64],
    rows: usize,
    stop: &dyn Fn() -> bool,
) -> Vec<Cut> {
    let mut cuts = Vec::new();

    if integer.iter().all(|&b| b) {
        return cuts;
    }

    let mut gates = vec![None; p.num_vars()];

    for i in 0..rows {
        if i % 64 == 0 && stop() {
            return cuts;
        }

        if let Some((z, columns)) = gated_columns(p, integer, i)
            && p.objective()[z] != 0.
        {
            for j in columns {
                if !integer[j] && gates[j].is_none_or(|k: usize| x[k] > x[z]) {
                    gates[j] = Some(z);
                }
            }
        }
    }

    if gates.iter().all(Option::is_none) {
        return cuts;
    }

    let mut periods = vec![None; p.num_vars()];

    for i in 0..rows {
        if i % 64 == 0 && stop() {
            return cuts;
        }
        if let Some((j, stage)) = period(p, i, &gates)
            && !integer[j]
        {
            periods[j] = Some(stage);
        }
    }

    // At most two 32-term rows with integral demands up to 2^20.
    // Both cumulative demand and repeated coefficients stay exact.
    let mut terms = std::collections::BTreeMap::new();

    for (end, last) in periods.iter().enumerate() {
        if end % 32 == 0 && stop() {
            break;
        }

        let Some(last) = last else {
            continue;
        };
        let previous = last.previous.and_then(|j| periods[j].as_ref());

        // Check the final balance alone, then with its predecessor.
        for first in std::iter::once(None).chain(previous.map(Some)) {
            terms.clear();
            terms.insert(end as u32, -1.);

            let mut demand = 0.;

            for row in first.into_iter().chain([last]) {
                demand += row.demand;

                for &(flow, gate) in &row.deliveries {
                    // Keep idle deliveries if their switch would hide a
                    // violation. Prefer switches to active continuous terms.
                    if x[flow] < 1e-6 && x[flow] < demand * x[gate] {
                        *terms.entry(flow as u32).or_insert(0.) -= 1.;
                    } else {
                        // Only the latest occurrence needs to be charged.
                        terms.insert(gate as u32, -demand);
                    }
                }
            }

            let value: f64 = terms.iter().map(|(&j, &v)| v * x[j as usize]).sum();

            if value > -demand + 1e-6 * demand {
                let row = terms.iter().map(|(&j, &a)| (j, a)).unzip();
                cuts.push((row, -demand));

                if cuts.len() >= 4 * super::ROUND {
                    return cuts;
                }
            }
        }
    }

    cuts
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn delivery(sign: f64, shared: bool, carry: f64) -> Problem {
        let gate = if shared { 4 } else { 5 };
        Problem::minimize(
            vec![0., 0., 1., 1., 4., 5., 0.],
            Csr::from_triplets(
                4,
                7,
                [
                    (0, 0, sign),
                    (0, 2, sign),
                    (1, 1, -sign),
                    (1, 3, -sign),
                    (1, 2, sign * carry),
                    (2, 0, 1.),
                    (2, 6, 2.),
                    (2, 4, -5.),
                    (3, 1, -1.),
                    (3, gate, 5.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![2. * sign, -3. * sign, f64::NEG_INFINITY, 0.],
                vec![2. * sign, -3. * sign, 0., f64::INFINITY],
            )
            .unwrap(),
            Bounds::new(vec![0.; 7], vec![5., 5., 2., 5., 1., 1., 5.]).unwrap(),
        )
        .unwrap()
    }

    const BITS: [bool; 7] = [false, false, false, false, true, true, false];
    const ROOT: [f64; 7] = [2., 3., 0., 0., 0.6, 0.6, 0.];

    #[test]
    fn coverage_holds_on_every_integer_delivery_with_both_row_signs() {
        for sign in [-1., 1.] {
            for shared in [false, true] {
                let p = delivery(sign, shared, 1.);
                let cuts = candidates(&p, &BITS, &ROOT, 4, &|| false);
                assert_eq!(cuts.len(), 3);
                let terms = if shared {
                    (vec![3, 4], vec![-1., -5.])
                } else {
                    (vec![3, 4, 5], vec![-1., -2., -5.])
                };
                assert!(cuts.contains(&(terms, -5.)));

                // Every integral plan satisfies both balances exactly.
                for (z, w) in [(0., 0.), (1., 0.), (0., 1.), (1., 1.)] {
                    for early in 0..=2 {
                        for late in 0..=5 - early {
                            let (a, b) = (early as f64, late as f64);

                            if a > 5. * z || b > 5. * if shared { z } else { w } {
                                continue;
                            }
                            let x = [a, b, 2. - a, 5. - a - b, z, w, 0.];

                            for ((js, vs), rhs) in &cuts {
                                let value = |point: &[f64]| {
                                    js.iter()
                                        .zip(vs)
                                        .map(|(&j, &v)| v * point[j as usize])
                                        .sum::<f64>()
                                };
                                assert!(value(&x) <= *rhs);
                                assert!(value(&ROOT) > *rhs);
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn charge_a_switch_and_keep_an_idle_delivery_in_the_same_interval() {
        let p = delivery(1., false, 1.);
        let x = [2., 0., 0., 3., 0.4, 1., 0.];
        let cuts = candidates(&p, &BITS, &x, 4, &|| false);
        assert!(cuts.contains(&((vec![1, 3, 4], vec![-1., -1., -2.]), -5.)));
    }

    #[test]
    fn a_scaled_carry_or_missing_activation_breaks_the_chain() {
        let p = delivery(1., false, 2.);
        let cuts = candidates(&p, &BITS, &ROOT, 4, &|| false);
        assert_eq!(cuts, vec![((vec![2, 4], vec![-1., -2.]), -2.)]);
        assert!(candidates(&p, &BITS, &ROOT, 2, &|| false).is_empty());
        assert!(candidates(&p, &BITS, &ROOT, 4, &|| true).is_empty());
        assert!(candidates(&p, &[false; 7], &ROOT, 4, &|| false).is_empty());
    }
}
