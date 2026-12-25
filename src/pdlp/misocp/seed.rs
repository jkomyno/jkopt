//! Primal heuristics for binary activations. These generate proposals only.
//! The caller checks every original row, domain and cone before use.

use super::Problem;

pub(super) fn equality(p: &Problem, r: usize) -> Option<f64> {
    let v = p.row_bounds().upper()[r];
    (p.row_bounds().lower()[r] == v).then_some(v)
}

// A coordinate can often be recovered by propagating through equalities
// and setting a rotated cone's epigraph to its smallest possible value.
enum Step {
    Row(usize, usize, f64),
    Product(usize, usize, usize, f64),
}

fn schedule(p: &Problem, ints: &[usize]) -> Option<Vec<Step>> {
    let mut known: Vec<_> = p
        .var_bounds()
        .lower()
        .iter()
        .zip(p.var_bounds().upper())
        .map(|(l, h)| l == h)
        .collect();

    for &j in ints {
        known[j] = true;
    }

    let mut plan = Vec::new();

    for _ in 0..8 {
        let start = plan.len();

        for r in 0..p.num_rows() {
            if equality(p, r).is_none() {
                continue;
            }
            let (cols, a) = p.constraints().row(r);
            let mut missing = cols.iter().zip(a).filter(|&(&j, _)| !known[j as usize]);

            if let Some((&j, &v)) = missing.next()
                && missing.next().is_none()
            {
                known[j as usize] = true;
                plan.push(Step::Row(r, j as usize, v));
            }
        }
        for cone in p.cones() {
            let (j, k, t, factor) = super::rotated(p, cone)?;

            if known[t] && known[j] != known[k] {
                let (x, y) = if known[j] { (j, k) } else { (k, j) };
                plan.push(Step::Product(x, y, t, factor.recip().powi(2)));
                known[y] = true;
            }
        }
        if start == plan.len() {
            break;
        }
    }

    plan.iter()
        .any(|s| matches!(s, Step::Product(..)))
        .then_some(plan)
}

fn evaluate(p: &Problem, plan: &[Step], x: &mut [f64]) -> f64 {
    for step in plan {
        match *step {
            Step::Row(r, j, v) => {
                let (cols, a) = p.constraints().row(r);
                x[j] = 0.;
                let sum = cols
                    .iter()
                    .zip(a)
                    .map(|(&k, &c)| c * x[k as usize])
                    .sum::<f64>();
                x[j] = (p.row_bounds().upper()[r] - sum) / v;
            }
            Step::Product(i, j, k, w) => {
                x[j] = if x[k] == 0. {
                    0.
                } else {
                    w * x[k] * x[k] / x[i]
                };
            }
        }
    }

    p.sense().sign()
        * p.objective()
            .iter()
            .zip(x)
            .map(|(a, v)| a * *v)
            .sum::<f64>()
}

// Greedy forward selection for a cardinality row over binary variables.
pub(super) fn select(p: &Problem, ints: &[usize], stop: impl Fn() -> bool) -> Option<Vec<f64>> {
    if ints.len() < 2 || ints.len() > 256 || p.cones().iter().any(|c| c.offset() != [0.; 3]) {
        return None;
    }
    let mut sorted = ints.to_vec();
    sorted.sort_unstable();
    let cap = (0..p.num_rows()).find_map(|r| {
        let (cols, a) = p.constraints().row(r);
        let max = p.row_bounds().upper()[r];
        (max >= 1.
            && max.is_finite()
            && cols.len() == ints.len()
            && a.iter().all(|&v| v == 1.)
            && cols.iter().map(|&j| j as usize).eq(sorted.iter().copied()))
        .then_some(max as usize)
    })?;

    let plan = schedule(p, ints)?;
    let mut x: Vec<_> = p
        .var_bounds()
        .lower()
        .iter()
        .zip(p.var_bounds().upper())
        .map(|(&l, &h)| 0_f64.clamp(l, h))
        .collect();
    let mut best = evaluate(p, &plan, &mut x);

    for _ in 0..cap.min(ints.len()) {
        let mut next = None;

        for &j in ints {
            if x[j] != 0. {
                continue;
            }

            if stop() {
                break;
            }

            x[j] = 1.;
            let value = evaluate(p, &plan, &mut x);
            x[j] = 0.;

            if value < best {
                best = value;
                next = Some(j);
            }
        }
        let Some(j) = next else { break };
        x[j] = 1.;
    }
    evaluate(p, &plan, &mut x);
    Some(x)
}
