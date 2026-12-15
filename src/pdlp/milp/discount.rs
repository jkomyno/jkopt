//! Fill a demand with individual assignments or discounted pairs.
//! Each action consumes all capacities of its constituent columns.

use super::{Incumbent, Problem, candidate};

struct Action {
    columns: Vec<usize>,
    resources: Vec<usize>,
    units: usize,
    cost: f64,
}

#[derive(Default)]
struct Group {
    need: usize,
    actions: Vec<Action>,
    taken: Vec<usize>,
}

struct Capacity {
    left: i32,
    slack: Option<usize>,
    price: f64,
}

struct Schedule {
    groups: Vec<Group>,
    capacities: Vec<Capacity>,
    scale: f64,
}

impl Schedule {
    fn read(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let sign = p.sense().sign();
        let cost = |j: usize| sign * p.objective()[j];

        if n > 100_000
            || p.num_rows() > 100_000
            || p.constraints().nnz() > 500_000
            || !ids.iter().any(|&j| cost(j) < 0.)
            || p.var_bounds().lower().iter().any(|&l| l != 0.)
            || stop()
        {
            return None;
        }
        let mut integer = vec![false; n];

        for &j in ids {
            if p.var_bounds().upper()[j] != 1. {
                return None;
            }
            integer[j] = true;
        }

        let mut groups = Vec::new();

        let mut owners = vec![None; n];

        let mut resources = vec![Vec::new(); n];

        let mut links = vec![Vec::new(); n];
        let mut capacities = Vec::new();
        let mut scale = 0_f64;
        let rows = p.row_bounds();

        for i in 0..p.num_rows() {
            if i % 128 == 0 && stop() {
                return None;
            }
            let (cols, v) = p.constraints().row(i);
            let (l, u) = (rows.lower()[i], rows.upper()[i]);

            if l > 0. && l <= 64. && l.fract() == 0. && v.iter().all(|&x| x == 1.) {
                let mut group = Group {
                    need: l as usize,
                    ..Group::default()
                };

                for &j in cols {
                    let j = j as usize;

                    if !integer[j] {
                        continue;
                    }
                    if cost(j) <= 0. || owners[j].replace(groups.len()).is_some() {
                        return None;
                    }
                    scale = scale.max(cost(j));
                    // One private slot prevents using an assignment both
                    // individually and inside a pair.
                    resources[j].push(capacities.len());
                    capacities.push(Capacity {
                        left: 1,
                        slack: None,
                        price: 0.,
                    });
                    group.actions.push(Action {
                        columns: vec![j],
                        resources: Vec::new(),
                        units: 1,
                        cost: cost(j),
                    });
                }

                if group.actions.len() < group.need || group.actions.len() > 256 {
                    return None;
                }
                groups.push(group);
            } else if l == 0. && v.len() == 2 && v[0].abs() == 1. && v[0] == -v[1] {
                let k = usize::from(v[0] > 0.);
                links[cols[k] as usize].push(cols[1 - k] as usize);
            } else if l == f64::NEG_INFINITY && (0. ..=1e6).contains(&u) && u.fract() == 0. {
                let mut cap = Capacity {
                    left: u as i32,
                    slack: None,
                    price: 0.,
                };

                for (&j, &a) in cols.iter().zip(v) {
                    let j = j as usize;

                    if integer[j] && a == 1. {
                        resources[j].push(capacities.len());
                    } else if !integer[j] && a == -1. && cost(j) >= 0. && cap.slack.is_none() {
                        cap.slack = Some(j);
                        cap.price = cost(j);
                    } else {
                        return None;
                    }
                }
                capacities.push(cap);
            } else {
                return None;
            }
        }

        let mut pairs = 0;

        for &j in ids {
            if cost(j) >= 0. {
                continue;
            }
            let &[a, b] = links[j].as_slice() else {
                return None;
            };
            let g = owners[a]?;

            if owners[b] != Some(g) || a == b || groups[g].actions.len() >= 512 {
                return None;
            }

            groups[g].actions.push(Action {
                columns: vec![a, b, j],
                resources: Vec::new(),
                units: 2,
                cost: cost(a) + cost(b) + cost(j),
            });
            pairs += 1;
        }

        if pairs == 0 || !(1e-6..=1e6).contains(&scale) {
            return None;
        }

        for group in &mut groups {
            for action in &mut group.actions {
                for &j in &action.columns {
                    if action.resources.len() + resources[j].len() > 64 {
                        return None;
                    }
                    action.resources.extend_from_slice(&resources[j]);
                }
                action.resources.sort_unstable();
            }
        }
        Some(Self {
            groups,
            capacities,
            scale,
        })
    }
}

#[derive(Default)]
struct Score {
    cost: f64,
    violations: i32,
}

impl Score {
    fn apply(&mut self, action: &Action, caps: &mut [Capacity], delta: i32) {
        self.cost += action.cost * f64::from(delta);

        for &i in &action.resources {
            let cap = &mut caps[i];
            let extra = (delta - cap.left).max(0) - (-cap.left).max(0);
            self.cost += cap.price * f64::from(extra);

            if cap.slack.is_none() {
                self.violations += extra;
            }

            cap.left -= delta;
        }
    }
}

impl Group {
    fn fill(
        &mut self,
        mut need: usize,
        caps: &mut [Capacity],
        score: &mut Score,
        weight: f64,
        fuzz: f64,
        random: &mut impl FnMut(usize) -> usize,
    ) {
        while need > 0 {
            let mut best = f64::INFINITY;
            let mut pick = 0;

            for (k, action) in self.actions.iter().enumerate() {
                if action.units > need {
                    continue;
                }

                let mut value = action.cost;
                // Adjacent repetitions charge the second assignment
                // for overflow even when the first fits exactly.
                let mut last = None;
                let mut used = 0;

                for &i in &action.resources {
                    used = if last == Some(i) { used + 1 } else { 0 };
                    last = Some(i);
                    let cap = &caps[i];

                    if cap.left <= used {
                        value += cap.price;

                        if cap.slack.is_none() {
                            value += weight;
                        }
                    }
                }
                value = value / action.units as f64 + fuzz * random(10000) as f64 / 10000.;

                if value < best {
                    best = value;
                    pick = k;
                }
            }
            let action = &self.actions[pick];
            self.taken.push(pick);
            score.apply(action, caps, 1);
            need -= action.units;
        }
    }
}

pub(super) fn trial(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let Schedule {
        mut groups,
        mut capacities,
        scale,
    } = Schedule::read(p, ids, &stop)?;

    let mut state = 71u64;
    let mut random = |n: usize| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % n
    };

    let mut score = Score::default();

    for group in &mut groups {
        if stop() {
            return None;
        }

        group.fill(
            group.need,
            &mut capacities,
            &mut score,
            scale,
            0.1 * scale,
            &mut random,
        );
    }

    let mut best = f64::INFINITY;
    let mut solution = None;
    let mut old = Vec::new();

    for t in 0..(groups.len() * 4000).min(800_000) {
        if score.violations == 0 && score.cost < best - 1e-8 {
            let mut x = vec![0.; p.num_vars()];

            for group in &groups {
                for &k in &group.taken {
                    for &j in &group.actions[k].columns {
                        x[j] = 1.;
                    }
                }
            }
            for cap in &capacities {
                if let Some(j) = cap.slack {
                    x[j] = f64::from((-cap.left).max(0));
                }
            }

            best = score.cost;
            solution = Some(x);
        }

        if t % 16 == 0 && stop() {
            break;
        }
        // Increase the price of persistent conflicts. Relax it when
        // the conflict clears. Paid overflow retains its model price.
        if t % 1024 == 1023 {
            for cap in &mut capacities {
                if cap.slack.is_some() {
                    continue;
                }

                if cap.left >= 0 {
                    cap.price *= 0.875;
                } else {
                    let increment = scale * 0.125;
                    cap.price += increment;
                    score.cost += increment * f64::from(-cap.left);
                }
            }
        }
        // Increase the penalty for hard conflicts at the end of each
        // cycle to encourage a return to feasibility.
        let weight = scale * if t % 50_000 >= 45_000 { 2. } else { 1. };
        let value = |s: &Score| s.cost + weight * f64::from(s.violations);
        let before = value(&score);
        let idx = random(groups.len());
        let group = &mut groups[idx];
        old.clone_from(&group.taken);

        let mut need = 0;

        for _ in 0..(1 + random(2)).min(group.taken.len()) {
            let k = group.taken.swap_remove(random(group.taken.len()));
            let action = &group.actions[k];
            score.apply(action, &mut capacities, -1);
            need += action.units;
        }
        group.fill(
            need,
            &mut capacities,
            &mut score,
            weight,
            0.75 * scale,
            &mut random,
        );
        let delta = value(&score) - before;

        if delta > 0. && random(1_000_000) as f64 >= 1e6 * (-delta / (0.2 * scale)).exp() {
            for &k in &group.taken {
                score.apply(&group.actions[k], &mut capacities, -1);
            }
            std::mem::swap(&mut old, &mut group.taken);

            for &k in &group.taken {
                score.apply(&group.actions[k], &mut capacities, 1);
            }
        }
    }

    candidate(p, solution?, ids, 0.)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn a_pair_consumes_two_slots_even_when_they_share_a_resource() {
        for soft in [true, false] {
            let mut entries = vec![
                (0, 0, 1.),
                (0, 1, 1.),
                (0, 2, 1.),
                (1, 0, 1.),
                (1, 3, -1.),
                (2, 1, 1.),
                (2, 3, -1.),
                (3, 0, 1.),
                (3, 1, 1.),
            ];

            if soft {
                entries.push((3, 4, -1.));
            }

            let p = Problem::minimize(
                vec![10., 10., 10., -10., 2.],
                Csr::from_triplets(4, 5, entries).unwrap(),
                Bounds::new(
                    vec![2., 0., 0., f64::NEG_INFINITY],
                    vec![2., f64::INFINITY, f64::INFINITY, 1.],
                )
                .unwrap(),
                Bounds::new(vec![0.; 5], vec![1.; 5]).unwrap(),
            )
            .unwrap();

            let ids = [0, 1, 2, 3];
            let point = trial(&p, &ids, || false).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, if soft { 12. } else { 20. });
            assert_eq!(point.x[3], f64::from(soft));
            assert_eq!(point.x[4], f64::from(soft));
            assert!(trial(&p, &ids, || true).is_none());
        }
    }
}
