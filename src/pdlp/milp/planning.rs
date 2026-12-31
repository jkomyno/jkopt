//! Decompose production paths coupled by setup limits. Solve a small
//! price LP by adding schedule inequalities. Only exact path minima
//! and original-model feasible schedules certify the result.

mod path;

use super::{
    Bounds, Instant, MilpSolution, Problem, Progress, Settings, Solver, Status, candidate,
    partition,
};
use crate::{Csr, Sense};
use path::{Path, Plan, Stage};

// One path ships at most 65535 units across at most 128 stages,
// with each unit cost and setup charge at most 65535. Including
// capped prices, 16 paths scaled by 1024 stay below 2^56.
const SCALE: i64 = 1024;

pub(super) struct Model<'a> {
    problem: &'a Problem,
    ids: &'a [usize],
    paths: Vec<Path>,
    slots: usize,
    tick: f64,
}

#[derive(Default, Clone)]
struct Arc {
    from: Option<usize>,
    to: Option<usize>,
    gate: Option<usize>,
    limit: Option<f64>,
}

impl<'a> Model<'a> {
    pub fn read(p: &'a Problem, ids: &'a [usize], stop: impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();
        let vars = p.var_bounds();
        let rows = p.row_bounds();

        // Each of at least two paths has at least two stages. With
        // d stages on k paths, d <= switches <= 2d-k and there are
        // 3d-2k flow columns. Check those limits before allocating
        // a binary mask or arc list for an unrelated model.
        let switches = ids.len();

        if p.sense() != Sense::Minimize
            || !(4..=8192).contains(&n)
            || !(4..n).contains(&switches)
            || !(2 * switches + 2..=4 * switches - 4).contains(&n)
            || p.num_rows() > 8192
            || p.constraints().nnz() > 32768
            || vars.lower().iter().any(|&v| v != 0.)
        {
            return None;
        }
        let tick = super::units::price_tick(p)?;
        let scale = tick.recip();

        // A path price has magnitude below 2^40 ticks. Even the sum
        // over all paths and the offset remains an exact integer in
        // these units. Check the range before converting any coefficient.
        if (p.offset() * scale).abs() > (1u64 << 49) as f64
            || p.objective().iter().any(|&v| (v * scale).abs() > 65535.)
            || ids.iter().any(|&j| p.objective()[j] < 0.)
        {
            return None;
        }

        let price = |j: usize| (p.objective()[j] * scale) as i64;
        let binary = super::binary_mask(vars, ids)?;

        let mut arcs = vec![Arc::default(); n];

        let mut slot = vec![None; n];

        let mut used = vec![false; n];
        let mut caps = Vec::new();
        let mut demand = Vec::new();

        for i in 0..p.num_rows() {
            if i % 256 == 0 && stop() {
                return None;
            }
            let (js, vs) = p.constraints().row(i);
            let (l, u) = (rows.lower()[i], rows.upper()[i]);

            if l == u && (1. ..=65535.).contains(&u) && u.fract() == 0. {
                for (&j, &a) in js.iter().zip(vs) {
                    let j = j as usize;

                    if binary[j] || a.abs() != 1. {
                        return None;
                    }
                    let end = if a == 1. {
                        &mut arcs[j].to
                    } else {
                        &mut arcs[j].from
                    };

                    if end.replace(demand.len()).is_some() {
                        return None;
                    }
                }
                demand.push(u as i64);
            } else if l == f64::NEG_INFINITY && u == 0. && js.len() == 2 {
                let k = usize::from(binary[js[0] as usize]);
                let (x, y) = (js[k] as usize, js[1 - k] as usize);

                if binary[x]
                    || !binary[y]
                    || used[y]
                    || vs[k] != 1.
                    || vs[1 - k] >= 0.
                    || arcs[x].gate.replace(y).is_some()
                {
                    return None;
                }
                arcs[x].limit = Some(-vs[1 - k]);
                used[y] = true;
            } else if l == f64::NEG_INFINITY && (1. ..=128.).contains(&u) && u.fract() == 0. {
                for (&j, &a) in js.iter().zip(vs) {
                    let j = j as usize;

                    if !binary[j] || a != 1. || slot[j].replace(caps.len()).is_some() {
                        return None;
                    }
                }
                caps.push(u as usize);
            } else {
                return None;
            }
        }
        // Each node gets one production column. Each neighbor pair
        // needs one arc in each direction. Only one direction may be gated.
        let mut production = vec![None; demand.len()];

        let mut adj = vec![Vec::new(); demand.len()];

        for (j, arc) in arcs.iter().enumerate() {
            if binary[j] {
                if !used[j] || slot[j].is_none() {
                    return None;
                }

                continue;
            }

            let v = arc.to?;

            if let Some(u) = arc.from {
                if u == v || adj[u].len() == 2 || adj[u].iter().any(|&(i, _)| i == v) {
                    return None;
                }
                adj[u].push((v, j));
            } else if arc.gate.is_none() || production[v].replace(j).is_some() {
                return None;
            }
        }

        let mut visited = vec![false; demand.len()];
        let mut paths = Vec::new();

        let mut local = vec![None; caps.len()];

        let mut shared = vec![None; caps.len()];
        let mut slots = 0;

        for root in 0..adj.len() {
            if visited[root] || adj[root].len() != 1 || arcs[adj[root][0].1].gate.is_some() {
                continue;
            }

            if paths.len() >= 16 || stop() {
                return None;
            }

            let mut stages = Vec::new();
            let mut prev = None;
            let mut node = root;
            let mut total = 0;
            let mut quota = None;

            loop {
                if stages.len() >= 128 || std::mem::replace(&mut visited[node], true) {
                    return None;
                }
                let j = production[node]?;
                let switch = arcs[j].gate?;
                let group = slot[switch]?;

                if caps[group] != 1 || local[group].is_some() {
                    return None;
                }

                let resource = *shared[group].get_or_insert_with(|| {
                    slots += 1;
                    slots - 1
                });

                if stages.iter().any(|s: &Stage| s.slot == resource) {
                    return None;
                }

                let next = adj[node].iter().find(|&&(v, _)| Some(v) != prev).copied();
                let link = if let Some((v, f)) = next {
                    let &(_, b) = adj[v].iter().find(|&&(u, _)| u == node)?;

                    // A fixed set of setups still admits an optimal
                    // forest with signed arc prices if deleting any
                    // two-way flow cannot increase the cost.
                    if arcs[f].gate.is_some() || price(f) + price(b) < 0 {
                        return None;
                    }
                    let gate = arcs[b].gate;
                    if let Some(y) = gate {
                        let g = slot[y]?;

                        if shared[g].is_some()
                            || *local[g].get_or_insert(paths.len()) != paths.len()
                            || *quota.get_or_insert(g) != g
                        {
                            return None;
                        }
                    }

                    Some((f, b, gate))
                } else {
                    None
                };

                total += demand[node];
                stages.push(Stage {
                    demand: demand[node],
                    production: j,
                    switch,
                    slot: resource,
                    link,
                });

                let Some((v, _)) = next else {
                    break;
                };

                prev = Some(node);
                node = v;
            }

            let enough = |j: usize| {
                vars.upper()[j].min(arcs[j].limit.unwrap_or(f64::INFINITY)) >= total as f64
            };

            if total > 65535
                || stages.iter().any(|s| {
                    !enough(s.production)
                        || s.link.is_some_and(|(f, b, y)| {
                            !enough(f) || !enough(b) || y.is_some() != quota.is_some()
                        })
                })
            {
                return None;
            }

            paths.push(Path::new(stages, quota.map(|g| caps[g]), price));
        }

        if visited.contains(&false) || paths.len() < 2 || slots > 256 {
            return None;
        }

        Some(Self {
            problem: p,
            ids,
            paths,
            slots,
            tick,
        })
    }
}

impl Model<'_> {
    pub fn strengthen(
        &self,
        start: Instant,
        settings: &Settings,
        nodes: u64,
        result: &mut MilpSolution,
        report: &impl Fn(Progress),
    ) -> Option<()> {
        let p = self.problem;
        let stop = || settings.expired(start);
        let n = self.slots + self.paths.len();
        let mut objective = vec![-1.; n];
        objective[self.slots..].fill(1.);
        let mut upper = vec![1e7; n];
        upper[self.slots..].fill((1u64 << 41) as f64);
        let master = Problem::maximize(
            objective,
            Csr::from_triplets(0, n, []).ok()?,
            Bounds::at_most(vec![]).ok()?,
            Bounds::new(vec![0.; n], upper).ok()?,
        )
        .ok()?;
        let mut solver = Solver::new_simplex(&master, settings.clone()).ok()?;
        let mut columns = Vec::<(usize, Plan)>::new();

        let mut prices = vec![0; self.slots];

        let mut theta = vec![f64::INFINITY; self.paths.len()];

        // An equality price adds the same constant to every plan on
        // a path. Subtract its exact minimum at zero slot prices so the
        // master sees only extra cost. Nonnegative slot charges ensure
        // this difference is nonnegative, even with signed unit costs.
        let mut floor = [0i64; 16];

        for round in 0..96 {
            if stop() {
                return None;
            }

            // Any nonnegative prices give a lower bound by subtracting
            // the cost of using every shared slot once. The restricted
            // LP objective is never a certificate.
            let mut lower = -prices.iter().sum::<i64>();
            let mut cuts = Vec::new();

            for (i, path) in self.paths.iter().enumerate() {
                let plan = path.plan(&prices, &stop)?;
                lower += plan.cost;

                if round == 0 {
                    floor[i] = plan.cost;
                }
                let extra = plan.cost - floor[i];

                if extra as f64 >= theta[i] * SCALE as f64 - 1e-6 {
                    continue;
                }

                // theta_i - sum(prices of used slots) <= unpriced cost.
                let mut js = plan
                    .runs
                    .iter()
                    .map(|run| path.stages[run.source].slot as u32)
                    .collect::<Vec<_>>();
                js.sort_unstable();
                let charge = js.iter().map(|&j| prices[j as usize]).sum::<i64>();
                let cost = (extra - charge) / SCALE;

                let mut vs = vec![-1.; js.len()];
                vs.push(1.);
                js.push((self.slots + i) as u32);
                cuts.push(((js, vs), cost as f64));
                columns.push((i, plan));
            }

            // The primal path minimum is integral in ticks. Round
            // the joint bound before changing back to input units.
            let certified = p.offset() + (-(-lower).div_euclid(SCALE)) as f64 * self.tick;
            result.best_bound = Some(
                result
                    .best_bound
                    .unwrap_or(f64::NEG_INFINITY)
                    .max(certified),
            );

            if result
                .incumbent
                .as_ref()
                .is_some_and(|point| Some(point.objective) == result.best_bound)
                || cuts.is_empty()
                || result.nodes >= nodes
                || result.iterations >= settings.iteration_limit
                || stop()
            {
                break;
            }
            partition::append_many(&mut solver, cuts)?;
            solver.settings.iteration_limit = settings.iteration_limit - result.iterations;
            solver.settings.time_limit = settings
                .time_limit
                .map(|limit| limit.saturating_sub(start.elapsed()));

            if stop() {
                break;
            }

            report(result.progress());
            result.nodes += 1;
            let lp = solver.solve();
            result.iterations += lp.iterations;

            if lp.status != Status::Optimal {
                break;
            }

            for (j, price) in prices.iter_mut().enumerate() {
                *price = (lp.x[j].clamp(0., 1e7) * SCALE as f64).round() as i64;
            }

            theta.copy_from_slice(&lp.x[self.slots..]);
            // Row multipliers suggest a convex combination of plans.
            // Try its largest component and check every original row.
            let mut x = vec![0.; p.num_vars()];

            for (i, path) in self.paths.iter().enumerate() {
                let (_, (_, plan)) =
                    lp.y.iter()
                        .zip(&columns)
                        .filter(|(_, (k, _))| *k == i)
                        .max_by(|(a, _), (b, _)| a.abs().total_cmp(&b.abs()))?;
                path.expand(plan, &mut x);
            }

            if let Some(pt) = candidate(p, x, self.ids, 0.)
                && result
                    .incumbent
                    .as_ref()
                    .is_none_or(|old| pt.objective < old.objective)
            {
                result
                    .first_incumbent_time
                    .get_or_insert_with(|| start.elapsed());
                result.incumbent = Some(pt);
            }
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Control, MilpStatus, solve_milp};

    // Two three-period paths. Each can send at most one delivery
    // backwards across one link. Both compete for the same three slots.
    fn instance(costs: Vec<f64>, capacity: f64) -> Problem {
        let mut entries = Vec::new();
        let mut lo = vec![f64::NEG_INFINITY; 21];
        let mut hi = vec![0.; 21];
        let mut upper = vec![1.; 24];
        upper[..14].fill(3.);
        hi[18..].fill(1.);

        for path in 0..2 {
            let base = 7 * path;
            hi[16 + path] = 1.;

            for k in 0..3 {
                let i = path * 3 + k;
                lo[i] = 1.;
                hi[i] = 1.;
                entries.extend([
                    (i, base + k, 1.),
                    (6 + i, base + k, 1.),
                    (6 + i, 14 + i, -capacity),
                    (18 + k, 14 + i, 1.),
                ]);

                if k < 2 {
                    let f = base + 3 + k;
                    let b = f + 2;
                    let j = path * 2 + k;
                    entries.extend([
                        (i, f, -1.),
                        (i + 1, f, 1.),
                        (i, b, 1.),
                        (i + 1, b, -1.),
                        (12 + j, b, 1.),
                        (12 + j, 20 + j, -3.),
                        (16 + path, 20 + j, 1.),
                    ]);
                }
            }
        }

        Problem::minimize(
            costs,
            Csr::from_triplets(21, 24, entries).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            Bounds::new(vec![0.; 24], upper).unwrap(),
        )
        .unwrap()
    }

    // Independently assign each unit of demand to one of three plants.
    // Include crossing shipments and discard them only via their costs.
    fn optimum(c: &[f64]) -> f64 {
        let mut best = f64::INFINITY;

        'trial: for mut code in 0..729 {
            let mut cost = 0.;
            let mut slots = [None; 3];

            for path in 0..2 {
                let mut back = None;

                for k in 0..3 {
                    let j = code % 3;
                    code /= 3;
                    let base = path * 7;

                    if let Some(owner) = slots[j].replace(path) {
                        if owner != path {
                            continue 'trial;
                        }
                    } else {
                        cost += c[14 + 3 * path + j];
                    }
                    cost += c[base + j];

                    for t in j..k {
                        cost += c[base + 3 + t];
                    }
                    for t in k..j {
                        if let Some(link) = back.replace(t) {
                            if t != link {
                                continue 'trial;
                            }
                        } else {
                            cost += c[20 + 2 * path + t];
                        }
                        cost += c[base + 5 + t];
                    }
                }
            }
            best = best.min(cost);
        }
        best
    }

    #[test]
    fn partial_and_complete_prices_respect_enumerated_delivery_costs() {
        let ids = (14..24).rev().collect::<Vec<_>>();
        let mut seed = 121u64;
        let mut closed = 0;

        for _ in 0..60 {
            let costs = (0..24)
                .map(|_| {
                    seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
                    ((seed >> 32) % 19) as f64
                })
                .collect();
            let p = instance(costs, 3.);
            let expected = optimum(p.objective());
            assert!(Model::read(&p, &ids, || false).is_some());

            for limit in [1, 2, 1000] {
                let r = solve_milp(&p, &ids, Settings::default(), limit).unwrap();
                assert!(r.nodes <= limit);
                assert!(
                    r.best_bound.is_some_and(|b| b <= expected),
                    "{r:?} {expected}"
                );

                if let Some(pt) = &r.incumbent {
                    assert!(pt.objective >= expected);
                    assert_eq!(pt.violation, 0.);
                }

                if limit == 1000 {
                    assert_eq!(r.status, MilpStatus::Optimal, "{r:?}");
                    assert_eq!(r.incumbent.unwrap().objective, expected);
                    closed += usize::from(r.method == super::super::MilpMethod::Presolve);
                }
            }
        }
        assert!(closed > 30);
    }

    #[test]
    fn signed_path_prices_and_negative_offsets_match_all_shipments() {
        let ids = (14..24).collect::<Vec<_>>();
        let mut closed = 0;

        for seed in 0..32 {
            let raw: Vec<_> = (0..24)
                .map(|j| ((j * 11 + j * j + seed * (j + 5)) % 17) as f64 / 4.)
                .collect();
            let original = instance(raw.clone(), 3.);
            let mut prices = raw.clone();
            let mut offset = -80.;

            for (i, w) in [-3.25, 4., -7.5, 2., -8.5, 3.125].into_iter().enumerate() {
                let (js, a) = original.constraints().row(i);

                for (&j, &v) in js.iter().zip(a) {
                    prices[j as usize] += w * v;
                }

                offset -= w;
            }
            let p = instance(prices, 3.).with_offset(offset).unwrap();
            let expected = optimum(&raw) - 80.;
            assert_eq!(expected, optimum(p.objective()) + p.offset());
            assert!(expected < 0.);
            let model = Model::read(&p, &ids, || false).unwrap();

            for cap in [1, 3, 200] {
                let mut result =
                    MilpSolution::presolve(MilpStatus::Infeasible, std::time::Duration::ZERO);
                model
                    .strengthen(
                        Instant::now(),
                        &Settings::default(),
                        cap,
                        &mut result,
                        &|_| {},
                    )
                    .unwrap();
                assert!(result.nodes <= cap);
                assert!(
                    result.best_bound.is_some_and(|b| b <= expected),
                    "{seed} {cap} {expected} {result:?}"
                );

                if let Some(point) = &result.incumbent {
                    assert!(point.objective >= expected);
                    assert_eq!(point.violation, 0.);

                    if cap == 200 && result.best_bound == Some(point.objective) {
                        closed += 1;
                    }
                }
            }
        }
        assert!(closed > 16, "{closed}");
    }

    #[test]
    fn signed_paths_reject_negative_cycles_gate_credits_and_overflow() {
        let ids = (14..24).collect::<Vec<_>>();

        for (j, price) in [
            (3, -2.),
            (5, -1_f64.next_up()),
            (14, -0.5),
            (21, -0.25),
            (1, 1e12),
            (0, f64::from_bits(1)),
        ] {
            let mut c = vec![1.; 24];
            c[j] = price;
            assert!(Model::read(&instance(c, 3.), &ids, || false).is_none());
        }

        let p = instance(vec![1.; 24], 3.).with_offset(1e20).unwrap();
        assert!(Model::read(&p, &ids, || false).is_none());
    }

    #[test]
    fn insufficient_capacity_and_interrupted_pricing_never_certify() {
        let ids = (14..24).collect::<Vec<_>>();
        assert!(Model::read(&instance(vec![1.; 24], 2.), &ids, || false).is_none());
        let p = instance(vec![1.; 24], 3.);
        let control = Control::new();
        let settings = Settings {
            control: Some(control.clone()),
            iteration_limit: 1,
            ..Default::default()
        };
        let r = solve_milp(&p, &ids, settings.clone(), 20).unwrap();
        assert!(r.iterations <= 1);
        assert_eq!(r.status, MilpStatus::IterationLimit);
        control.cancel();

        let r = solve_milp(&p, &ids, settings, 20).unwrap();
        assert_eq!(r.status, MilpStatus::Interrupted);
        assert!(r.best_bound.is_none());
    }
}
