//! Relax fixed-charge assignment by pooling the loads. Each job consumes
//! the same integral load wherever it runs. The cost on each machine is
//! linear in its load once opened. Match the cheapest demand and supply
//! of the same total, then try to realize both in the original model.

use super::{Incumbent, Problem, binary, candidate};

struct Machine {
    switch: usize,
    capacity: usize,
    rate: i64,
}

struct Placement {
    column: usize,
    machine: usize,
    conflicts: u128,
}

struct Job {
    load: usize,
    skip: Option<usize>,
    options: Vec<Placement>,
}

struct Model {
    jobs: Vec<Job>,
    machines: Vec<Machine>,
}

impl Model {
    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();
        let b = p.row_bounds();

        // Even summing all costs and the offset stays exact in f64.
        if n > 2048
            || p.num_rows() > 256
            || p.constraints().nnz() > 16384
            || !b.upper().contains(&0.)
            || !binary(p, ids)
            || p.objective()
                .iter()
                .chain([&p.offset()])
                .any(|v| v.fract() != 0. || v.abs() > 1e8)
        {
            return None;
        }

        let mut jobs = Vec::new();
        let mut machines = Vec::new();

        let mut group = vec![None; n];

        let mut resource = vec![None; n];

        let mut conflicts = vec![0_u128; n];
        let mut bit = 1_u128;

        for i in 0..p.num_rows() {
            let (js, vs) = p.constraints().row(i);

            match (b.lower()[i], b.upper()[i]) {
                (1., 1.) if jobs.len() < 64 => {
                    for (&j, &v) in js.iter().zip(vs) {
                        if v != 1. || group[j as usize].replace(jobs.len()).is_some() {
                            return None;
                        }
                    }
                    jobs.push(Job {
                        load: 0,
                        skip: None,
                        options: Vec::new(),
                    });
                }
                (f64::NEG_INFINITY, 1.) if bit != 0 => {
                    for (&j, &v) in js.iter().zip(vs) {
                        if v != 1. {
                            return None;
                        }

                        conflicts[j as usize] |= bit;
                    }

                    bit <<= 1;
                }
                (f64::NEG_INFINITY, 0.) if machines.len() < 16 => {
                    let mut switch = None;
                    let mut rate = None;

                    for (&j, &v) in js.iter().zip(vs) {
                        let j = j as usize;

                        if v.fract() != 0.
                            || v.abs() > 63.
                            || v == 0.
                            || resource[j].replace((machines.len(), v as i64)).is_some()
                        {
                            return None;
                        }

                        if v < 0. {
                            if cost(p, j) < 0 || switch.replace((j, -v as usize)).is_some() {
                                return None;
                            }
                        } else {
                            let unit = cost(p, j) / v as i64;

                            if unit * v as i64 != cost(p, j)
                                || rate.replace(unit).is_some_and(|r| r != unit)
                            {
                                return None;
                            }
                        }
                    }

                    let (switch, capacity) = switch?;
                    machines.push(Machine {
                        switch,
                        capacity,
                        rate: rate?,
                    });
                }
                _ => return None,
            }
        }

        for j in 0..n {
            match (group[j], resource[j]) {
                (None, Some((_, v))) if v < 0 => {}
                (Some(i), None) if jobs[i].skip.replace(j).is_none() => {}
                (Some(i), Some((machine, v))) if v > 0 => {
                    let job = &mut jobs[i];

                    if job.load != 0 && job.load != v as usize {
                        return None;
                    }
                    job.load = v as usize;
                    job.options.push(Placement {
                        column: j,
                        machine,
                        conflicts: conflicts[j],
                    });
                }
                _ => return None,
            }
        }

        if machines.is_empty() || jobs.iter().any(|job| job.load == 0) {
            return None;
        }

        Some(Self { jobs, machines })
    }
}

fn cost(p: &Problem, j: usize) -> i64 {
    (p.sense().sign() * p.objective()[j]) as i64
}

const INF: i64 = i64::MAX / 2;

struct Table {
    price: Vec<i64>,
    choice: Vec<Vec<usize>>,
}

impl Table {
    fn new(total: usize) -> Self {
        let mut price = vec![INF; total + 1];
        price[0] = 0;
        Self {
            price,
            choice: Vec::new(),
        }
    }

    fn extend(&mut self, options: impl Iterator<Item = (usize, i64)>) {
        let mut next = vec![INF; self.price.len()];

        let mut choice = vec![0; self.price.len()];

        for (load, cost) in options {
            for (i, &prev) in self
                .price
                .iter()
                .enumerate()
                .take(self.price.len().saturating_sub(load))
            {
                if prev != INF && prev + cost < next[i + load] {
                    next[i + load] = prev + cost;
                    choice[i + load] = load;
                }
            }
        }
        self.price = next;
        self.choice.push(choice);
    }

    fn recover(&self, mut total: usize) -> impl Iterator<Item = usize> {
        self.choice.iter().rev().map(move |row| {
            let load = row[total];
            total -= load;
            load
        })
    }
}

// Fill the selected loads exactly. Branch on the most constrained job
// and reject a residual load unreachable even ignoring mutual conflicts.
fn place(
    jobs: &mut [&Job],
    loads: &mut [usize],
    used: u128,
    x: &mut [f64],
    budget: &mut usize,
    stop: &impl Fn() -> bool,
) -> bool {
    if jobs.is_empty() {
        return true;
    }

    if *budget == 0 || stop() {
        return false;
    }

    *budget -= 1;

    let mut reachable = [1_u64; 16];
    let mut best = (usize::MAX, 0);
    let mut index = 0;

    for (i, job) in jobs.iter().enumerate() {
        let mut count = 0;
        let mut seen = 0_u16;

        for opt in &job.options {
            let k = opt.machine;

            if loads[k] >= job.load && opt.conflicts & used == 0 {
                count += 1;

                if seen & (1 << k) == 0 {
                    reachable[k] |= reachable[k] << job.load;
                    seen |= 1 << k;
                }
            }
        }
        if count == 0 {
            return false;
        }
        let key = (count, usize::MAX - job.load);

        if key < best {
            best = key;
            index = i;
        }
    }

    if loads
        .iter()
        .enumerate()
        .any(|(i, &t)| reachable[i] & (1 << t) == 0)
    {
        return false;
    }

    jobs.swap(0, index);
    let (job, rest) = jobs.split_first_mut().unwrap();

    for opt in &job.options {
        if loads[opt.machine] >= job.load && opt.conflicts & used == 0 {
            loads[opt.machine] -= job.load;

            if place(rest, loads, used | opt.conflicts, x, budget, stop) {
                x[opt.column] = 1.;
                return true;
            }
            loads[opt.machine] += job.load;
        }
    }

    jobs.swap(0, index);
    false
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let mut model = Model::read(p, ids)?;

    if let Some(point) = realize(&model, p, ids, &stop) {
        return Some(point);
    }

    // Equal-price load profiles can have very different packing difficulty.
    // Retry once with opposite tie breaking in both tables and the search.
    model.machines.reverse();
    model.jobs.reverse();

    for job in &mut model.jobs {
        job.options.reverse();

        for opt in &mut job.options {
            opt.machine = model.machines.len() - 1 - opt.machine;
        }
    }

    realize(&model, p, ids, &stop)
}

fn realize(
    model: &Model,
    p: &Problem,
    ids: &[usize],
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let total = model.machines.iter().map(|m| m.capacity).sum();
    let mut demand = Table::new(total);
    let mut supply = Table::new(total);

    for job in &model.jobs {
        if stop() {
            return None;
        }

        let skip = job.skip.map(|j| (0, cost(p, j)));
        demand.extend(std::iter::once((job.load, 0)).chain(skip));
    }

    for m in &model.machines {
        if stop() {
            return None;
        }

        supply.extend((0..=m.capacity).map(|t| {
            (
                t,
                if t == 0 {
                    0
                } else {
                    cost(p, m.switch) + t as i64 * m.rate
                },
            )
        }));
    }

    let (price, target) = (0..=total)
        .map(|t| (demand.price[t] + supply.price[t], t))
        .min()
        .filter(|&(c, _)| c < INF / 2)?;

    let mut x = vec![0.; p.num_vars()];
    let mut jobs = Vec::new();

    for (job, load) in model.jobs.iter().rev().zip(demand.recover(target)) {
        if load == 0 {
            x[job.skip?] = 1.;
        } else {
            jobs.push(job);
        }
    }
    let mut loads: Vec<_> = supply.recover(target).collect();
    loads.reverse();

    for (m, &t) in model.machines.iter().zip(&loads) {
        if t > 0 {
            x[m.switch] = 1.;
        }
    }
    if !place(&mut jobs, &mut loads, 0, &mut x, &mut 2048, stop) {
        return None;
    }
    let point = candidate(p, x, ids, 0.)?;
    (point.objective == p.offset() + p.sense().sign() * price as f64).then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    // Two jobs of load 2 and 3. Either can use either machine, but
    // they compete for a slot on the first. Only the second may skip.
    fn example(cap: f64, penalty: f64, maximize: bool) -> Problem {
        let mut c = vec![2., 3., 2., 4., 3., 6., penalty];
        let build = if maximize {
            c.iter_mut().for_each(|v| *v = -*v);
            Problem::maximize
        } else {
            Problem::minimize
        };

        let a = Csr::from_triplets(
            5,
            7,
            [
                (0, 0, -cap),
                (0, 2, 2.),
                (0, 4, 3.),
                (1, 1, -3.),
                (1, 3, 2.),
                (1, 5, 3.),
                (2, 2, 1.),
                (2, 3, 1.),
                (3, 4, 1.),
                (3, 5, 1.),
                (3, 6, 1.),
                (4, 2, 1.),
                (4, 4, 1.),
            ],
        )
        .unwrap();

        let rows = Bounds::new(
            vec![
                f64::NEG_INFINITY,
                f64::NEG_INFINITY,
                1.,
                1.,
                f64::NEG_INFINITY,
            ],
            vec![0., 0., 1., 1., 1.],
        )
        .unwrap();

        build(c, a, rows, Bounds::new(vec![0.; 7], vec![1.; 7]).unwrap())
            .unwrap()
            .with_offset(17.)
            .unwrap()
    }

    #[test]
    fn only_certifies_a_realizable_minimum() {
        let ids = [0, 1, 2, 3, 4, 5, 6];
        let mut solved = 0;

        for maximize in [false, true] {
            for cap in 1..=5 {
                for penalty in [1., 7., 20.] {
                    let p = example(cap as f64, penalty, maximize);
                    let sign = p.sense().sign();
                    let optimum = (0..128)
                        .filter_map(|mask| {
                            let x = (0..7).map(|j| f64::from((mask >> j) & 1)).collect();
                            candidate(&p, x, &ids, 0.).map(|point| sign * point.objective)
                        })
                        .min_by(f64::total_cmp)
                        .unwrap();

                    if let Some(point) = solve(&p, &ids, || false) {
                        solved += 1;
                        assert_eq!(sign * point.objective, optimum);
                    }
                }
            }
        }
        assert!(solved >= 12);
    }

    #[test]
    fn a_conflicting_load_profile_falls_back_to_search() {
        let ids = [0, 1, 2, 3, 4, 5, 6];
        let p = example(5., 20., false);
        assert!(solve(&p, &ids, || false).is_none());
        let result = solve_milp(&p, &ids, Settings::default(), 1000).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.incumbent.unwrap().objective, 29.);
    }

    #[test]
    fn decline_fractional_costs_capacities_and_cancelled_search() {
        let ids = [0, 1, 2, 3, 4, 5, 6];
        let p = example(2., 20., false);
        assert_eq!(solve(&p, &ids, || false).unwrap().objective, 30.);
        assert!(solve(&p, &ids, || true).is_none());
        assert!(solve(&example(2.5, 20., false), &ids, || false).is_none());
        assert!(solve(&example(2., 20.5, false), &ids, || false).is_none());
    }
}
