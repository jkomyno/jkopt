//! Relax fixed-charge assignment by pooling the loads. Each job consumes
//! the same integral load wherever it runs. The cost on each machine is
//! linear in its load once opened. Match the cheapest demand and supply
//! of the same total, then try to realize both in the original model.

mod exchange;
mod patterns;

pub(super) use exchange::Exchange;

use super::{Incumbent, Instant, Problem, Settings, binary, candidate};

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
    fn reverse(&mut self) {
        self.machines.reverse();
        self.jobs.reverse();

        for job in &mut self.jobs {
            job.options.reverse();

            for opt in &mut job.options {
                opt.machine = self.machines.len() - 1 - opt.machine;
            }
        }
    }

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

        let choices = super::repair::disjoint(p)?;

        if choices.groups.len() > 64 {
            return None;
        }

        let mut jobs: Vec<_> = choices
            .groups
            .into_iter()
            .map(|group| Job {
                load: 0,
                skip: None,
                options: Vec::with_capacity(group.len()),
            })
            .collect();

        let mut machines = Vec::new();

        let mut resource = vec![None; n];

        let mut conflicts = vec![0_u128; n];
        let mut bit = 1_u128;

        for i in 0..p.num_rows() {
            let (js, vs) = p.constraints().row(i);

            match (b.lower()[i], b.upper()[i]) {
                (1., 1.) => continue,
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
            match (choices.owner[j], resource[j]) {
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

// Cheap DP transitions share a budget with placements, but no single
// exact packing attempt can consume more than the original DFS limit.
const PLACEMENTS: usize = 16_384;
const WORK: usize = 1_048_576;
const PROBE: usize = 128;
const ROTATIONS: usize = 12;
const RETRIES: usize = 128;
const INF: i64 = i64::MAX / 2;

// A layer buys a machine load or consumes a job load. Prices are
// indexed by the unused supply after this layer. Only paths ending at
// zero unused supply describe a balanced assignment.
struct Layer {
    choices: Vec<(isize, i64)>,
    price: Vec<i64>,
}

impl Layer {
    fn extend(previous: &[i64], choices: Vec<(isize, i64)>) -> Self {
        let mut price = vec![INF; previous.len()];

        for &(change, cost) in &choices {
            for (i, &prev) in previous.iter().enumerate() {
                if prev != INF
                    && let Some(j) = i.checked_add_signed(change)
                    && let Some(entry) = price.get_mut(j)
                {
                    *entry = (*entry).min(prev + cost);
                }
            }
        }
        Self { choices, price }
    }
}

#[derive(Clone, Copy)]
struct Order {
    turn: usize,
    shared: bool,
}

// When moving to another load profile, reserve contested slots for
// jobs delivering more load per slot. Look for identical masks on
// other machines that still need load. This changes ordering alone.
fn preferred_start(job: &Job, loads: &[usize], used: u128, offset: usize) -> usize {
    for i in 0..job.options.len() {
        let j = (offset + i) % job.options.len();
        let opt = &job.options[j];

        if loads[opt.machine] < job.load || opt.conflicts & used != 0 {
            continue;
        }

        let contested = opt.conflicts != 0
            && job.options.iter().any(|o| {
                o.machine != opt.machine && o.conflicts == opt.conflicts && loads[o.machine] > 0
            });
        let dense = job.load >= 2 * opt.conflicts.count_ones() as usize;

        if contested == dense {
            return j;
        }
    }

    offset
}

// Fill the selected loads exactly. Branch on the most constrained job
// and reject a residual load unreachable even ignoring mutual conflicts.
fn place(
    jobs: &mut [&Job],
    loads: &mut [usize],
    used: u128,
    order: Order,
    x: &mut [f64],
    budget: &mut usize,
    stop: &impl Fn() -> bool,
) -> bool {
    if jobs.is_empty() {
        return true;
    }

    if *budget == 0 || stop() {
        *budget = 0;
        return false;
    }

    *budget -= 1;

    let Order { turn, shared } = order;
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

        let priority = if shared {
            job.load * 256 / job.options[0].conflicts.count_ones().max(1) as usize
        } else {
            job.load
        };

        let key = (count, usize::MAX - priority);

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

    // When the number of options divides the remaining depth, every
    // regular rotation starts at the same column. Mix depth and probe
    // number for the short retries, keeping 20 high bits of a 32-bit
    // multiplicative hash so the order is identical on 32/64-bit hosts.
    let start = if turn <= ROTATIONS {
        turn * rest.len()
    } else {
        let key = turn * 64 + rest.len();
        ((key as u32).wrapping_mul(0x9e37_79b9) >> 12) as usize
    };

    let offset = start % job.options.len();
    let offset = if shared {
        preferred_start(job, loads, used, offset)
    } else {
        offset
    };

    for opt in job.options[offset..].iter().chain(&job.options[..offset]) {
        if loads[opt.machine] >= job.load && opt.conflicts & used == 0 {
            loads[opt.machine] -= job.load;

            if place(rest, loads, used | opt.conflicts, order, x, budget, stop) {
                x[opt.column] = 1.;
                return true;
            }
            loads[opt.machine] += job.load;
        }
    }

    jobs.swap(0, index);
    false
}

pub(super) fn solve(
    p: &Problem,
    ids: &[usize],
    lower: &mut f64,
    probes: &mut Probes,
    exchange: &mut Option<Exchange>,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let mut model = Model::read(p, ids)?;

    if let Some(point) = realize(&model, p, ids, lower, probes, &stop) {
        return Some(point);
    }

    // Equal-price profiles can have very different packing difficulty.
    // Retry once with the reverse traversal if the first search ran out of work.
    model.reverse();
    let point = realize(&model, p, ids, lower, probes, &stop);

    if point.is_none() && lower.is_finite() {
        // Keep the original order for the later pair search, even if
        // the reverse traversal ran out of time.
        model.reverse();
        *exchange = Exchange::new(p, model);
    }

    point
}

// For any set of unit packing rows, the sum of the minimum occupancies
// of the selected jobs cannot exceed the number of rows. Intersections
// of two jobs' possible rows expose contested time windows without
// depending on column order, slot labels or even a time axis.
fn overloaded(jobs: &[&Job], loads: &[usize]) -> bool {
    let fits = |job: &Job, opt: &Placement| loads[opt.machine] >= job.load;
    let mut storage = [0_u128; 64];
    let masks = &mut storage[..jobs.len()];

    for (mask, job) in masks.iter_mut().zip(jobs) {
        *mask = job
            .options
            .iter()
            .filter(|o| fits(job, o))
            .fold(0, |mask, o| mask | o.conflicts);
    }

    // Many pairs induce the same time window. A collision only
    // evicts the previous mask, never skips a different inequality.
    let mut checked = [0u128; 64];

    for (i, &first) in masks.iter().enumerate() {
        for &second in &masks[..=i] {
            let mask = first & second;

            if mask == 0 {
                continue;
            }
            let key = (mask.trailing_zeros() + 13 * mask.count_ones()) as usize % checked.len();

            if checked[key] == mask {
                continue;
            }
            checked[key] = mask;

            let mut available = mask.count_ones();

            for job in jobs {
                let mut need = u32::MAX;

                for o in &job.options {
                    if fits(job, o) {
                        need = need.min((o.conflicts & mask).count_ones());

                        if need == 0 {
                            break;
                        }
                    }
                }
                if need > available {
                    return true;
                }
                available -= need;
            }
        }
    }
    false
}

fn slots(mut mask: u128) -> impl Iterator<Item = usize> {
    std::iter::from_fn(move || {
        if mask == 0 {
            return None;
        }
        let index = mask.trailing_zeros() as usize;
        mask &= mask - 1;
        Some(index)
    })
}

// Any nonnegative slot prices give an exact necessary condition:
// the sum of each job's cheapest placement cannot exceed the price
// of all available slots. Search for a separating vector by raising
// prices on overloaded slots. Only the exact inequality can prune.
fn priced_out(jobs: &[&Job], loads: &[usize], stop: &impl Fn() -> bool) -> bool {
    // At most 64 jobs contribute UNIT each to any one slot per round.
    // Even the sum over all 128 slots after 64 rounds fits in i32.
    const UNIT: i32 = 256;
    let mut prices = [0_i32; 128];
    // Ties beyond UNIT get zero price increment. Store just the masks
    // we might use, so a second pass need not reprice every option.
    let mut winners = [0u128; UNIT as usize];

    for _ in 0..64 {
        if stop() {
            return false;
        }

        let mut slack = prices.iter().sum::<i32>();
        let mut excess = [-UNIT; 128];

        for job in jobs {
            let options = job.options.iter().filter(|o| loads[o.machine] >= job.load);
            let cost = |opt: &Placement| slots(opt.conflicts).map(|i| prices[i]).sum::<i32>();
            let mut best = i32::MAX;
            let mut ties = 0;

            for opt in options {
                let price = cost(opt);

                if price < best {
                    best = price;
                    ties = 0;
                }
                if price == best {
                    if ties < winners.len() {
                        winners[ties] = opt.conflicts;
                    }
                    ties += 1;
                }
            }
            // Also covers the case of no eligible option. All remaining
            // minima are nonnegative, so we never accumulate a negative sum.
            if best > slack {
                return true;
            }
            slack -= best;

            // Rounding affects the search direction only.
            let share = UNIT / ties as i32;

            if share > 0 {
                for &mask in &winners[..ties] {
                    for i in slots(mask) {
                        excess[i] += share;
                    }
                }
            }
        }

        let mut changed = false;

        for (price, change) in prices.iter_mut().zip(excess) {
            let next = (*price + change).max(0);
            changed |= next != *price;
            *price = next;
        }

        // Every tie and update is deterministic at a fixed price.
        if !changed {
            break;
        }
    }
    false
}

struct Profiles<'a> {
    model: &'a Model,
    layers: Vec<Layer>,
    selected: Vec<usize>,
    x: Vec<f64>,
    budget: usize,
    next: i64,
    prices: [i32; 64],
    deferred: bool,
}

impl Profiles<'_> {
    // Enumerate all balanced profiles in increasing price bands.
    // The DP minimum of every unexplored subtree is a lower bound.
    // A cutoff leaves the current band possible. Other profiles in
    // this band can still attain the lower bound.
    fn search(
        &mut self,
        depth: usize,
        supply: usize,
        allowance: i64,
        probes: &mut Probes,
        stop: &impl Fn() -> bool,
    ) -> bool {
        // A cheaper leaf was exhausted in an earlier price band.
        // Partial profiles still need traversal to discover the next band.
        if depth == 0 && allowance > 0 {
            return false;
        }

        if self.budget == 0 || stop() {
            self.budget = 0;
            return false;
        }
        self.budget -= 1;

        if !self.deferred && depth == self.model.machines.len() && self.budget < WORK - PROBE {
            let jobs: Vec<_> = self
                .model
                .jobs
                .iter()
                .zip(&self.selected[depth..])
                .filter_map(|(job, &load)| (load != 0).then_some(job))
                .collect();

            if overloaded(&jobs, &[usize::MAX; 16]) {
                return false;
            }
        }

        if depth == 0 {
            let (loads, selected) = self.selected.split_at_mut(self.model.machines.len());
            let mut jobs = Vec::new();

            self.x.fill(0.);

            for (machine, &load) in self.model.machines.iter().zip(loads.iter()) {
                if load > 0 {
                    self.x[machine.switch] = 1.;
                }
            }
            for (job, &load) in self.model.jobs.iter().zip(selected.iter()).rev() {
                if load == 0 {
                    self.x[job.skip.expect("skip option")] = 1.;
                } else {
                    jobs.push(job);
                }
            }

            // A completed probe excludes this profile. After a cutoff
            // spend only a few short probes on each equal-price alternative.
            let shared = self.deferred;
            let attempts = if shared { 16 } else { ROTATIONS + 2 + RETRIES };

            for attempt in 0..attempts {
                let (turn, cap) = match attempt {
                    i if shared => (ROTATIONS + 1 + i, 64),
                    0 => (0, PROBE),
                    1..=ROTATIONS => (attempt, 2 * PROBE),
                    i if i == ROTATIONS + 1 => (0, PLACEMENTS),
                    i => (i - 1, 64),
                };

                if attempt == 4 {
                    if probes.excludes(&jobs, loads) {
                        return false;
                    }

                    if let Some(solved) =
                        patterns::solve(&jobs, loads, &mut self.x, &mut self.prices, stop)
                    {
                        return solved;
                    }
                }

                let before = self.budget.min(cap);
                let mut probe = before;

                if place(
                    &mut jobs,
                    loads,
                    0,
                    Order { turn, shared },
                    &mut self.x,
                    &mut probe,
                    stop,
                ) {
                    return true;
                }
                self.budget -= before - probe;

                if stop() {
                    self.budget = 0;
                }
                if probe > 0 || self.budget == 0 {
                    return false;
                }

                if !shared
                    && attempt == 0
                    && (overloaded(&jobs, loads) || priced_out(&jobs, loads, stop))
                {
                    return false;
                }
            }
            // Bound all additional visits, including paths through
            // the price DP, so reverse traversal still has time to run.
            self.deferred = true;
            self.budget = self.budget.min(4096);
            return false;
        }

        for k in 0..self.layers[depth].choices.len() {
            let (change, cost) = self.layers[depth].choices[k];
            let Some(before) = supply.checked_add_signed(-change) else {
                continue;
            };
            let Some(&price) = self.layers[depth - 1].price.get(before) else {
                continue;
            };

            if price == INF {
                continue;
            }
            let excess = price + cost - allowance;

            if excess > 0 {
                self.next = self.next.min(excess);
                continue;
            }

            self.selected[depth - 1] = change.unsigned_abs();

            if self.search(depth - 1, before, allowance - cost, probes, stop) {
                return true;
            }
            if self.budget == 0 {
                break;
            }
        }
        false
    }
}

fn realize(
    model: &Model,
    p: &Problem,
    ids: &[usize],
    lower: &mut f64,
    probes: &mut Probes,
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let total: usize = model.machines.iter().map(|m| m.capacity).sum();
    let mut price = vec![INF; total + 1];
    price[0] = 0;

    let mut layers = vec![Layer {
        choices: vec![],
        price,
    }];

    let supply = model.machines.iter().map(|m| {
        (0..=m.capacity)
            .map(|t| {
                let price = if t == 0 {
                    0
                } else {
                    cost(p, m.switch) + t as i64 * m.rate
                };
                (t as isize, price)
            })
            .collect()
    });

    let demand = model.jobs.iter().map(|job| {
        let skip = job.skip.map(|j| (0, cost(p, j)));
        std::iter::once((-(job.load as isize), 0))
            .chain(skip)
            .collect()
    });

    for choices in supply.chain(demand) {
        if stop() {
            return None;
        }

        layers.push(Layer::extend(&layers.last()?.price, choices));
    }

    let mut price = layers.last()?.price[0];
    let depth = layers.len() - 1;
    let mut profiles = Profiles {
        model,
        layers,
        selected: vec![0; depth],
        x: vec![0.; p.num_vars()],
        budget: WORK,
        next: INF,
        prices: [0; 64],
        deferred: false,
    };

    while price < INF && profiles.budget > 0 {
        // Only fully excluded bands can raise the bound inherited by
        // branch and bound. A cutoff leaves the current band possible.
        *lower = lower.max(p.sense().sign() * p.offset() + price as f64);
        profiles.next = INF;

        if profiles.search(depth, 0, price, probes, stop) {
            let point = candidate(p, profiles.x, ids, 0.)?;
            return (point.objective == p.offset() + p.sense().sign() * price as f64)
                .then_some(point);
        }
        if profiles.deferred || profiles.next == INF {
            break;
        }
        price += profiles.next;
    }
    None
}

pub(super) struct Probes {
    pub(super) settings: Settings,
    pub(super) start: Instant,
    pub(super) iterations: u64,
}

impl Probes {
    // Every schedule must satisfy the job equalities, prescribed loads
    // and shared slot limits simultaneously. Only a verified separator
    // rules out a profile. Leave at least half the pivots for the tree.
    fn excludes(&mut self, jobs: &[&Job], loads: &[usize]) -> bool {
        let limit = self.settings.iteration_limit / 2;

        if self.iterations >= limit || self.settings.expired(self.start) {
            return false;
        }

        let Some(p) = relaxation(jobs, loads) else {
            return false;
        };
        let Ok(mut simplex) = super::super::simplex::Simplex::new(&p) else {
            return false;
        };

        let mut settings = self.settings.clone();
        settings.iteration_limit = limit.min(self.iterations + 512);

        let result = simplex.solve_after(&p, &settings, self.start, self.iterations);
        self.iterations = result.iterations;

        // The exclusion can raise an integer lower bound. Require a
        // strictly positive margin under exact dyadic arithmetic.
        matches!(result.certificate, Some(crate::Certificate::Infeasible { y })
            if super::super::certificate::balance::verifies(&p, &y))
    }
}

fn relaxation(jobs: &[&Job], loads: &[usize]) -> Option<Problem> {
    use crate::{Bounds, Csr};

    let equalities = jobs.len() + loads.len();
    let mut entries = Vec::new();
    let mut n = 0;
    let mut rows = equalities;

    for (i, job) in jobs.iter().enumerate() {
        for o in &job.options {
            if loads[o.machine] < job.load {
                continue;
            }

            entries.push((i, n, 1.));
            entries.push((jobs.len() + o.machine, n, job.load as f64));

            for k in slots(o.conflicts) {
                rows = rows.max(equalities + k + 1);
                entries.push((equalities + k, n, 1.));
            }

            n += 1;
        }
    }

    let mut rhs = vec![1.; jobs.len()];
    rhs.extend(loads.iter().map(|&t| t as f64));
    let mut lo = rhs.clone();
    lo.resize(rows, f64::NEG_INFINITY);
    rhs.resize(rows, 1.);

    Problem::minimize(
        vec![0.; n],
        Csr::from_triplets(rows, n, entries).ok()?,
        Bounds::new(lo, rhs).ok()?,
        Bounds::nonnegative(n),
    )
    .ok()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    fn probes() -> Probes {
        Probes {
            settings: Settings::default(),
            start: Instant::now(),
            iterations: 0,
        }
    }

    #[test]
    fn relaxation_checks_loads_and_shared_slots_within_the_pivot_budget() {
        let job = Job {
            load: 1,
            skip: None,
            options: (0..3)
                .map(|machine| Placement {
                    machine,
                    column: machine,
                    conflicts: if machine < 2 { 1 << 127 } else { 1 },
                })
                .collect(),
        };
        let jobs = [&job, &job];
        let mut trial = probes();
        trial.settings.iteration_limit = 1;
        assert!(!trial.excludes(&jobs, &[1, 1, 0]));
        assert_eq!(trial.iterations, 0);
        trial.settings.iteration_limit = 100;
        assert!(trial.excludes(&jobs, &[1, 1, 0]));
        let first = trial.iterations;
        assert!(first > 0);
        assert!(!trial.excludes(&jobs, &[1, 0, 1]));
        assert!(trial.iterations > first && trial.iterations <= 50);
    }

    fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
        let mut lower = f64::NEG_INFINITY;
        let result = super::solve(p, ids, &mut lower, &mut probes(), &mut None, stop);

        if let Some(point) = &result {
            assert_eq!(lower, point.objective * p.sense().sign());
        }
        result
    }

    // Two jobs of load 2 and 3. Either can use either machine, but
    // they compete for a slot on the first. Only the second may skip.
    #[test]
    fn simultaneous_moves_charge_each_switch_once_and_recheck_the_original_rows() {
        let ids = [0, 1, 2, 3, 4, 5, 6];

        for maximize in [false, true] {
            let p = example(5., 20., maximize);
            let sign = p.sense().sign();
            let start = candidate(&p, vec![1., 0., 1., 0., 0., 0., 1.], &ids, 0.).unwrap();
            let mut exchange = Exchange::new(&p, Model::read(&p, &ids).unwrap()).unwrap();
            let lower = sign * p.offset() + 12.;
            let next = exchange.improve(&p, &ids, &start, lower, || false).unwrap();
            assert_eq!(next.objective, sign * lower);
            assert_eq!(next.x, [1., 1., 0., 1., 1., 0., 0.]);
            assert!(exchange.improve(&p, &ids, &next, lower, || false).is_none());
            assert!(
                Exchange::new(&p, Model::read(&p, &ids).unwrap())
                    .unwrap()
                    .improve(&p, &ids, &start, lower, || true)
                    .is_none()
            );
        }
    }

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
    fn shared_slots_go_to_dense_jobs_only_while_contested() {
        let mut job = Job {
            load: 2,
            skip: None,
            options: [1, 1, 2]
                .into_iter()
                .enumerate()
                .map(|(machine, conflicts)| Placement {
                    machine,
                    conflicts,
                    column: machine,
                })
                .collect(),
        };
        assert_eq!(preferred_start(&job, &[2, 2, 2], 0, 2), 0);
        assert_eq!(preferred_start(&job, &[2, 0, 2], 0, 2), 2);
        assert_eq!(preferred_start(&job, &[2, 2, 2], 1, 2), 2);
        job.load = 1;
        assert_eq!(preferred_start(&job, &[2, 2, 2], 0, 0), 2);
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
        assert_eq!(solved, 30);
    }

    #[test]
    fn a_conflicting_load_profile_requires_a_more_expensive_assignment() {
        let ids = [0, 1, 2, 3, 4, 5, 6];
        let p = example(5., 20., false);
        assert_eq!(solve(&p, &ids, || false).unwrap().objective, 29.);
        let result = solve_milp(&p, &ids, Settings::default(), 1000).unwrap();
        assert_eq!(result.status, MilpStatus::Optimal);
        assert_eq!(result.incumbent.unwrap().objective, 29.);
    }

    #[test]
    fn interrupted_profiles_do_not_exclude_a_feasible_price() {
        let ids = [0, 1, 2, 3, 4, 5, 6];
        let p = example(5., 20., false);

        for at in 0..50 {
            let count = std::cell::Cell::new(0);
            let mut lower = f64::NEG_INFINITY;
            let result = super::solve(&p, &ids, &mut lower, &mut probes(), &mut None, || {
                count.set(count.get() + 1);
                count.get() > at
            });
            assert!(lower <= 29.);

            if let Some(point) = result {
                assert_eq!(point.objective, 29.);
            }
        }
    }

    #[test]
    fn rotated_probe_recovers_after_a_cutoff() {
        let job = |start, masks: [u128; 2]| Job {
            load: 1,
            skip: None,
            options: masks
                .into_iter()
                .enumerate()
                .map(|(i, conflicts)| Placement {
                    column: start + i,
                    machine: 0,
                    conflicts,
                })
                .collect(),
        };
        let a = job(0, [1, 2]);
        let b = job(2, [1, 5]);
        let mut jobs = [&a, &b];
        let mut loads = [2];
        let mut x = [0.; 4];
        let mut budget = 2;
        assert!(!place(
            &mut jobs,
            &mut loads,
            0,
            Order {
                turn: 0,
                shared: false
            },
            &mut x,
            &mut budget,
            &|| false
        ));
        assert_eq!(budget, 0);
        assert_eq!(loads, [2]);
        assert_eq!(x, [0.; 4]);
        budget = 2;
        assert!(place(
            &mut jobs,
            &mut loads,
            0,
            Order {
                turn: 1,
                shared: false
            },
            &mut x,
            &mut budget,
            &|| false
        ));
        assert_eq!(x, [0., 1., 1., 0.]);

        // A third job makes the depth a multiple of the option count.
        // Regular rotations now all pick the blocked prefix.
        let c = job(4, [8, 16]);
        let mut jobs = [&a, &b, &c];
        let mut loads = [3];
        let mut x = [0.; 6];
        let mut probe = |turn| {
            let mut visits = 3;
            place(
                &mut jobs,
                &mut loads,
                0,
                Order {
                    turn,
                    shared: false,
                },
                &mut x,
                &mut visits,
                &|| false,
            )
        };
        assert!(!(0..=ROTATIONS).any(&mut probe));
        assert!((ROTATIONS + 1..=ROTATIONS + RETRIES).any(probe));
        assert_eq!(loads, [0]);
        assert_eq!(x[1], 1.);
        assert_eq!(x[2] + x[3], 1.);
        assert_eq!(x[4] + x[5], 1.);
    }

    #[test]
    fn collective_slot_shortage_survives_individual_alternatives() {
        let job = Job {
            load: 1,
            skip: None,
            options: vec![
                Placement {
                    column: 0,
                    machine: 0,
                    conflicts: 1,
                },
                Placement {
                    column: 1,
                    machine: 1,
                    conflicts: 2,
                },
            ],
        };
        assert!(!overloaded(&[&job, &job], &[1, 1]));
        assert!(overloaded(&[&job, &job, &job], &[2, 2]));
        assert!(overloaded(&[&job, &job], &[0, 2]));
    }

    #[test]
    fn prices_expose_a_shortage_hidden_by_uncontested_slots() {
        let job = Job {
            load: 1,
            skip: None,
            options: [1 | 4, 2 | 8, 1 | 16, 2 | 32]
                .into_iter()
                .enumerate()
                .map(|(column, conflicts)| Placement {
                    column,
                    machine: 0,
                    conflicts,
                })
                .collect(),
        };
        // All six slots are reachable. Each job needs one of the
        // first two, even though no single slot is compulsory.
        let jobs = [&job; 3];
        assert!(!overloaded(&jobs, &[3]));
        assert!(priced_out(&jobs, &[3], &|| false));
        assert!(!priced_out(&jobs[..2], &[2], &|| false));
        assert!(!priced_out(&jobs, &[3], &|| true));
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
