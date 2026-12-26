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

    // Multiple options on the same machine can claim a slot without
    // coupling that machine's schedule to any other machine.
    fn machine_slots(&self) -> ([u128; 16], u128) {
        let mut masks = [0; 16];

        for job in &self.jobs {
            for option in &job.options {
                masks[option.machine] |= option.conflicts;
            }
        }

        let mut seen = 0;
        let mut shared = 0;

        for mask in masks {
            shared |= seen & mask;
            seen |= mask;
        }

        (masks, shared)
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

// Each price is the cheapest way to have exactly this much spare
// energy and at least this many unused slots in the selected window.
#[derive(Clone, Copy, Default)]
struct Balance {
    energy: usize,
    slots: usize,
}

struct Layer {
    selection: usize,
    choices: Vec<(isize, i64)>,
    price: Vec<i64>,
    width: usize,
    need: isize,
}

impl Layer {
    fn extend(&self, selection: usize, choices: Vec<(isize, i64)>, need: isize) -> Self {
        let width = self.width;

        let mut price = vec![INF; self.price.len()];

        for &(change, cost) in &choices {
            if change.unsigned_abs() >= width {
                continue;
            }

            let delta = if change == 0 { 0 } else { need };
            let from = (-change).max(0) as usize;
            let to = change.max(0) as usize;

            for (s, row) in price.chunks_exact_mut(width).enumerate() {
                let prior = s.saturating_add_signed(delta);
                let Some(previous) = self.price.chunks_exact(width).nth(prior) else {
                    break;
                };

                for (entry, &prev) in row[to..].iter_mut().zip(&previous[from..]) {
                    if prev != INF {
                        *entry = (*entry).min(prev + cost);
                    }
                }
            }
        }
        Self {
            selection,
            choices,
            price,
            width,
            need,
        }
    }

    fn before(&self, end: Balance, change: isize) -> Option<Balance> {
        let energy = end.energy.checked_add_signed(-change)?;
        let delta = if change == 0 { 0 } else { self.need };
        let slots = end.slots.saturating_add_signed(delta);

        (energy < self.width).then_some(Balance { energy, slots })
    }

    fn at(&self, state: Balance) -> Option<i64> {
        self.price
            .get(state.slots * self.width + state.energy)
            .copied()
            .filter(|&v| v != INF)
    }
}

#[derive(Clone, Copy, Default)]
struct Window(u128);

impl Window {
    fn weight(self, mask: u128) -> usize {
        (mask & self.0).count_ones() as usize
    }

    fn need(self, job: &Job) -> usize {
        if self.0 == 0 {
            return 0;
        }

        job.options
            .iter()
            .map(|o| self.weight(o.conflicts))
            .min()
            .unwrap_or_default()
    }

    fn strongest(model: &Model, layers: &[Layer], stop: &impl Fn() -> bool) -> Option<Self> {
        let mut state = Balance::default();
        let mut jobs = Vec::with_capacity(model.jobs.len());

        for (i, job) in model.jobs.iter().enumerate().rev() {
            let index = model.machines.len() + i;
            let layer = &layers[index + 1];
            let best = layer.at(state)?;
            let (change, before) = layer.choices.iter().find_map(|&(change, cost)| {
                let before = layer.before(state, change)?;

                (layers[index].at(before)? + cost == best).then_some((change, before))
            })?;

            if change != 0 {
                jobs.push(job);
            }

            state = before;
        }

        // Rank valid inequalities by squared overload per slot. The
        // score only selects a window and never excludes a profile.
        let mut window = None;
        let mut score = (0, 1);

        visit_windows(&jobs, &[usize::MAX; 16], |mask| {
            if stop() {
                return true;
            }

            let candidate = Self(mask);
            let cap = candidate.weight(u128::MAX) as u64;
            let need = jobs
                .iter()
                .map(|job| candidate.need(job) as u64)
                .sum::<u64>();
            let excess = need.saturating_sub(cap).pow(2);

            if excess * score.1 > score.0 * cap {
                window = Some(candidate);
                score = (excess, cap);
            }
            false
        });

        window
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
fn visit_windows(jobs: &[&Job], loads: &[usize], mut visit: impl FnMut(u128) -> bool) -> bool {
    let mut storage = [0_u128; 64];
    let masks = &mut storage[..jobs.len()];

    for (mask, job) in masks.iter_mut().zip(jobs) {
        *mask = job
            .options
            .iter()
            .filter(|o| loads[o.machine] >= job.load)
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

            if visit(mask) {
                return true;
            }
        }
    }
    false
}

fn overloaded(jobs: &[&Job], loads: &[usize]) -> bool {
    visit_windows(jobs, loads, |mask| {
        let mut available = mask.count_ones();

        for job in jobs {
            let mut need = u32::MAX;

            for o in &job.options {
                if loads[o.machine] >= job.load {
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
        false
    })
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

// Allow temporary overloads, but never use this search to exclude a profile.
fn rebalance(jobs: &[&Job], loads: &[usize], x: &mut [f64], stop: &impl Fn() -> bool) -> bool {
    let mut excess = [0i32; 16];
    let mut occupied = [0i32; 128];
    let mut chosen = [0; 64];
    let mut release = [0; 64];
    let mut state = 1u32;
    let mut draw = || {
        state = exchange::tie(state);
        state >> 8
    };

    for (balance, &target) in excess.iter_mut().zip(loads) {
        *balance = -(target as i32);
    }

    for (j, job) in jobs.iter().enumerate() {
        chosen[j] = draw() as usize % job.options.len();
        let opt = &job.options[chosen[j]];
        excess[opt.machine] += job.load as i32;

        for slot in slots(opt.conflicts) {
            occupied[slot] += 1;
        }
    }

    for step in 0..PLACEMENTS {
        if step % PROBE == 0 && stop() {
            break;
        }

        let mut blocked = 0u64;
        let mut available = 0u64;

        for (j, job) in jobs.iter().enumerate() {
            let opt = &job.options[chosen[j]];

            if excess[opt.machine] > 0 || slots(opt.conflicts).any(|s| occupied[s] > 1) {
                blocked |= 1 << j;

                if release[j] <= step {
                    available |= 1 << j;
                }
            }
        }

        // Total job load equals total requested load. With no excess,
        // every machine must therefore meet its target exactly.
        if blocked == 0 {
            for (j, job) in jobs.iter().enumerate() {
                x[job.options[chosen[j]].column] = 1.;
            }
            return true;
        }

        // Let other jobs move before undoing the last few changes.
        if available == 0 {
            available = blocked;
        }
        let pick = (draw() % available.count_ones()) as usize;
        let j = slots(available.into())
            .nth(pick)
            .expect("nonempty selection");

        let job = jobs[j];
        release[j] = step + 4;
        let old = &job.options[chosen[j]];
        excess[old.machine] -= job.load as i32;

        for s in slots(old.conflicts) {
            occupied[s] -= 1;
        }

        // Minimize total absolute load error plus a charge for each
        // colliding pair. Only the ordering depends on the weight.
        let mut best = (i32::MAX, u32::MAX, chosen[j]);

        for (i, opt) in job.options.iter().enumerate() {
            if i != chosen[j] && loads[opt.machine] >= job.load {
                let conflicts = slots(opt.conflicts).map(|s| occupied[s]).sum::<i32>();
                let load = excess[opt.machine];
                let score = (load + job.load as i32).abs() - load.abs() + 4 * conflicts;
                best = best.min((score, draw(), i));
            }
        }

        chosen[j] = best.2;
        let next = &job.options[best.2];
        excess[next.machine] += job.load as i32;

        for s in slots(next.conflicts) {
            occupied[s] += 1;
        }
    }
    false
}

// An infeasibility ray can suggest prices for neighboring profiles.
// Only the recomputed integer inequality may discard one of them.
struct Separator {
    machine: [i64; 16],
    slot: [i64; 128],
}

impl Separator {
    fn new(prices: &[f64], machines: usize) -> Self {
        let (load, slots) = prices.split_at(machines);
        let mut machine = [0; 16];
        let mut slot = [0; 128];

        // Even 64 jobs with 128 slots and load 63 fit in i64 when
        // each price is rounded and saturated to a signed 32-bit word.
        for (price, value) in machine.iter_mut().zip(load) {
            *price = i64::from(value.round() as i32);
        }

        for (price, value) in slot.iter_mut().zip(slots) {
            *price = -i64::from(value.round() as i32).min(0);
        }

        Self { machine, slot }
    }

    fn charge(&self, mask: u128) -> i64 {
        slots(mask).map(|i| self.slot[i]).sum()
    }

    fn price(&self, job: &Job, opt: &Placement) -> i64 {
        self.charge(opt.conflicts) - job.load as i64 * self.machine[opt.machine]
    }

    fn quote(&self, jobs: &[&Job], loads: &[usize]) -> Option<Quote<'_>> {
        // Summed over a schedule the machine terms cancel exactly.
        // Every slot has a nonnegative price and can be used at most once.
        let mut slack = self.slot.iter().sum::<i64>();
        let mut minimum = [0; 64];
        let mut reachable = [0; 16];

        for (&load, &price) in loads.iter().zip(&self.machine) {
            slack -= load as i64 * price;
        }

        for (i, job) in jobs.iter().enumerate() {
            minimum[i] = job
                .options
                .iter()
                .filter(|opt| loads[opt.machine] >= job.load)
                .map(|opt| {
                    reachable[opt.machine] |= opt.conflicts;
                    self.price(job, opt)
                })
                .min()?;
            slack -= minimum[i];
        }

        (slack >= 0).then_some(Quote {
            prices: self,
            minimum,
            reachable,
            slack,
        })
    }
}

struct Quote<'a> {
    prices: &'a Separator,
    minimum: [i64; 64],
    reachable: [u128; 16],
    slack: i64,
}

impl Quote<'_> {
    fn accepts(&self, i: usize, job: &Job, opt: &Placement) -> bool {
        self.prices.price(job, opt) <= self.minimum[i] + self.slack
    }

    fn limits(&self, loads: &[usize], group: u16) -> impl Fn(u64) -> bool + '_ {
        let mut inside = 0;
        let mut outside = 0;
        let mut charge = 0;

        for (i, &load) in loads.iter().enumerate() {
            if group & (1 << i) != 0 {
                inside |= self.reachable[i];
                charge += self.prices.machine[i] * load as i64;
            } else {
                outside |= self.reachable[i];
            }
        }

        // Other machines cannot use this group's private slots. Their
        // unused price plus all departures from job minima fit in slack.
        let low = self.prices.charge(inside & !outside) - self.slack;
        let high = self.prices.charge(inside);

        move |set| {
            let needed = slots(u128::from(set)).map(|i| self.minimum[i]).sum::<i64>() + charge;
            (low..=high).contains(&needed)
        }
    }
}

struct Profiles<'a> {
    separator: Option<Separator>,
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
        supply: Balance,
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
            return self.schedule(probes, stop);
        }

        for k in 0..self.layers[depth].choices.len() {
            let (change, cost) = self.layers[depth].choices[k];
            let Some(before) = self.layers[depth].before(supply, change) else {
                continue;
            };
            let Some(price) = self.layers[depth - 1].at(before) else {
                continue;
            };

            let excess = price + cost - allowance;

            if excess > 0 {
                self.next = self.next.min(excess);
                continue;
            }

            self.selected[self.layers[depth].selection] = change.unsigned_abs();

            if self.search(depth - 1, before, allowance - cost, probes, stop) {
                return true;
            }
            if self.budget == 0 {
                break;
            }
        }
        false
    }

    // Keep the placement and price buffers out of the recursive
    // profile search. Only a complete profile needs this workspace.
    fn schedule(&mut self, probes: &mut Probes, stop: &impl Fn() -> bool) -> bool {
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

        let quote = if let Some(cut) = &self.separator {
            let Some(quote) = cut.quote(&jobs, loads) else {
                return false;
            };
            Some(quote)
        } else {
            None
        };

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
                if let Some(cut) = probes.separator(&jobs, loads) {
                    self.separator = Some(cut);
                    return false;
                }

                // With disjoint slots, every cover of locally packable
                // job sets admits a schedule. Try the cover first and
                // reserve the repair for an inconclusive search.
                let (_, overlap) = self.model.machine_slots();

                if overlap != 0 && rebalance(&jobs, loads, &mut self.x, stop) {
                    return true;
                }

                if let Some(solved) = patterns::solve(
                    &jobs,
                    loads,
                    &mut self.x,
                    &mut self.prices,
                    quote.as_ref(),
                    stop,
                ) {
                    return solved;
                }

                if overlap == 0 && rebalance(&jobs, loads, &mut self.x, stop) {
                    return true;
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
        false
    }
}

fn prices(
    model: &Model,
    p: &Problem,
    window: Window,
    stop: &impl Fn() -> bool,
) -> Option<Vec<Layer>> {
    let total: usize = model.machines.iter().map(|m| m.capacity).sum();

    if stop() {
        return None;
    }

    let width = total + 1;
    let states = width * (window.weight(u128::MAX) + 1);
    let depth = model.machines.len() + model.jobs.len();

    // Limit a stronger relaxation to 2 MiB of prices and at most
    // twice the profile budget in scalar transitions.
    if states * (depth + 1) > 262_144 || states * (total + 2 * depth) > 2 * WORK {
        return None;
    }

    let mut price = vec![INF; states];
    price[0] = 0;
    let mut layers = Vec::with_capacity(depth + 1);
    layers.push(Layer {
        selection: 0,
        choices: vec![],
        price,
        width,
        need: 0,
    });

    // Put machines with shared slots first. Counting an overlapping
    // slot twice could otherwise hide a shortage on a later machine.
    let mut masks = [0u128; 16];
    let mut order: [usize; 16] = std::array::from_fn(|i| i);
    let order = &mut order[..model.machines.len()];

    if states > width {
        let (slots, shared) = model.machine_slots();
        masks = slots.map(|mask| mask & window.0);
        order.sort_by_key(|&i| masks[i] & shared == 0);
    }

    let mut reachable = 0u128;

    for &i in order.iter() {
        let m = &model.machines[i];

        if stop() {
            return None;
        }

        let choices = (0..=m.capacity)
            .map(|t| {
                let price = if t == 0 {
                    0
                } else {
                    cost(p, m.switch) + t as i64 * m.rate
                };
                (t as isize, price)
            })
            .collect();

        let mut layer = layers
            .last()?
            .extend(i, choices, -(window.weight(masks[i]) as isize));

        // A prefix cannot offer more distinct slots than the union
        // of its machines, even when every one of them is active.
        reachable |= masks[i];
        let limit = (window.weight(reachable) + 1) * width;
        layer.price[limit..].fill(INF);
        layers.push(layer);
    }

    for job in &model.jobs {
        if stop() {
            return None;
        }

        let skip = job.skip.map(|j| (0, cost(p, j)));
        let choices = std::iter::once((-(job.load as isize), 0))
            .chain(skip)
            .collect();
        layers.push(
            layers
                .last()?
                .extend(layers.len() - 1, choices, window.need(job) as isize),
        );
    }

    Some(layers)
}

fn realize(
    model: &Model,
    p: &Problem,
    ids: &[usize],
    lower: &mut f64,
    probes: &mut Probes,
    stop: &impl Fn() -> bool,
) -> Option<Incumbent> {
    let layers = prices(model, p, Window::default(), stop)?;
    let mut first_band = true;
    let mut price = layers.last()?.price[0];
    let depth = layers.len() - 1;
    let mut profiles = Profiles {
        separator: None,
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

        if profiles.search(depth, Balance::default(), price, probes, stop) {
            let point = candidate(p, profiles.x, ids, 0.)?;
            return (point.objective == p.offset() + p.sense().sign() * price as f64)
                .then_some(point);
        }
        if profiles.deferred || profiles.next == INF {
            break;
        }
        price += profiles.next;

        // Only pay for the extra slot dimension after cheap probes
        // rule out the cheapest energy profile.
        if first_band && profiles.budget > 0 && !stop() {
            first_band = false;

            if let Some(window) = Window::strongest(model, &profiles.layers, stop)
                && let Some(layers) = prices(model, p, window, stop)
                && let Some(bound) = layers.last()?.at(Balance::default())
                && bound > price
            {
                price = bound;
                profiles.layers = layers;
            }
        }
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
    fn separator(&mut self, jobs: &[&Job], loads: &[usize]) -> Option<Separator> {
        let limit = self.settings.iteration_limit / 2;

        if self.iterations >= limit || self.settings.expired(self.start) {
            return None;
        }

        let p = relaxation(jobs, loads)?;
        let mut simplex = super::super::simplex::Simplex::new(&p).ok()?;

        let mut settings = self.settings.clone();
        settings.iteration_limit = limit.min(self.iterations + 512);

        let result = simplex.solve_after(&p, &settings, self.start, self.iterations);
        self.iterations = result.iterations;

        // The exclusion can raise an integer lower bound. Require a
        // strictly positive margin under exact dyadic arithmetic.
        let crate::Certificate::Infeasible { y } = result.certificate? else {
            return None;
        };

        super::super::certificate::balance::verifies(&p, &y)
            .then(|| Separator::new(&y[jobs.len()..], loads.len()))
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
        assert!(trial.separator(&jobs, &[1, 1, 0]).is_none());
        assert_eq!(trial.iterations, 0);
        trial.settings.iteration_limit = 100;
        let cut = trial.separator(&jobs, &[1, 1, 0]).unwrap();
        assert!(cut.quote(&jobs, &[1, 1, 0]).is_none());
        assert!(cut.quote(&jobs, &[1, 0, 1]).is_some());
        let first = trial.iterations;
        assert!(first > 0);
        assert!(trial.separator(&jobs, &[1, 0, 1]).is_none());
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
    fn only_cross_machine_conflicts_couple_independent_covers() {
        let p = example(5., 20., false);
        let mut model = Model::read(&p, &[0, 1, 2, 3, 4, 5, 6]).unwrap();
        assert_eq!(model.machine_slots().1, 0);
        let high = 1 << 127;
        model.jobs[0].options[1].conflicts = high;
        assert_eq!(model.machine_slots().1, 0);
        model.jobs[1].options[0].conflicts |= high;

        for _ in 0..2 {
            assert_eq!(model.machine_slots().1, high);
            model.reverse();
        }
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
    fn slot_prices_bound_shared_supply_with_signed_costs() {
        let ids = (0..13).collect::<Vec<_>>();
        let mut entries = Vec::new();

        for m in 0..3 {
            entries.push((m, m, -3.));

            for j in 0..3 {
                let col = 3 + j * 3 + m;
                entries.extend([
                    (m, col, 1.),
                    (3 + j, col, 1.),
                    (6 + usize::from(m == 2), col, 1.),
                ]);
            }
        }
        entries.push((5, 12, 1.));
        let matrix = Csr::from_triplets(8, 13, entries).unwrap();
        let mut lower = vec![f64::NEG_INFINITY; 8];
        lower[3..6].fill(1.);
        let rows = Bounds::new(lower, vec![0., 0., 0., 1., 1., 1., 1., 1.]).unwrap();

        for penalty in [-5., 12.] {
            for sign in [1., -1.] {
                let mut costs = vec![1., 3., 8.];
                costs.extend([-2., 1., -1.].repeat(3));

                costs.push(penalty);

                let build = if sign < 0. {
                    Problem::maximize
                } else {
                    Problem::minimize
                };

                let p = build(
                    costs.into_iter().map(|x| sign * x).collect(),
                    matrix.clone(),
                    rows.clone(),
                    Bounds::new(vec![0.; 13], vec![1.; 13]).unwrap(),
                )
                .unwrap()
                .with_offset(17.)
                .unwrap();
                let mut model = Model::read(&p, &ids).unwrap();
                let optimum = (0..1 << 13)
                    .filter_map(|mask| {
                        let x = (0..13).map(|j| f64::from((mask >> j) & 1)).collect();
                        candidate(&p, x, &ids, 0.).map(|point| sign * point.objective)
                    })
                    .min_by(f64::total_cmp)
                    .unwrap();

                for _ in 0..2 {
                    for mask in 1..=3 {
                        let window = Window(mask);
                        let layers = prices(&model, &p, window, &|| false).unwrap();
                        let bound = layers.last().unwrap().price[0] as f64 + sign * p.offset();
                        assert!(bound <= optimum, "{mask} {bound} > {optimum}");

                        if mask == 3 {
                            assert_eq!(bound, optimum);
                        }
                    }

                    model.reverse();
                }

                for at in 0..100 {
                    let count = std::cell::Cell::new(0);
                    let mut lower = f64::NEG_INFINITY;
                    let result =
                        super::solve(&p, &ids, &mut lower, &mut probes(), &mut None, || {
                            count.set(count.get() + 1);
                            count.get() > at
                        });
                    assert!(lower <= optimum);

                    if let Some(point) = result {
                        assert_eq!(sign * point.objective, optimum);
                    }
                }

                let point = solve(&p, &ids, || false).unwrap();
                assert_eq!(sign * point.objective, optimum);
            }
        }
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
    fn rounded_separator_keeps_every_feasible_profile_with_different_jobs() {
        let p = example(5., 20., false);
        let model = Model::read(&p, &[0, 1, 2, 3, 4, 5, 6]).unwrap();
        let [a, b] = model.jobs.as_slice() else {
            panic!("expected two jobs");
        };

        for left in [-1e20, -1.5, 0., 0.3, 1e20] {
            for right in [-1e20, -2., 1., 1e20] {
                for slot in [-1e20, -1.5, 0.5] {
                    let cut = Separator::new(&[left, right, slot], 2);

                    for first in &a.options {
                        let mut loads = [0; 2];
                        loads[first.machine] = a.load;
                        assert!(cut.quote(&[a], &loads).is_some());

                        for second in &b.options {
                            if first.conflicts & second.conflicts == 0 {
                                loads[second.machine] += b.load;
                                let quote = cut.quote(&[b, a], &loads).unwrap();
                                assert!(quote.accepts(0, b, second));
                                assert!(quote.accepts(1, a, first));

                                for group in 1..=3 {
                                    let set = u64::from(group & (1 << second.machine) != 0)
                                        | (u64::from(group & (1 << first.machine) != 0) << 1);
                                    assert!(quote.limits(&loads, group)(set));
                                }

                                loads[second.machine] -= b.load;
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_shared_pair_can_claim_each_priced_slot_only_once() {
        let options = |start, masks: [u128; 3]| Job {
            load: 1,
            skip: None,
            options: masks
                .into_iter()
                .enumerate()
                .map(|(machine, conflicts)| Placement {
                    machine,
                    conflicts,
                    column: start + machine,
                })
                .collect(),
        };
        let first = options(0, [1, 1, 2]);
        let second = options(3, [1, 1, 2]);
        let last = options(6, [0, 0, 3]);
        let jobs = [&first, &second, &last];
        let loads = [1; 3];
        let cut = Separator::new(&[0., 0., 0., -1., -1.], 3);
        let quote = cut.quote(&jobs, &loads).unwrap();
        let pair = quote.limits(&loads, 0b011);
        assert!(pair(0b101));
        assert!(!pair(0b011));
        assert!(!quote.accepts(2, &last, &last.options[2]));

        let mut x = [0.; 9];
        assert_eq!(
            patterns::solve(&jobs, &loads, &mut x, &mut [0; 64], Some(&quote), &|| false),
            Some(true)
        );
        assert_eq!(x[2] + x[5], 1.);
        assert_eq!(x[6] + x[7], 1.);
        assert_eq!(x[8], 0.);
    }

    #[test]
    fn rebalancing_preserves_fixed_columns_and_only_writes_a_feasible_schedule() {
        let option = |column, machine, conflicts| Placement {
            column,
            machine,
            conflicts,
        };
        let jobs = [
            Job {
                load: 3,
                skip: None,
                options: vec![option(0, 0, 1 << 127), option(1, 1, 1)],
            },
            Job {
                load: 2,
                skip: None,
                options: vec![option(2, 1, 1 << 127), option(3, 0, 2)],
            },
        ];
        let jobs = [&jobs[0], &jobs[1]];
        let original = [0., 0., 0., 0., 1.];

        for (loads, expected) in [
            ([3, 2], None),
            ([2, 3], Some([0., 1., 0., 1., 1.])),
            ([0, 5], Some([0., 1., 1., 0., 1.])),
        ] {
            let mut x = original;
            assert!(!rebalance(&jobs, &loads, &mut x, &|| true));
            assert_eq!(x, original);
            assert_eq!(
                rebalance(&jobs, &loads, &mut x, &|| false),
                expected.is_some()
            );
            assert_eq!(x, expected.unwrap_or(original));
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
