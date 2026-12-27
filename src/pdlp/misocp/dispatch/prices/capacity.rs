//! Cover several peak loads together. Relaxing the other periods leaves
//! a choice of one capacity vector per unit. Independent one-period
//! covers bound the cost of completing each partial choice.

use std::{
    cmp::Ordering,
    collections::{BTreeMap, BinaryHeap},
};

use super::{Fleet, Mode, Unit, Work};

mod balance;

use balance::Balance;

// Each additional period can multiply the number of distinct offers.
// Limit both the vector width and the memory of this optional refinement.
const PROJECTED: usize = 7;
const PRICED: usize = PROJECTED + 1;
const PEAKS: usize = PRICED + 2;
const MAX_STATES: usize = 65_536;

// Splitting a short search can leave both projections unfinished.
// With a larger budget, share at most one queue's worth of expansions
// across both passes. These ceilings include the initial price search.
fn projection_limits(limit: u64) -> [u64; 2] {
    if limit < MAX_STATES as u64 {
        [limit, 0]
    } else {
        [MAX_STATES as u64 / 2, MAX_STATES as u64]
    }
}

type Capacity = [f64; PEAKS];
type PriceSchedule<'a> = dyn FnMut(&[u64], &mut Work<'_>) -> Option<f64> + 'a;

// A projected solution suggests one commitment. Only a complete
// search may use the conditional cost of a schedule in its proof.
enum Pass<'a, 'b> {
    Projected(&'a mut Vec<u64>),
    Complete(&'a mut PriceSchedule<'b>),
}

#[derive(Clone, Copy)]
struct Peak {
    hour: usize,
    premium: f64,
}

#[derive(Clone, Copy, Default)]
struct Offer {
    mask: u64,
    capacity: Capacity,
    reduced: f64,
}

struct Run {
    next: usize,
    offer: Offer,
}

struct Paths {
    runs: Vec<Vec<Run>>,
    suffix: Vec<f64>,
}

impl Unit {
    fn paths(&self, prices: &[f64], peaks: &[Peak]) -> Option<Paths> {
        let h = prices.len();
        let mut cost = self.interval_cost(prices, Mode::Bound);
        let mut runs: Vec<Vec<Run>> = (0..h).map(|_| Vec::new()).collect();

        for (start, ends, initial) in self.runs() {
            if !initial {
                runs[start].push(Run {
                    next: start + 1,
                    offer: Offer::default(),
                });
            }

            for end in ends {
                let mut reduced = cost(start, end, initial, f64::INFINITY);

                if reduced == f64::INFINITY {
                    continue;
                }

                let mut capacity = [0.; PEAKS];

                for (p, q) in peaks.iter().zip(&mut capacity) {
                    *q = self.run_capacity(start, end, initial, p.hour);

                    if p.premium > 0. {
                        reduced = (-p.premium).mul_add(*q, reduced).next_down();
                    }
                }

                if !reduced.is_finite() {
                    return None;
                }

                runs[start].push(Run {
                    next: h.min(end + self.down),
                    offer: Offer {
                        capacity,
                        reduced,
                        mask: (1_u64 << end) - (1_u64 << start),
                    },
                });
            }
        }

        if !self.initial && self.hold > 0 {
            runs[0].push(Run {
                next: self.hold,
                offer: Offer::default(),
            });
        }

        let mut suffix = vec![f64::INFINITY; h + 1];
        suffix[h] = 0.;

        for (t, list) in runs.iter().enumerate().rev() {
            for run in list {
                let value = (run.offer.reduced + suffix[run.next]).next_down();
                suffix[t] = suffix[t].min(value);
            }
        }

        suffix[0].is_finite().then_some(Paths { runs, suffix })
    }
}

impl Paths {
    // All paths starting at the same hour have the same continuations.
    // Merge only equal capacities and keep the cheaper prefix. A path
    // above the cutoff cannot be part of a schedule below the target.
    fn offers(&self, gap: f64, complete: bool, work: &Work<'_>) -> Option<Vec<Offer>> {
        let mut labels = vec![Vec::new(); self.suffix.len()];
        labels[0].push(Offer::default());

        let cutoff = (self.suffix[0] + gap).next_up();
        let mut generated = 0;

        for start in 0..labels.len() {
            if (work.stop)() {
                return None;
            }

            let mut list = std::mem::take(&mut labels[start]);

            // Equal capacity can still hide different costs after all
            // hourly load constraints are restored.
            if !complete {
                list.sort_unstable_by_key(|v| v.capacity.map(f64::to_bits));
                list.dedup_by(|a, b| {
                    if a.capacity != b.capacity {
                        return false;
                    }

                    if a.reduced < b.reduced {
                        *b = *a;
                    }
                    true
                });
            }

            let Some(runs) = self.runs.get(start) else {
                for offer in &mut list {
                    offer.reduced = (offer.reduced - self.suffix[0]).next_down().max(0.);
                }

                list.sort_unstable_by(|a, b| a.reduced.total_cmp(&b.reduced));
                return Some(list);
            };

            for run in runs {
                let next = &mut labels[run.next];

                for prefix in &list {
                    let reduced = (prefix.reduced + run.offer.reduced).next_down();

                    if (reduced + self.suffix[run.next]).next_down() > cutoff {
                        continue;
                    }

                    generated += 1;

                    if generated > MAX_STATES {
                        return None;
                    }

                    // Disjoint runs cannot both supply the same peak.
                    let capacity =
                        std::array::from_fn(|j| prefix.capacity[j].max(run.offer.capacity[j]));
                    next.push(Offer {
                        capacity,
                        reduced,
                        mask: prefix.mask | run.offer.mask,
                    });
                }
            }
        }
        None
    }
}

struct Choices {
    index: usize,
    offers: Vec<Offer>,
    joint: bool,
    uniform: bool,
    impact: f64,
}

impl Choices {
    fn new(index: usize, offers: Vec<Offer>, prices: Capacity, gap: f64, complete: bool) -> Self {
        let base = offers[0].capacity;
        let mut varies = [false; PEAKS];
        let mut impact = 0_f64;

        for offer in &offers {
            let mut delta = 0.;

            for j in 0..PEAKS {
                varies[j] |= offer.capacity[j] != base[j];
                delta += prices[j] * (offer.capacity[j] - base[j]).abs();
            }
            // Prefer large capacity changes at a small extra cost.
            impact = impact.max(delta / (gap + offer.reduced));
        }

        let changes = varies.into_iter().filter(|v| *v).count();

        Self {
            index,
            joint: if complete {
                offers.len() > 1
            } else {
                changes > 1
            },
            uniform: changes == 0,
            offers,
            impact,
        }
    }

    // Split each extra reduced cost among just the hours changed from
    // the cheapest path. Each hour can then choose a different offer.
    // The shares sum to at most the original extra cost.
    fn project(
        &self,
        prices: Capacity,
        complete: bool,
        work: &Work<'_>,
    ) -> Option<[Vec<(f64, f64)>; PEAKS]> {
        let base = self.offers[0].capacity;
        let mut columns = std::array::from_fn(|_| Vec::<(f64, f64)>::new());
        let mut rows = Vec::with_capacity(self.offers.len());

        for (i, offer) in self.offers.iter().enumerate() {
            if i.is_multiple_of(256) && (work.stop)() {
                return None;
            }

            // Larger changes can carry more of a shared startup.
            // Temper the combined weight too, so expensive hours
            // leave more of the fee for the other changed hours.
            // Only the ratios of the weights affect the split.
            let weights: Capacity = std::array::from_fn(|j| {
                let price = prices[j];

                if price == 0. || offer.capacity[j] == base[j] {
                    return 0.;
                }

                if complete {
                    let change = (offer.capacity[j] - base[j]).abs();
                    let weight = (price * change.sqrt()).sqrt();

                    if weight.is_finite() {
                        return weight;
                    }
                }

                price
            });

            let total = weights
                .iter()
                .filter(|&&w| w > 0.)
                .fold(0., |s, w| (s + w).next_up());

            // One index per hour, at most MAX_STATES distinct offers.
            let mut row = [0_u16; PEAKS];

            for j in 0..PEAKS {
                let q = offer.capacity[j];
                let share = if weights[j] == 0. {
                    0.
                } else {
                    ((offer.reduced / total).next_down() * weights[j])
                        .next_down()
                        .max(0.)
                };

                let column = &mut columns[j];

                row[j] = if let Some(k) = column.iter().position(|&(v, _)| v == q) {
                    column[k].1 = column[k].1.min(share);
                    u16::try_from(k).ok()?
                } else {
                    column.push((q, share));
                    u16::try_from(column.len() - 1).ok()?
                };
            }

            rows.push((offer.reduced, row));
        }

        // Taking a minimum at each capacity can leave part of the
        // offer's cost unused. Track what can still be charged.
        for (spare, row) in &mut rows {
            for j in 0..PEAKS {
                *spare = (*spare - columns[j][row[j] as usize].1).next_down().max(0.);
            }
        }

        // In descending premium order, raise each charge by at most
        // the smallest amount available in every offer using it.
        // Keep the capacity of the cheapest path free of extras.
        for (j, column) in columns.iter_mut().enumerate() {
            if column.len() == 1 || prices[j] == 0. {
                continue;
            }

            if (work.stop)() {
                return None;
            }

            let mut extra = vec![f64::INFINITY; column.len()];
            extra[0] = 0.;

            for &(spare, row) in &rows {
                let k = row[j] as usize;
                extra[k] = extra[k].min(spare);
            }

            for ((_, share), &delta) in column.iter_mut().zip(&extra) {
                *share = share.max((*share + delta).next_down());
            }

            for (spare, row) in &mut rows {
                *spare = (*spare - extra[row[j] as usize]).next_down().max(0.);
            }
        }

        for (column, price) in columns.iter_mut().zip(prices) {
            for (capacity, cost) in column {
                *cost = price.mul_add(*capacity, *cost).next_down();
            }
        }

        Some(columns)
    }
}

struct Curve(Box<[(f64, f64)]>);

impl Curve {
    fn extend(&self, bids: &[(f64, f64)], premium: f64, gap: f64) -> Option<Self> {
        if self.0.len() * bids.len() > MAX_STATES {
            return None;
        }

        let mut points = Vec::new();

        for &(x, c) in bids {
            for &(y, v) in &self.0 {
                let cap = (x + y).next_up();
                let cost = (c + v).next_down();

                if (-premium).mul_add(cap, cost).next_down() <= gap {
                    points.push((cap, cost));
                }
            }
        }

        points.sort_unstable_by(|a, b| b.0.total_cmp(&a.0).then(a.1.total_cmp(&b.1)));
        let mut best = f64::INFINITY;

        points.retain(|&(_, v)| {
            if v < best {
                best = v;
                true
            } else {
                false
            }
        });

        Some(Self(points.into_boxed_slice()))
    }

    fn cost(&self, demand: f64) -> f64 {
        let k = self.0.partition_point(|(q, _)| *q >= demand);

        if k == 0 {
            f64::INFINITY
        } else {
            self.0[k - 1].1
        }
    }
}

// Keep only the last choice and earlier departures from each unit's
// cheapest mask. Parent links are one-based, with zero at the root.
// Unit and offer positions in the sorted cover fit in MAX_STATES.
#[derive(Clone, Copy, Default)]
struct Choice {
    parent: u32,
    unit: u32,
    offer: u32,
}

struct State {
    pending: Option<f64>,
    choice: Choice,
    unit: usize,
    low: Capacity,
    high: Capacity,
    spent: f64,
    lower: f64,
}

// Expand the smallest lower bound first. Break ties in favor of a
// more complete schedule. Equal priorities retain both alternatives.
impl Ord for State {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .lower
            .total_cmp(&self.lower)
            .then(self.unit.cmp(&other.unit))
    }
}

impl PartialOrd for State {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl PartialEq for State {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}

impl Eq for State {}

// Keep the most promising half of a full frontier. The least bound
// of the omitted subtrees still contributes to the final minimum.
fn narrow(queue: &mut BinaryHeap<State>) -> f64 {
    let mut states = std::mem::take(queue).into_vec();
    let keep = states.len() / 2;
    let (_, first, _) = states.select_nth_unstable_by(keep, |a, b| a.lower.total_cmp(&b.lower));
    let lower = first.lower;

    states.truncate(keep);
    *queue = BinaryHeap::from(states);

    lower
}

// A conditional floor excludes this unit's own extra cost. Its
// minimum over the grouped choices limits path generation, and each
// full mask can use the stronger floor at its actual capacities.
#[derive(Default)]
struct Restriction {
    minimum: f64,
    by_capacity: BTreeMap<[u64; PEAKS], f64>,
}

impl Restriction {
    fn bound(&self, capacity: Capacity, floor: f64) -> f64 {
        self.by_capacity
            .get(&capacity.map(f64::to_bits))
            .copied()
            .unwrap_or(floor)
    }

    fn retain(
        &self,
        offers: &mut Vec<Offer>,
        floor: f64,
        target: f64,
        work: &Work<'_>,
    ) -> Option<()> {
        let mut keep = 0;

        for i in 0..offers.len() {
            if i.is_multiple_of(256) && (work.stop)() {
                return None;
            }

            let offer = &offers[i];
            let lower = self.bound(offer.capacity, floor);

            if (lower + offer.reduced).next_down() < target {
                offers.swap(i, keep);
                keep += 1;
            }
        }

        offers.truncate(keep);
        Some(())
    }
}

struct Cover {
    balance: Option<Balance>,
    units: Vec<Choices>,
    suffix: Vec<[Curve; PEAKS]>,
    prices: Capacity,
    target: f64,
}

// Consecutive offers often leave the same demand at a peak. Keep
// the last query per hour only while the remaining units are fixed.
type Quotes = [Option<(f64, f64)>; PEAKS];

impl Cover {
    fn price(&self, state: &mut State, quotes: &mut Quotes, offer: Option<&Offer>) {
        let mut lower = state.spent;

        // The smaller residual load relaxes the cover. Subtract the
        // larger one to round the excess-capacity charge downward.
        for (j, quote) in quotes.iter_mut().enumerate() {
            // Stop updating the residuals as soon as the offer is
            // pruned. Only surviving children need every hour.
            if let Some(bid) = offer {
                state.low[j] = (state.low[j] - bid.capacity[j]).next_down();
                state.high[j] = (state.high[j] - bid.capacity[j]).next_up();
            }

            let demand = state.low[j];
            let cost = if let Some((q, c)) = *quote
                && q == demand
            {
                c
            } else {
                let c = self.suffix[state.unit][j].cost(demand);
                *quote = Some((demand, c));
                c
            };

            // Unpriced hours only test whether the remaining units
            // can supply the residual demand.
            if self.prices[j] == 0. {
                if cost == f64::INFINITY {
                    lower = self.target;
                    break;
                }

                continue;
            }

            let extra = (-self.prices[j]).mul_add(state.high[j], cost).next_down();

            lower = (lower + extra.max(0.)).next_down();

            if lower >= self.target {
                break;
            }
        }

        // Only the unadjusted projection can receive another balance
        // correction. An inherited bound may already include one.
        state.pending = self.balance.as_ref().map(|_| lower);
        state.lower = state.lower.max(lower);
    }

    // Bound the charges that remain after removing one unit's
    // extra cost. Replace its capacity q by its cheapest b in each
    // projected hour and shift demand by b - q. The replacement
    // carries no extra charge, and the total surplus is unchanged.
    // Taking the least result over q covers every eligible schedule.
    fn other_costs(
        &self,
        demand: Capacity,
        floor: f64,
        work: &Work<'_>,
    ) -> Option<Vec<Restriction>> {
        let mut costs: Vec<_> = (0..self.units.len())
            .map(|_| Restriction::default())
            .collect();

        let mut quotes = Quotes::default();

        for unit in &self.units {
            let base = unit.offers[0].capacity;
            let cost = &mut costs[unit.index];
            cost.minimum = self.target;

            for (i, offer) in unit.offers.iter().enumerate() {
                if i.is_multiple_of(256) && (work.stop)() {
                    return None;
                }

                let q = offer.capacity;
                let mut state = State {
                    pending: None,
                    choice: Choice::default(),
                    unit: 0,
                    low: std::array::from_fn(|j| {
                        ((demand[j] - q[j]).next_down() + base[j]).next_down()
                    }),
                    high: std::array::from_fn(|j| {
                        ((demand[j] - q[j]).next_up() + base[j]).next_up()
                    }),
                    spent: floor,
                    lower: floor,
                };

                self.price(&mut state, &mut quotes, None);
                let lower = state.lower;
                cost.minimum = cost.minimum.min(lower);
                cost.by_capacity.insert(q.map(f64::to_bits), lower);
            }
        }

        Some(costs)
    }

    // When every remaining unit supplies the same capacities with
    // all its masks, the projected curves charge no extra mask costs.
    // Any departure from their cheapest masks must therefore pay at
    // least the smallest second offer on top of the node bound.
    fn uniform_tail(&self) -> (usize, f64) {
        let mut start = self.units.len();
        let mut extra = f64::INFINITY;

        for unit in self.units.iter().rev().take_while(|u| u.uniform) {
            start -= 1;

            if let Some(second) = unit.offers.get(1) {
                extra = extra.min(second.reduced);
            }
        }

        (start, extra)
    }

    fn search(
        &self,
        demand: Capacity,
        floor: f64,
        work: &mut Work<'_>,
        mut pass: Pass<'_, '_>,
    ) -> f64 {
        let mut root = State {
            pending: None,
            choice: Choice::default(),
            unit: 0,
            low: demand,
            high: demand,
            spent: floor,
            lower: floor,
        };
        self.price(&mut root, &mut Quotes::default(), None);
        let mut queue = BinaryHeap::from([root]);

        let mut answer = self.target;
        let mut prefixes = Vec::<Choice>::new();

        let mut cheapest = vec![0; self.units.len()];

        for unit in &self.units {
            cheapest[unit.index] = unit.offers[0].mask;
        }

        let mut masks = cheapest.clone();
        let (tail, extra) = self.uniform_tail();

        let mut scratch = Vec::new();

        while let Some(mut node) = queue.pop() {
            if node.lower >= answer {
                break;
            }

            // Refine only states that reach the front of the queue.
            // If another state is now cheaper, settle it first.
            if let Some((balance, projected)) = self.balance.as_ref().zip(node.pending.take()) {
                if (work.stop)() {
                    return node.lower;
                }

                let correction = balance.correction(&node, &prefixes, &mut scratch);
                node.lower = node.lower.max((projected + correction).next_down());

                if node.lower >= answer {
                    continue;
                }

                if queue.peek().is_some_and(|b| b.lower < node.lower) {
                    queue.push(node);
                    continue;
                }
            }

            // The projected search stops when each remaining unit
            // varies in at most one hour. In a complete search only
            // the cheapest remaining masks can improve the answer
            // once the cost of any alternative reaches the cutoff.
            if !self.units.get(node.unit).is_some_and(|u| u.joint)
                || (node.unit >= tail && (node.lower + extra).next_down() >= answer)
            {
                masks.copy_from_slice(&cheapest);

                if node.unit > 0 {
                    let mut choice = node.choice;

                    loop {
                        let unit = &self.units[choice.unit as usize];
                        masks[unit.index] = unit.offers[choice.offer as usize].mask;

                        if choice.parent == 0 {
                            break;
                        }
                        choice = prefixes[choice.parent as usize - 1];
                    }
                }

                let visit = match &mut pass {
                    Pass::Projected(proposal) => {
                        // Unassigned units use their cheapest masks.
                        // The caller must still check every hour and
                        // verify the solution in the original model.
                        **proposal = masks;
                        return node.lower;
                    }
                    Pass::Complete(visit) => visit,
                };

                // A fixed-schedule bound covers just this leaf. Keep the
                // least of all settled bounds and the unexamined frontier.
                let Some(bound) = visit(&masks, work) else {
                    return node.lower;
                };

                answer = answer.min(node.lower.max(bound));
                continue;
            }

            if !work.take() {
                return node.lower;
            }

            let mut parent = node.choice.parent;

            if node.choice.offer != 0 {
                if prefixes.len() == MAX_STATES {
                    return node.lower;
                }
                prefixes.push(node.choice);
                parent = prefixes.len() as u32;
            }

            let choices = &self.units[node.unit];
            let mut quotes = Quotes::default();

            for (k, offer) in choices.offers.iter().enumerate() {
                let spent = (node.spent + offer.reduced).next_down();

                if spent >= answer {
                    break;
                }

                let mut child = State {
                    pending: None,
                    choice: Choice {
                        parent,
                        unit: node.unit as u32,
                        offer: k as u32,
                    },
                    unit: node.unit + 1,
                    low: node.low,
                    high: node.high,
                    spent,
                    lower: node.lower,
                };
                self.price(&mut child, &mut quotes, Some(offer));

                if child.lower < answer && queue.len() == MAX_STATES {
                    // The preliminary cover leaves time for primal
                    // repair. Continue narrowing in the final search.
                    if matches!(pass, Pass::Projected(_)) {
                        return node.lower;
                    }

                    answer = answer.min(narrow(&mut queue));
                }

                if child.lower < answer {
                    queue.push(child);
                }
            }
        }

        answer
    }
}

// The legal runs, prices and root bound do not depend on the target.
// Reuse those inputs if a narrower cutoff requires smaller tables.
struct Relaxation<'a> {
    market: Vec<f64>,
    fleet: &'a Fleet,
    paths: Vec<Paths>,
    demand: Capacity,
    premiums: Capacity,
    floor: f64,
    // When available, these per-unit floors also apply at every
    // smaller target because the eligible schedules form a subset.
    other_costs: Vec<Restriction>,
}

enum Prepared {
    AtTarget,
    Ready(Cover),
}

impl Fleet {
    // A wide cutoff can leave too many distinct commitments to store.
    // Narrow it toward the last verified bound and try again. A failed
    // attempt contributes no bound. Each new pricing pass takes a node.
    pub(in super::super) fn complete_bound(
        &self,
        prices: &[f64],
        startup_price: f64,
        gap: std::ops::Range<f64>,
        work: &mut Work<'_>,
        price: &mut PriceSchedule<'_>,
    ) -> Option<f64> {
        let mut target = gap.end;

        // After an expensive first pass, retain its width for the
        // complete search instead of adding three more peaks.
        let count = if work.nodes >= projection_limits(work.limit)[0] {
            PROJECTED
        } else {
            PEAKS
        };

        let mut graph = self.capacity_graph(prices, startup_price, target, work, count)?;

        // A grouped cover can eliminate masks even when the
        // full list fits. A failed grouping still permits a direct
        // search. Charge each pass before building its tables.
        if let Some(prepared) = graph.prepare(target, work, false) {
            let Prepared::Ready(cover) = prepared else {
                return Some(target);
            };

            graph.other_costs = cover.other_costs(graph.demand, graph.floor, work)?;
        }

        loop {
            if !work.take() {
                return None;
            }

            if let Some(lower) = graph.solve(target, work, Pass::Complete(price)) {
                return Some(lower);
            }

            let next = gap.start.midpoint(target);

            if !(gap.start < next && next < target) {
                return None;
            }

            target = next;
        }
    }

    pub(in super::super) fn capacity_bound(
        &self,
        prices: &[f64],
        startup_price: f64,
        target: f64,
        work: &mut Work<'_>,
        proposal: &mut Vec<u64>,
    ) -> Option<f64> {
        // Keep short searches intact. If the first queue grows too
        // expensive, retry on fewer peaks and retain the stronger bound.
        let mut lower = None::<f64>;

        for (count, limit) in [PROJECTED, PEAKS / 2]
            .into_iter()
            .zip(projection_limits(work.limit))
        {
            if work.nodes >= limit {
                continue;
            }

            let Some(graph) = self.capacity_graph(prices, startup_price, target, work, count)
            else {
                break;
            };

            let mut trial = Work { limit, ..*work };

            let result = graph.solve(target, &mut trial, Pass::Projected(proposal));
            work.nodes = trial.nodes;

            if let Some(bound) = result {
                lower = Some(lower.map_or(bound, |b| b.max(bound)));

                if bound >= target || !proposal.is_empty() {
                    break;
                }
            }
        }

        lower
    }

    fn capacity_graph(
        &self,
        prices: &[f64],
        startup_price: f64,
        target: f64,
        work: &mut Work<'_>,
        count: usize,
    ) -> Option<Relaxation<'_>> {
        let marginal = self.marginal();
        let mut candidates: Vec<_> = prices
            .iter()
            .enumerate()
            .map(|(hour, &price)| {
                let premium = if hour == 0 {
                    startup_price - price
                } else {
                    price - marginal
                };

                Peak {
                    hour,
                    premium: premium.max(0.),
                }
            })
            .collect();

        // Keep the preliminary cover small. A complete search
        // also checks the next most expensive loads. Prefer higher
        // market prices when the premiums tie.
        candidates.sort_unstable_by(|a, b| {
            b.premium
                .total_cmp(&a.premium)
                .then_with(|| prices[b.hour].total_cmp(&prices[a.hour]))
        });

        if candidates.get(PROJECTED - 1)?.premium == 0. {
            return None;
        }

        // The last two periods supply capacity checks only. Keep
        // their market prices in the original cost of every run.
        for p in candidates.iter_mut().skip(PRICED) {
            p.premium = 0.;
        }

        let peaks = &candidates[..count.min(candidates.len())];
        let mut trial = prices.to_vec();

        for p in peaks {
            if p.hour != 0 && p.premium > 0. {
                trial[p.hour] = marginal;
            }
        }
        self.graph(&trial, peaks, target, work)
    }

    #[cfg(test)]
    fn cover_hours(
        &self,
        prices: &[f64],
        peaks: &[Peak],
        target: f64,
        work: &mut Work<'_>,
        price: Option<&mut PriceSchedule<'_>>,
    ) -> Option<f64> {
        let mut proposal = Vec::new();
        let pass = match price {
            Some(visit) => Pass::Complete(visit),
            None => Pass::Projected(&mut proposal),
        };

        self.graph(prices, peaks, target, work)?
            .solve(target, work, pass)
    }

    fn graph(
        &self,
        prices: &[f64],
        peaks: &[Peak],
        target: f64,
        work: &mut Work<'_>,
    ) -> Option<Relaxation<'_>> {
        if !target.is_finite() || peaks.len() > PEAKS || !work.take() {
            return None;
        }

        let mut base = self
            .demand
            .iter()
            .zip(prices)
            .fold(0., |s, (d, p)| d.mul_add(*p, s).next_down());

        let mut paths = Vec::with_capacity(self.units.len());
        let mut runs = 0;

        for unit in &self.units {
            if (work.stop)() {
                return None;
            }

            let path = unit.paths(prices, peaks)?;
            runs += path.runs.iter().map(Vec::len).sum::<usize>();

            if runs > 4 * MAX_STATES {
                return None;
            }

            base = (base + path.suffix[0]).next_down();
            paths.push(path);
        }

        // Every feasible schedule supplies each load. After discounting
        // capacities, both the excess capacity charge and each unit's
        // extra cost above its cheapest path are nonnegative.
        // Empty slots contribute neither demand nor capacity.
        let mut demand = [0.; PEAKS];
        let mut premiums = [0.; PEAKS];

        for (j, p) in peaks.iter().enumerate() {
            demand[j] = self.demand[p.hour];
            premiums[j] = p.premium;
        }

        let floor = premiums
            .iter()
            .zip(demand)
            .filter(|(p, _)| **p > 0.)
            .fold(base, |s, (p, d)| p.mul_add(d, s).next_down());

        (target - floor)
            .next_up()
            .is_finite()
            .then_some(Relaxation {
                market: prices.to_vec(),
                fleet: self,
                paths,
                demand,
                premiums,
                floor,
                other_costs: Vec::new(),
            })
    }
}

impl Relaxation<'_> {
    fn solve(&self, target: f64, work: &mut Work<'_>, pass: Pass<'_, '_>) -> Option<f64> {
        let complete = matches!(pass, Pass::Complete(_));

        match self.prepare(target, work, complete)? {
            Prepared::AtTarget => Some(target),
            Prepared::Ready(cover) => Some(cover.search(self.demand, self.floor, work, pass)),
        }
    }

    fn prepare(&self, target: f64, work: &Work<'_>, complete: bool) -> Option<Prepared> {
        let gap = (target - self.floor).next_up();

        if gap <= 0. {
            return Some(Prepared::AtTarget);
        }

        let premiums = self.premiums;
        let mut units = Vec::with_capacity(self.paths.len());
        let mut choices = 0;

        for (i, path) in self.paths.iter().enumerate() {
            let restriction = self.other_costs.get(i);
            let floor = restriction.map_or(self.floor, |rule| rule.minimum);
            let budget = (target - floor).next_up();

            if budget <= 0. {
                return Some(Prepared::AtTarget);
            }

            let mut offers = path.offers(budget, complete, work)?;

            if let Some(rule) = restriction {
                rule.retain(&mut offers, self.floor, target, work)?;
            }

            choices += offers.len();

            if choices > MAX_STATES {
                return None;
            }

            if offers.is_empty() {
                return Some(Prepared::AtTarget);
            }
            units.push(Choices::new(i, offers, premiums, gap, complete));
        }

        units.sort_unstable_by(|a, b| b.joint.cmp(&a.joint).then(b.impact.total_cmp(&a.impact)));
        let mut suffix = vec![std::array::from_fn(|_| Curve(Box::new([(0., 0.)])))];

        let mut points = 0;

        for unit in units.iter().rev() {
            if (work.stop)() {
                return None;
            }

            let columns = unit.project(premiums, complete, work)?;
            let tail = suffix.last()?;
            let mut curves = Vec::with_capacity(PEAKS);

            for j in 0..PEAKS {
                let curve = tail[j].extend(&columns[j], premiums[j], gap)?;
                points += curve.0.len();

                if points > 16 * MAX_STATES {
                    return None;
                }

                curves.push(curve);
            }
            suffix.push(curves.try_into().ok()?);
        }
        suffix.reverse();

        let balance = if complete {
            Balance::new(self.fleet, &units, &self.market, work)
        } else {
            None
        };

        let cover = Cover {
            balance,
            units,
            suffix,
            prices: premiums,
            target,
        };

        Some(Prepared::Ready(cover))
    }
}

#[cfg(test)]
mod tests {
    use super::super::super::generator;
    use super::{Fleet, PEAKS, PROJECTED, Pass, Peak, Work};

    #[test]
    fn default_choices_are_restored_between_reordered_schedules() {
        use super::{Choices, Cover, Curve, Offer};
        let prices = [1.; PEAKS];
        let units = [2, 0, 3, 1]
            .into_iter()
            .map(|index| {
                let offers = vec![
                    Offer {
                        mask: 1 << index,
                        ..Offer::default()
                    },
                    Offer {
                        mask: 0,
                        reduced: 1.,
                        ..Offer::default()
                    },
                ];
                Choices::new(index, offers, prices, 10., true)
            })
            .collect();

        let suffix = (0..=4)
            .map(|_| std::array::from_fn(|_| Curve(Box::new([(0., 0.)]))))
            .collect();

        let cover = Cover {
            balance: None,
            units,
            suffix,
            prices,
            target: 10.,
        };

        let mut work = Work {
            nodes: 0,
            limit: 100,
            stop: &|| false,
        };

        let mut visited = [false; 16];

        let mut price = |masks: &[u64], _: &mut Work<'_>| {
            let mut mask = 0;

            for (j, &v) in masks.iter().enumerate() {
                assert!(v == 0 || v == 1 << j);
                mask |= v;
            }
            assert!(!visited[mask as usize]);
            visited[mask as usize] = true;
            Some(10.)
        };

        // Four independent binary choices, with the cheaper mask
        // setting a different bit for each generator.
        assert_eq!(
            cover.search([0.; PEAKS], 0., &mut work, Pass::Complete(&mut price)),
            10.
        );
        assert!(visited.into_iter().all(|v| v));
        assert_eq!(work.nodes, 15);
    }

    #[test]
    fn balance_correction_is_not_added_twice_at_a_uniform_tail() {
        let mut tail = generator(4, true, 3);
        tail.from = 0.;
        tail.to = 0.;
        tail.rise = 2.;
        tail.fall = 3.;

        let mut spare = generator(4, false, 0);
        spare.fixed = 4.;
        spare.up = 1;
        spare.fee = 18.;

        for cell in &mut spare.cells {
            cell.fee = spare.fee;
        }

        // Running only the first unit for three periods costs
        // 3 + 5.625 + 3. The parent already includes the adjustment
        // for the load of 2.5. Adding it to that floor again would
        // exceed the cost of this feasible dispatch.
        let mut fleet = Fleet {
            demand: vec![1., 2.5, 1., 0.],
            units: vec![tail, spare],
        };

        let peaks = [
            Peak {
                hour: 0,
                premium: 0.,
            },
            Peak {
                hour: 1,
                premium: 0.125,
            },
        ];

        for expected in [[7, 0], [0, 7]] {
            let mut work = Work {
                nodes: 0,
                limit: 10,
                stop: &|| false,
            };

            let mut visits = 0;

            let mut price = |masks: &[u64], _: &mut Work<'_>| {
                assert_eq!(masks, expected);
                visits += 1;
                None
            };

            let lower = fleet
                .cover_hours(
                    &[21.5, 2.875, 1., 0.],
                    &peaks,
                    14.5625,
                    &mut work,
                    Some(&mut price),
                )
                .unwrap();
            assert!(lower <= 11.625 && 11.625 - lower < 1e-10);
            assert_eq!(visits, 1);
            assert_eq!(work.nodes, 2);
            fleet.units.reverse();
        }
    }

    #[test]
    fn unchanged_peak_capacity_reserves_the_entire_alternative_fee() {
        use super::{Choices, Cover, Curve, Offer};

        // Capacity two against a load of one costs three in surplus.
        // The second mask costs four more. A lower fee keeps it in
        // consideration when the default has a hidden dispatch cost.
        let mut capacity = [0.; PEAKS];
        capacity[0] = 2.;
        let mut prices = [0.; PEAKS];
        prices[0] = 3.;
        let mut demand = [0.; PEAKS];
        demand[0] = 1.;

        for (fee, expected, visits) in [(4., 6., 1), (2., 5., 2)] {
            let offers = vec![
                Offer {
                    capacity,
                    mask: 1,
                    reduced: 0.,
                },
                Offer {
                    capacity,
                    mask: 3,
                    reduced: fee,
                },
            ];

            let cover = Cover {
                balance: None,
                units: vec![Choices::new(0, offers, prices, 6., true)],
                suffix: vec![
                    std::array::from_fn(|j| {
                        Curve(Box::new([(capacity[j], prices[j] * capacity[j])]))
                    }),
                    std::array::from_fn(|_| Curve(Box::new([(0., 0.)]))),
                ],
                prices,
                target: 6.,
            };

            let mut work = Work {
                nodes: 0,
                limit: 3,
                stop: &|| false,
            };

            let mut calls = 0;
            let mut price = |masks: &[u64], work: &mut Work<'_>| {
                assert!(work.take());
                calls += 1;
                Some(if masks[0] == 1 { 8. } else { 3. + fee })
            };

            let lower = cover.search(demand, 0., &mut work, Pass::Complete(&mut price));
            assert_eq!(lower, expected);
            assert_eq!(calls, visits);
            assert_eq!(work.nodes, if fee == 4. { 1 } else { 3 });
        }
    }

    #[test]
    fn large_capacity_changes_can_carry_more_of_a_shared_startup() {
        use super::{Choices, Offer};

        // An extra twelve buys one unit of power in the first
        // hour and 81 in the next. At equal premiums, the two
        // charges above capacity should be three and nine.
        let mut capacity = [0.; PEAKS];
        capacity[..2].copy_from_slice(&[1., 81.]);

        let prices = [1.; PEAKS];
        let bids = Choices::new(
            0,
            vec![
                Offer::default(),
                Offer {
                    capacity,
                    reduced: 12.,
                    mask: 3,
                },
            ],
            prices,
            13.,
            true,
        );

        let work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };

        let columns = bids.project(prices, true, &work).unwrap();
        let first = columns[0][1].1 - 1.;
        let second = columns[1][1].1 - 81.;
        assert!((first - 3.).abs() < 1e-10);
        assert!((second - 9.).abs() < 1e-10);
        assert!(first + second <= 12.);
    }

    #[test]
    fn small_premiums_keep_a_share_of_a_joint_startup() {
        use super::{Choices, Offer};

        // An offline unit starts for twelve and supplies one at
        // both loads. The initial cover uses the 1 to 9 premiums.
        // The complete search tempers that ratio to 1 to 3.
        let mut capacity = [0.; PEAKS];
        capacity[..2].fill(1.);

        let mut prices = [0.; PEAKS];
        prices[..2].copy_from_slice(&[1., 9.]);

        let start = Offer {
            capacity,
            reduced: 12.,
            mask: 3,
        };

        let unit = Choices::new(0, vec![Offer::default(), start], prices, 13., true);
        let work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };

        for (complete, expected) in [(false, 1.2), (true, 3.)] {
            let columns = unit.project(prices, complete, &work).unwrap();
            let first = columns[0][1].1 - prices[0];
            let second = columns[1][1].1 - prices[1];
            assert!((first - expected).abs() < 1e-10);
            assert!(first + second <= 12. && 12. - first - second < 1e-10);
        }
    }

    #[test]
    fn restoring_the_load_strengthens_a_fixed_run_before_dispatch() {
        let fleet = Fleet {
            units: vec![generator(1, true, 1)],
            demand: vec![2.5],
        };

        // A price of 2.5 matches the load and recovers the exact
        // cost of 5.625. The largest adjustment of 0.375 reaches it
        // from 2.875 and still improves the bound from price three.
        for (price, complete, cost) in [
            (3., false, 5.5),
            (3., true, 5.6171875),
            (2.875, false, 5.5546875),
            (2.875, true, 5.625),
        ] {
            let mut work = Work {
                nodes: 0,
                limit: 1,
                stop: &|| false,
            };

            let mut stop = |_: &[u64], _: &mut Work<'_>| None;
            let visit: Option<&mut super::PriceSchedule<'_>> =
                if complete { Some(&mut stop) } else { None };

            let lower = fleet
                .cover_hours(&[price], &[], 10., &mut work, visit)
                .unwrap();
            assert!(lower <= cost && cost - lower < 1e-10);
            assert_eq!(work.nodes, 1);
        }
    }

    #[test]
    fn conditioning_zero_capacity_excludes_a_costly_idle_mask() {
        use super::{Choices, Cover, Curve, Offer};
        let work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };

        // Both generators must supply one. Their startup fees are
        // five and six. Replacing the first with its offline mask
        // leaves a one-unit load, which costs only five in isolation.
        let mut prices = [0.; PEAKS];
        prices[0] = 1.;
        let mut demand = [0.; PEAKS];
        demand[0] = 2.;
        let mut capacity = [0.; PEAKS];
        capacity[0] = 1.;
        let target = 11.5;

        let mut curves: [Curve; PEAKS] = std::array::from_fn(|_| Curve(Box::new([(0., 0.)])));
        let mut units = Vec::new();

        for (i, reduced) in [5., 6.].into_iter().enumerate() {
            let bids = vec![
                Offer::default(),
                Offer {
                    mask: 1,
                    capacity,
                    reduced,
                },
            ];

            let unit = Choices::new(i, bids, prices, target, false);
            let columns = unit.project(prices, false, &work).unwrap();

            for j in 0..PEAKS {
                curves[j] = curves[j].extend(&columns[j], prices[j], target).unwrap();
            }

            units.push(unit);
        }

        let cover = Cover {
            balance: None,
            units,
            suffix: vec![curves],
            prices,
            target,
        };

        let costs = cover.other_costs(demand, 0., &work).unwrap();

        // A mask contributing zero to the selected hour must
        // reserve both startup fees. An extra cost of 0.75 in
        // another period then exceeds the cutoff. The one-unit
        // offer remains eligible at its cheaper conditional bound.
        let rule = &costs[0];
        let idle = Offer {
            reduced: 0.75,
            mask: 2,
            ..Offer::default()
        };

        assert!(rule.minimum <= 5. && 5. - rule.minimum < 1e-10);
        let reserved = rule.bound(idle.capacity, 0.);
        assert!(reserved <= 11. && 11. - reserved < 1e-10);

        let start = cover.units[0].offers[1];
        let mut offers = vec![idle, start];
        rule.retain(&mut offers, 0., target, &work).unwrap();
        assert_eq!(offers.len(), 1);
        assert_eq!(offers[0].mask, start.mask);
    }

    #[test]
    fn cheaper_single_hour_offer_leaves_room_to_charge_the_second_hour() {
        use super::{Choices, Offer};

        // Serving the first load alone costs one. Serving either
        // the second alone or both costs one hundred. Equal shares
        // would charge only 1 + 50 for the two loads together.
        let offer = |first, second, cost| {
            let mut capacity = [0.; PEAKS];
            capacity[0] = first;
            capacity[1] = second;

            Offer {
                capacity,
                reduced: cost,
                mask: 0,
            }
        };

        let offers = vec![
            Offer::default(),
            offer(1., 0., 1.),
            offer(1., 1., 100.),
            offer(0., 1., 100.),
        ];

        let prices = [1.; PEAKS];
        let bids = Choices::new(0, offers, prices, 101., true);
        let work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };
        let projection = bids.project(prices, true, &work).unwrap();

        // Subtract the capacity premiums at exact demand.
        let both = projection[0][1].1 + projection[1][1].1 - 2.;
        assert!(projection[0][1].1 <= 2.);
        assert!(both <= 100. && 100. - both < 1e-10);
    }

    #[test]
    fn projected_leaf_suggests_masks_in_fleet_order() {
        use super::{Choices, Cover, Curve, Offer};

        // The second generator must supply every peak. The first
        // has a single mask, so reaching a leaf does not branch on it.
        let prices = [1.; PEAKS];
        let bids = vec![
            Offer::default(),
            Offer {
                capacity: [1.; PEAKS],
                reduced: 1.,
                mask: (1 << PEAKS) - 1,
            },
        ];

        let fixed = vec![Offer {
            mask: 1,
            ..Offer::default()
        }];

        let cover = Cover {
            balance: None,
            units: vec![
                Choices::new(1, bids, prices, 10., false),
                Choices::new(0, fixed, prices, 10., false),
            ],
            suffix: vec![
                std::array::from_fn(|_| Curve(Box::new([(1., 1.)]))),
                std::array::from_fn(|_| Curve(Box::new([(0., 0.)]))),
            ],
            prices,
            target: 10.,
        };

        let mut work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };

        let mut proposal = Vec::new();
        let lower = cover.search([1.; PEAKS], 0., &mut work, Pass::Projected(&mut proposal));

        assert_eq!(proposal, [1, (1 << PEAKS) - 1]);
        assert!(lower <= 1. && 1. - lower < 1e-10);
        assert_eq!(work.nodes, 1);
    }

    #[test]
    fn an_infeasible_initial_ramp_does_not_retry_at_a_lower_target() {
        // The initial unit would have to drop two units to minimum
        // in one hour, but its downward ramp allows only one.
        let mut g = generator(7, true, 1);
        g.to = 0.;
        let fleet = Fleet {
            units: vec![g],
            demand: vec![1.; 7],
        };

        let mut work = Work {
            nodes: 0,
            limit: 100,
            stop: &|| false,
        };

        let prices = [6.; 7];

        let result = fleet.complete_bound(&prices, 7., 0.0..1000., &mut work, &mut |_, _| None);

        assert!(result.is_none());
        assert_eq!(work.nodes, 1);
    }

    #[test]
    fn mandatory_second_start_restores_the_original_cutoff_after_overflow() {
        let mut units = vec![generator(17, false, 0), generator(17, false, 0)];

        for unit in &mut units {
            unit.up = 1;
            unit.down = 1;
            unit.linear = 0.;
            unit.square = 1.;
        }

        units[1].fixed = 100.;

        let mut demand = vec![0.; 17];
        demand[0] = 2.;
        let fleet = Fleet { units, demand };
        let mut prices = vec![0.; 17];
        prices[1..7].fill(0.5);

        let mut work = Work {
            nodes: 0,
            limit: 32,
            stop: &|| false,
        };

        // Every one of the first unit's 2^17 masks is cheap in
        // isolation. Both units must start to supply the first load,
        // at cost 5 + 102. No later on period is needed.
        let mut visits = 0;
        let mut price = |masks: &[u64], _: &mut Work<'_>| {
            assert_eq!(masks, [1, 1]);
            visits += 1;
            Some(107.)
        };

        let lower = fleet
            .complete_bound(&prices, 20., 0.0..108., &mut work, &mut price)
            .unwrap();

        assert_eq!(visits, 1);
        assert!(lower <= 107. && 107. - lower < 1e-10);
    }

    #[test]
    fn complete_bound_can_recover_from_an_overfull_mask_list() {
        let mut g = generator(18, false, 0);
        g.up = 1;
        g.down = 1;

        let fleet = Fleet {
            units: vec![g],
            demand: vec![1.; 18],
        };

        let mut prices = vec![0.; 18];
        prices[1..7].fill(6.);
        let mut work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };
        let lower = fleet.price_bound(&prices, &work).unwrap();

        // All 2^18 masks are legal. Only the always-on mask covers
        // every period, at cost 18 * 3 plus one startup at 2.
        let mut price = |masks: &[u64], _: &mut Work<'_>| {
            Some(if masks[0] == (1 << 18) - 1 {
                56.
            } else {
                f64::INFINITY
            })
        };

        assert!(
            fleet
                .complete_bound(&prices, 1., lower..1000., &mut work, &mut price)
                .is_none()
        );
        assert_eq!(work.nodes, 1);

        work.limit = 100_000;
        let result = fleet
            .complete_bound(&prices, 1., lower..1000., &mut work, &mut price)
            .unwrap();

        assert!(lower < result && result <= 56., "{lower} to {result}");
    }

    #[test]
    fn discarded_subtrees_still_limit_the_global_bound() {
        use super::{BinaryHeap, Choice, State, narrow};

        let mut queue: BinaryHeap<_> = [2., 4., 1., 3., 1., 5.]
            .into_iter()
            .map(|lower| State {
                pending: None,
                choice: Choice::default(),
                unit: 1,
                low: [0.; PEAKS],
                high: [0.; PEAKS],
                spent: 0.,
                lower,
            })
            .collect();

        let omitted = narrow(&mut queue);

        // Even if pricing raises every retained bound to ten, one
        // unexamined subtree still has a bound of three.
        assert_eq!(omitted, 3.);
        assert_eq!(queue.len(), 3);
        assert_eq!(queue.pop().unwrap().lower, 1.);
        assert_eq!(queue.pop().unwrap().lower, 1.);
        assert_eq!(queue.pop().unwrap().lower, 2.);
    }

    #[test]
    fn one_continuous_run_covers_every_hour_with_one_start() {
        let fleet = Fleet {
            units: vec![generator(7, false, 0), generator(7, false, 0)],
            demand: vec![1.; 7],
        };

        let peaks: [Peak; PROJECTED] = std::array::from_fn(|hour| Peak { hour, premium: 1. });
        let mut work = Work {
            nodes: 0,
            limit: 1,
            stop: &|| false,
        };

        let partial = fleet
            .cover_hours(&[0.; 7], &peaks, 100., &mut work, None)
            .unwrap();
        assert!(partial <= 23.);
        assert_eq!(work.nodes, 1);
        assert!(
            fleet
                .cover_hours(&[0.; 7], &peaks, 100., &mut work, None)
                .is_none()
        );

        // At least one generator must run every hour at cost 3. Keeping
        // the first one online attains that cost with a single start at 2.
        work.limit = 1000;

        for target in [22., 23., 100.] {
            let lower = fleet
                .cover_hours(&[0.; 7], &peaks, target, &mut work, None)
                .unwrap();

            let expected = target.min(23.);

            assert!(
                lower <= expected && expected - lower < 1e-10,
                "{lower} vs {expected}"
            );
        }
    }

    #[test]
    fn complete_cover_keeps_the_cheapest_conditional_bound() {
        let mut units = vec![generator(7, true, 0), generator(7, true, 0)];

        for g in &mut units {
            g.from = 0.;
            g.to = 2.;
        }

        units[1].low = 2.;
        units[1].fixed = 4.;
        let fleet = Fleet {
            units,
            demand: vec![2.; 7],
        };

        let peaks: [Peak; PROJECTED] = std::array::from_fn(|hour| Peak { hour, premium: 1. });
        let mut work = Work {
            nodes: 0,
            limit: 100_000,
            stop: &|| false,
        };

        // Generator 0 has the smaller fixed cost, but producing the
        // required extra unit of power makes it dearer in every hour.
        let visits = std::cell::Cell::new(0);
        let mut price = |masks: &[u64], work: &mut Work<'_>| {
            if !work.take() {
                return None;
            }

            visits.set(visits.get() + 1);

            let mut value = 0.;

            for t in 0..7 {
                let on = |i: usize| masks[i] & (1 << t) != 0;

                value += match (on(0), on(1)) {
                    (true, false) => 4.5,
                    (false, true) => 4.,
                    _ => return Some(100.),
                };
            }

            Some(value)
        };

        let lower = fleet
            .cover_hours(&[0.; 7], &peaks, 100., &mut work, Some(&mut price))
            .unwrap();

        assert!(visits.get() > 1);
        assert!(lower <= 28. && 28. - lower < 1e-10, "{lower}");

        // A cut just before the last leaf still needs to account for
        // all the previously priced leaves and the unexplored frontier.
        let nodes = work.nodes;
        let stride = nodes.div_ceil(32) as usize;

        for limit in (1..nodes).step_by(stride).chain([nodes - 1]) {
            work.nodes = 0;
            work.limit = limit;
            let partial = fleet
                .cover_hours(&[0.; 7], &peaks, 100., &mut work, Some(&mut price))
                .unwrap();

            assert!(partial <= 28., "limit {limit}, partial bound {partial}");
            assert_eq!(work.nodes, limit);
        }
    }

    #[test]
    fn complete_cover_checks_the_last_load_even_at_zero_premium() {
        let fleet = Fleet {
            units: vec![generator(8, false, 0)],
            demand: vec![0., 0., 0., 0., 0., 0., 0., 1.],
        };

        // Only the first seven prices carry a positive premium.
        // The last hour requires the unit to start, at cost 2 + 3.
        let prices = [6., 6., 6., 6., 6., 6., 6., 0.];
        let mut work = Work {
            nodes: 0,
            limit: 10000,
            stop: &|| false,
        };

        let mut visited = 0;
        let lower = fleet
            .complete_bound(&prices, 7., 0.0..100., &mut work, &mut |masks, _| {
                assert_ne!(masks[0] & (1 << 7), 0);
                visited += 1;
                Some(5.)
            })
            .unwrap();

        assert!(visited > 0);
        assert!(lower <= 5. && 5. - lower < 1e-10);
    }

    #[test]
    fn complete_cover_screens_both_loads_beyond_the_priced_hours() {
        let mut demand = vec![0.; 10];
        demand[8..].fill(1.);
        let fleet = Fleet {
            units: vec![generator(10, false, 0)],
            demand,
        };

        // One startup at hour eight covers the last two periods
        // for 2 + 3 + 3. No schedule missing either period may
        // reach the conditional cost callback.
        let mut prices = [6.; 10];
        prices[8..].fill(0.);
        let mut work = Work {
            nodes: 0,
            limit: 10000,
            stop: &|| false,
        };

        let mut visits = 0;
        let lower = fleet
            .complete_bound(&prices, 7., 0.0..100., &mut work, &mut |masks, _| {
                assert_eq!(masks[0] >> 8, 3);
                visits += 1;
                Some(8.)
            })
            .unwrap();

        assert!(visits > 0);
        assert!(lower <= 8. && 8. - lower < 1e-10);
    }

    #[test]
    fn seven_hour_cover_bounds_sampled_switches_and_ramps() {
        // Enumerate each unit directly at outputs 0, 1 and 2. The initially
        // online unit starts at 3 and may shut down after the first hour.
        let schedules = |initial: bool| {
            let mut legal = Vec::new();

            'schedule: for mut code in 0..3_usize.pow(7) {
                let mut output = [0.; 7];
                let mut cost = 0.;
                let mut locked = usize::from(initial);
                let mut previous: i32 = if initial { 3 } else { 0 };

                for (t, q) in output.iter_mut().enumerate() {
                    let power = (code % 3) as i32;
                    code /= 3;

                    if (power - previous).abs() > 1 {
                        continue 'schedule;
                    }
                    if (power == 0) != (previous == 0) {
                        if t < locked {
                            continue 'schedule;
                        }
                        locked = t + 2;

                        if power > 0 {
                            cost += 2.;
                        }
                    }

                    *q = f64::from(power);
                    cost += [0., 3., 4.5][power as usize];
                    previous = power;
                }
                legal.push((output, cost));
            }

            legal
        };

        let mut fleet = Fleet {
            units: vec![generator(7, true, 1), generator(7, false, 0)],
            demand: vec![0.; 7],
        };

        let peaks: [Peak; PROJECTED] = std::array::from_fn(|hour| Peak {
            hour,
            premium: [7., 8., 1., 0.5, 0.75, 4., 2.][hour],
        });

        let mut work = Work {
            nodes: 0,
            limit: u64::MAX,
            stop: &|| false,
        };

        // Pair each legal schedule with a schedule of the other unit.
        let left = schedules(true);
        let right = schedules(false);
        let pairs = left.iter().cycle().zip(right.iter().rev().cycle());

        for (&(x, a), &(y, b)) in pairs.take(left.len().max(right.len())) {
            for j in 0..PROJECTED {
                fleet.demand[j] = x[j] + y[j];
            }
            let lower = fleet
                .cover_hours(
                    &[1., 6., 2., -3., 5., 4., 3.],
                    &peaks,
                    a + b + 1.,
                    &mut work,
                    None,
                )
                .unwrap();

            assert!(lower <= a + b, "{x:?} + {y:?}, {lower} > {}", a + b);
        }
        assert!(work.nodes > 0);
    }

    #[test]
    fn projections_leave_short_budgets_intact_and_respect_the_cap() {
        let n = super::MAX_STATES as u64;

        for limit in [0, 1, n / 2, n - 1] {
            assert_eq!(super::projection_limits(limit), [limit, 0]);
        }

        for limit in [n, n + 1, 2 * n, u64::MAX] {
            assert_eq!(super::projection_limits(limit), [n / 2, n]);
        }
    }

    #[test]
    fn smaller_projection_finds_a_candidate_and_keeps_the_stronger_bound() {
        let fleet = Fleet {
            units: (0..3)
                .map(|_| {
                    let mut unit = generator(7, false, 0);
                    unit.fixed = 30.;
                    unit
                })
                .collect(),
            demand: vec![1.; 7],
        };

        let prices = [5.5, 6., 7., 8., 7., 6., 5.25];
        // Leave exactly eleven nodes before the switch to fewer peaks.
        let limit = super::MAX_STATES as u64;
        let start = limit / 2 - 11;
        let mut work = Work {
            nodes: start,
            limit,
            stop: &|| false,
        };

        let mut proposal = Vec::new();

        // The seven-hour search would need 32 nodes. Its first 11
        // give a stronger bound than the five-hour search (150.25).
        // The latter needs seven more nodes to propose a single run.
        let lower = fleet
            .capacity_bound(&prices, 10., 750., &mut work, &mut proposal)
            .unwrap();

        assert!((lower - 160.824579124579).abs() < 1e-9);
        assert_eq!((work.nodes - start, work.limit), (18, limit));
        proposal.sort_unstable();
        assert_eq!(proposal, [0, 0, 0b11111]);
        // A projected solution need not cover the omitted hours.
        assert!(!fleet.covers_loads(&proposal));

        work.limit = work.nodes;
        proposal.clear();
        assert!(
            fleet
                .capacity_bound(&prices, 10., 750., &mut work, &mut proposal)
                .is_none()
        );
        assert!(proposal.is_empty());
        assert_eq!(work.nodes - start, 18);

        // A small original node limit gives the first search its
        // whole allowance, which suffices to finish at node 32.
        work.nodes = 0;
        work.limit = 32;
        let full = fleet
            .capacity_bound(&prices, 10., 750., &mut work, &mut proposal)
            .unwrap();

        assert_eq!(work.nodes, 32);
        assert!((full - 171.).abs() < 1e-9);
        assert!(fleet.covers_loads(&proposal));
    }

    #[test]
    fn repeated_demand_reuses_only_the_capacity_cost() {
        use super::{Cover, Curve, Offer, Quotes, State};
        let prices = std::array::from_fn(|j| if j == 0 { 1. } else { 0. });
        let cover = Cover {
            units: Vec::new(),
            balance: None,
            prices,
            target: 20.,
            suffix: vec![std::array::from_fn(|_| {
                Curve(Box::new([(4., 9.), (2., 3.)]))
            })],
        };

        let mut quotes = Quotes::default();
        let offer = Offer {
            capacity: [1.; PEAKS],
            ..Offer::default()
        };

        // The lower endpoint selects a step on the supply curve.
        // The upper endpoint and prior spending still vary by offer.
        for (low, high, spent, expected) in [
            (3., 3., 0., 6.),
            (3., 4., 2., 7.),
            (2., 2., 2., 3.),
            (5., 5., 0., 20.),
        ] {
            let mut state = State {
                pending: None,
                choice: Default::default(),
                unit: 0,
                low: [low + 1.; PEAKS],
                high: [high + 1.; PEAKS],
                spent,
                lower: spent,
            };
            cover.price(&mut state, &mut quotes, Some(&offer));

            if expected == cover.target {
                assert!(state.lower >= expected);
            } else {
                assert!((state.lower - expected).abs() < 1e-12);
                assert_eq!(state.low, [low.next_down(); PEAKS]);
                assert_eq!(state.high, [high.next_up(); PEAKS]);
            }
        }
    }
}
