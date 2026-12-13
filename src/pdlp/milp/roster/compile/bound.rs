//! Lower bound for integer rosters with explicit interval partitions.
//! A proposed interpretation of the matrix is insufficient for pruning.
//! Reconstruct every required row and find it in the original problem.

use super::{Builder, Cost, Problem, Role, Simplex, WIDTH};

struct Rows<'a> {
    p: &'a Problem,
    simplex: &'a Simplex,
}

impl Rows<'_> {
    fn require(&self, terms: &mut [(u32, i8)], lo: f64, hi: f64) -> Option<()> {
        let &(anchor, _) = terms
            .iter()
            .min_by_key(|(j, _)| self.simplex.column_rows(*j as usize).len())?;
        terms.sort_unstable();

        let bounds = self.p.row_bounds();

        for &i in self.simplex.column_rows(anchor as usize) {
            let i = i as usize;

            if bounds.lower()[i] < lo || bounds.upper()[i] > hi {
                continue;
            }
            let (js, a) = self.p.constraints().row(i);

            if js.len() == terms.len()
                && js
                    .iter()
                    .zip(a)
                    .zip(terms.iter())
                    .all(|((&j, &v), &(col, sign))| j == col && v == f64::from(sign))
            {
                return Some(());
            }
        }
        None
    }
}

// An interval covering day d is selected exactly once when the day is
// active. Forbid consecutive pieces of the same run at every boundary.
// Together these force the unique maximal runs of the activity mask.
fn partition(rows: &Rows, active: &[&[u32]], runs: &[u32], rest: bool) -> Option<()> {
    let n = active.len();
    let rhs = f64::from(rest);
    let mut terms = Vec::new();

    for (d, cols) in active.iter().enumerate() {
        terms.clear();
        terms.extend(cols.iter().map(|&j| (j, 1)));

        for start in 0..=d {
            for end in d + 1..=n {
                let j = runs[start * WIDTH + end];

                if j == u32::MAX {
                    return None;
                }
                terms.push((j, if rest { 1 } else { -1 }));
            }
        }
        rows.require(&mut terms, rhs, rhs)?;

        if d > 0 {
            terms.clear();
            terms.extend((0..d).map(|s| (runs[s * WIDTH + d], 1)));
            terms.extend((d + 1..=n).map(|e| (runs[d * WIDTH + e], 1)));
            rows.require(&mut terms, f64::NEG_INFINITY, 1.)?;
        }
    }
    Some(())
}

fn verify(rows: &Rows, roster: &Builder, roles: &[Role], stop: &impl Fn() -> bool) -> Option<()> {
    let mut runs = vec![u32::MAX; roster.costs.len() * 3 * WIDTH * WIDTH];

    let mut groups = vec![[u32::MAX; 8]; roster.costs.len()];

    for (j, role) in roles.iter().enumerate() {
        let slot = match *role {
            Role::Group(w, g) => &mut groups[w][g],
            Role::Interval(w, k, mask) => {
                let start = mask.trailing_zeros() as usize;
                let end = 32 - mask.leading_zeros() as usize;
                &mut runs[((w * 3 + k) * WIDTH + start) * WIDTH + end]
            }
            _ => continue,
        };

        if *slot != u32::MAX || rows.p.var_bounds().upper()[j] != 1. {
            return None;
        }

        *slot = j as u32;
    }

    let mut days = roster.columns.chunks_exact(roster.kinds);

    for (w, cost) in roster.costs.iter().enumerate() {
        if stop() {
            return None;
        }

        let shifts: Vec<_> = days.by_ref().take(roster.days).collect();
        let indices = |k: usize| &runs[(3 * w + k) * WIDTH * WIDTH..];
        partition(rows, &shifts, indices(0), false)?;
        partition(rows, &shifts, indices(1), true)?;

        // A group is active iff at least one of its days is worked.
        let flags = &groups[w][..cost.groups.len()];

        for (&flag, &mask) in flags.iter().zip(&cost.groups) {
            if flag == u32::MAX {
                return None;
            }
            let mut all = vec![(flag, 1)];

            for (d, cols) in shifts.iter().enumerate() {
                if mask & (1 << d) == 0 {
                    continue;
                }

                let mut terms = vec![(flag, 1)];
                terms.extend(cols.iter().map(|&j| (j, -1)));
                all.extend_from_slice(&terms[1..]);
                rows.require(&mut terms, 0., f64::INFINITY)?;
            }

            rows.require(&mut all, f64::NEG_INFINITY, 0.)?;
        }
        partition(
            rows,
            &flags.iter().map(std::slice::from_ref).collect::<Vec<_>>(),
            indices(2),
            false,
        )?;
    }
    Some(())
}

#[derive(PartialEq)]
struct Calendar {
    days: usize,
    runs: Vec<u16>,
    count: [u16; WIDTH],
    groups: Vec<u32>,
    local: Vec<(usize, [u16; 8])>,
}

impl Calendar {
    fn project(cost: &Cost) -> Self {
        // Minimize each three-day window over shift types independently.
        // Allowing incompatible choices across windows only lowers cost.
        let mut local = Vec::new();

        for (d, table) in cost.local.iter().enumerate() {
            let mut min = [u16::MAX; 8];

            for (code, &value) in table.iter().enumerate() {
                let bits = usize::from(code % 5 != 0)
                    + 2 * usize::from(code / 5 % 5 != 0)
                    + 4 * usize::from(code / 25 != 0);
                min[bits] = min[bits].min(value);
            }
            if min != [0; 8] {
                local.push((d, min));
            }
        }

        Self {
            days: cost.local.len() + 2,
            runs: cost.runs.clone(),
            count: cost.count,
            // Flags with no run charges cannot affect calendar costs.
            // Local penalties involving those flags are already in the windows.
            groups: if cost.runs[2 * WIDTH * WIDTH..].iter().all(|&x| x == 0) {
                vec![]
            } else {
                cost.groups.clone()
            },
            local,
        }
    }

    fn counted(
        &self,
        prices: &Prices,
        work: &mut usize,
        stop: &dyn Fn() -> bool,
    ) -> Option<(i64, u32)> {
        Some(Suffix::build(self, prices, work, stop)?.relaxed())
    }

    fn extra(&self, mask: u32) -> i64 {
        let mut sum = i64::from(self.count[mask.count_ones() as usize]);

        for &(d, ref table) in &self.local {
            sum += i64::from(table[((mask >> d) & 7) as usize]);
        }

        sum + self.group_cost(mask)
    }

    fn group_cost(&self, mask: u32) -> i64 {
        let mut sum = 0;
        let mut flags = self
            .groups
            .iter()
            .enumerate()
            .fold(0u32, |m, (g, &days)| m | u32::from(mask & days != 0) << g);

        while flags != 0 {
            let start = flags.trailing_zeros() as usize;
            let end = start + (flags >> start).trailing_ones() as usize;
            sum += i64::from(self.runs[(2 * WIDTH + start) * WIDTH + end]);
            flags &= !((1 << end) - 1);
        }
        sum
    }
}

// Exact fixed-point pricing. Each path has <=31 runs and at most 31
// day prices of magnitude <= 2^20 plus a u16 shift cost scaled by
// 1024. Even 128 such calendars and the demand term fit in i64.
const SCALE: i64 = 1024;

type Prices = [i64; WIDTH];

mod cover;
mod suffix;

use suffix::Suffix;

struct Pricing<'a> {
    calendar: &'a Calendar,
    stop: &'a dyn Fn() -> bool,
    prefix: Prices,
    suffix: [Prices; 2],
    best: (i64, u32),
    // In enumeration mode the cutoff stays fixed to include every tie.
    pool: Option<Vec<(i64, u32)>>,
    order: [[[u8; WIDTH]; WIDTH]; 2],
}

impl<'a> Pricing<'a> {
    fn arc(&self, k: usize, start: usize, end: usize) -> i64 {
        let cost = i64::from(self.calendar.runs[(k * WIDTH + start) * WIDTH + end]) * SCALE;

        if k == 0 {
            cost + self.prefix[start] - self.prefix[end]
        } else {
            cost
        }
    }

    fn visit(
        &mut self,
        k: usize,
        start: usize,
        mask: u32,
        cost: i64,
        work: &mut usize,
    ) -> Option<()> {
        if cost + self.suffix[k][start] >= self.best.0 {
            return Some(());
        }
        if start == self.calendar.days {
            let value = cost + self.calendar.extra(mask) * SCALE;

            if let Some(items) = &mut self.pool {
                if value < self.best.0 {
                    if items.len() == 64 {
                        return None;
                    }
                    items.push((value, mask));
                }
            } else {
                self.best = self.best.min((value, mask));
            }
            return Some(());
        }

        *work = work.checked_sub(1)?;

        if work.is_multiple_of(4096) && (self.stop)() {
            return None;
        }
        for i in start + 1..=self.calendar.days {
            let end = self.order[k][start][i] as usize;
            let next = cost + self.arc(k, start, end);

            if next + self.suffix[1 - k][end] >= self.best.0 {
                break;
            }
            let active = if k == 0 { (1 << end) - (1 << start) } else { 0 };
            self.visit(1 - k, end, mask | active, next, work)?;
        }
        Some(())
    }

    fn prepare(
        calendar: &'a Calendar,
        prices: &Prices,
        stop: &'a impl Fn() -> bool,
    ) -> Option<Self> {
        let mut dp = Pricing {
            calendar,
            stop,
            prefix: [0; WIDTH],
            suffix: [[0; WIDTH]; 2],
            best: (i64::MAX, 0),
            pool: None,
            order: [[[0; WIDTH]; WIDTH]; 2],
        };

        for (d, &price) in prices.iter().take(calendar.days).enumerate() {
            dp.prefix[d + 1] = dp.prefix[d] + price;
        }

        // Ignore nonnegative count, group and local penalties until a
        // complete calendar is known. The cheapest suffix bounds every
        // completion even when some day prices are negative.
        for start in (0..calendar.days).rev() {
            for k in 0..2 {
                let mut arcs = [(0i64, 0u8); WIDTH];
                let arcs = &mut arcs[start + 1..=calendar.days];

                for (arc, end) in arcs.iter_mut().zip(start + 1..=calendar.days) {
                    *arc = (dp.arc(k, start, end) + dp.suffix[1 - k][end], end as u8);
                }
                arcs.sort_unstable();
                dp.suffix[k][start] = arcs[0].0;

                for (i, &(_, end)) in (start + 1..).zip(arcs.iter()) {
                    dp.order[k][start][i] = end;
                }
            }
        }

        Some(dp)
    }

    fn run(&mut self, work: &mut usize) -> Option<()> {
        for k in 0..2 {
            self.visit(k, 0, 0, 0, work)?;
        }
        Some(())
    }

    fn minimum(
        calendar: &'a Calendar,
        prices: &Prices,
        work: &mut usize,
        stop: &'a impl Fn() -> bool,
    ) -> Option<(i64, u32)> {
        if calendar.groups.is_empty() {
            return calendar.counted(prices, work, stop);
        }

        let mut dp = Self::prepare(calendar, prices, stop)?;
        dp.run(work)?;
        Some(dp.best)
    }

    fn collect(mut self, minimum: i64, limit: i64, work: &mut usize) -> Option<Vec<(i64, u32)>> {
        self.pool = Some(vec![]);
        self.best.0 = minimum + limit + 1;
        self.run(work)?;
        let mut items = self.pool?;

        for (v, _) in &mut items {
            *v -= minimum;
        }
        items.sort_unstable();
        (!items.is_empty()).then_some(items)
    }
}

pub(in super::super) struct Dual {
    families: Vec<(Calendar, i64)>,
    workers: Vec<(usize, Prices)>,
    demand: Prices,
}

pub(super) fn prepare(
    p: &Problem,
    simplex: &Simplex,
    roster: &Builder,
    roles: &[Role],
    stop: &impl Fn() -> bool,
) -> Option<Dual> {
    if p.offset() != 0. {
        return None;
    }
    verify(&Rows { p, simplex }, roster, roles, stop)?;

    let mut families: Vec<(Calendar, i64)> = vec![];
    let mut classes = vec![];

    for cost in &roster.costs {
        let cal = Calendar::project(cost);
        let idx = families
            .iter()
            .position(|(other, _)| *other == cal)
            .unwrap_or(families.len());

        if idx == families.len() {
            families.push((cal, 0));
        }
        families[idx].1 += 1;
        classes.push(idx);
    }

    let mut demand = [0; WIDTH];

    for (d, need) in demand.iter_mut().enumerate().take(roster.days) {
        for k in 0..roster.kinds {
            let rhs = p.row_bounds().lower()[d * roster.kinds + k];

            if !(0.0..=128.).contains(&rhs) || rhs.fract() != 0. {
                return None;
            }

            *need += rhs as i64;
        }
    }

    // Start with one pricing problem per distinct calendar. At the best
    // day prices, restore the cheapest shift cost on each worked day and
    // refine the prices with one independent problem per worker.
    let mut workers = vec![];

    for (w, cols) in roster
        .columns
        .chunks_exact(roster.days * roster.kinds)
        .enumerate()
    {
        let mut shift = [0; WIDTH];

        for (d, js) in cols.chunks_exact(roster.kinds).enumerate() {
            shift[d] = js.iter().map(|&j| p.objective()[j as usize] as i64).min()? * SCALE;
        }

        workers.push((classes[w], shift));
    }

    Some(Dual {
        families,
        workers,
        demand,
    })
}

impl Dual {
    // For ANY day prices y, a feasible schedule costs at least
    // demand.y + sum_w min_m (cost_w(m) - m.y), because selected
    // worker masks sum to demand. Only completed rounds count. Floating
    // point selects the next prices and never enters this inequality.
    pub(in super::super) fn lower(&self, stop: impl Fn() -> bool) -> (f64, Option<Vec<u32>>) {
        let demand = self.demand;
        let grouped: Vec<_> = self
            .families
            .iter()
            .map(|(cal, n)| (cal, *n, [0; WIDTH]))
            .collect();

        let individual: Vec<_> = self
            .workers
            .iter()
            .map(|(idx, shift)| (&self.families[*idx].0, 1, *shift))
            .collect();

        let mut prices = [0i64; WIDTH];
        let mut best = 0;
        let mut best_prices = prices;
        let mut work = 6_000_000;
        let free_groups = self.families.iter().all(|(cal, _)| cal.groups.is_empty());
        let mut relax = false;

        // With polynomial pricing, spend most rounds on individual costs.
        // A costly group search can also switch the next stage to that path.
        let coarse = if free_groups { 32 } else { 96 };
        let fine = if free_groups { 64 } else { 32 };

        // When group pricing was too expensive, first find useful prices
        // with relaxed calendars, then tighten them with exact completions.
        'stage: for stage in 0..3 {
            let (batch, rounds, initial) = match stage {
                0 => (&grouped, coarse, 6.),
                1 if relax => (&individual, 96, 3.),
                1 => (&individual, fine, 0.5),
                _ if relax => (&individual, 96, 1.),
                _ => break,
            };

            prices = best_prices;
            let mut velocity = [0.; WIDTH];

            for round in 0..rounds {
                let mut value = prices.iter().zip(demand).map(|(a, b)| a * b).sum::<i64>();
                let mut grad = demand;

                for (cal, n, shift) in batch {
                    if stop() {
                        break 'stage;
                    }

                    let adjusted = std::array::from_fn(|i| prices[i] - shift[i]);
                    // If a single pricing problem exhausts its allowance,
                    // temporarily drop nonnegative group charges. The
                    // final stage restores them with suffix bounds.
                    let priced = if stage == 2 {
                        Suffix::build(cal, &adjusted, &mut work, &stop)
                            .and_then(|suffix| suffix.exact(&mut work, &stop))
                    } else if relax || cal.groups.is_empty() {
                        cal.counted(&adjusted, &mut work, &stop)
                    } else {
                        let limit = work.min(65_536);
                        let mut remaining = limit;
                        let exact = Pricing::minimum(cal, &adjusted, &mut remaining, &stop);
                        work -= limit - remaining;

                        exact.or_else(|| {
                            relax = true;
                            cal.counted(&adjusted, &mut work, &stop)
                        })
                    };
                    let Some((cost, mask)) = priced else {
                        break 'stage;
                    };
                    value += n * cost;

                    for (d, g) in grad.iter_mut().enumerate() {
                        *g -= n * i64::from((mask >> d) & 1);
                    }
                }

                if value > best {
                    best = value;
                    best_prices = prices;
                }

                let mut norm = 0.;

                for (v, g) in velocity.iter_mut().zip(grad) {
                    *v = 0.5 * *v + g as f64;
                    norm += *v * *v;
                }

                if norm == 0. {
                    break;
                }
                let step = initial * SCALE as f64 * 0.002f64.powf(round as f64 / rounds as f64)
                    / norm.sqrt();

                for (p, v) in prices.iter_mut().zip(velocity) {
                    *p = (*p + (v * step).round() as i64).clamp(-(1 << 20), 1 << 20);
                }
            }
        }

        let rounded = (best + SCALE - 1).div_euclid(SCALE);

        if let Some(result) = self.combine(best_prices, &stop) {
            return result;
        }
        let plan = if free_groups {
            self.propose(best_prices, rounded, &stop)
        } else {
            None
        };
        (rounded as f64, plan)
    }

    // A short list can supply a schedule. It cannot establish a bound.
    fn propose(&self, prices: Prices, target: i64, stop: &impl Fn() -> bool) -> Option<Vec<u32>> {
        let mut work = 500_000;
        let mut base = prices
            .iter()
            .zip(self.demand)
            .map(|(a, b)| a * b)
            .sum::<i64>();

        let mut lists = Vec::with_capacity(self.workers.len());

        for (idx, shift) in &self.workers {
            let adjusted = std::array::from_fn(|i| prices[i] - shift[i]);
            let suffix = Suffix::build(&self.families[*idx].0, &adjusted, &mut work, stop)?;
            base += suffix.relaxed().0;
            lists.push(suffix.candidates(SCALE / 4, &mut work, stop)?);
        }

        let slack = target * SCALE - base;

        if !(0..SCALE).contains(&slack) {
            return None;
        }

        match cover::solve(&lists, &self.demand, slack, stop) {
            cover::Outcome::Found(plan) => Some(plan),
            _ => None,
        }
    }

    fn combine(&self, prices: Prices, stop: &impl Fn() -> bool) -> Option<(f64, Option<Vec<u32>>)> {
        let mut value = prices
            .iter()
            .zip(self.demand)
            .map(|(a, b)| a * b)
            .sum::<i64>();

        let mut minima = vec![];
        let mut work = 2_000_000;

        for (idx, shift) in &self.workers {
            if stop() {
                return None;
            }

            let adjusted = std::array::from_fn(|i| prices[i] - shift[i]);
            let (minimum, _) =
                Pricing::minimum(&self.families[*idx].0, &adjusted, &mut work, stop)?;
            value += minimum;
            minima.push(minimum);
        }

        // All original costs are integers. A cover reaching the rounded
        // bound must fit inside the fractional remainder in scaled units.
        let mut bound = (value + SCALE - 1).div_euclid(SCALE);
        let slack = bound * SCALE - value;
        // Include all calendars within the proof budget. Expand short
        // lists up to half a unit for a separate primal attempt. Hitting
        // any resource limit abandons the proof, even for a tied mask.
        let mut lists = vec![];

        for ((idx, shift), minimum) in self.workers.iter().zip(minima) {
            if stop() {
                return None;
            }

            let adjusted = std::array::from_fn(|i| prices[i] - shift[i]);
            let dp = Pricing::prepare(&self.families[*idx].0, &adjusted, stop)?;
            lists.push(dp.collect(minimum, slack.max(SCALE / 2), &mut work)?);
        }

        let mut full = lists.clone();

        for list in &mut full {
            list.retain(|&(v, _)| v <= slack);
        }

        let plan = match cover::solve(&full, &self.demand, slack, stop) {
            cover::Outcome::Found(plan) => Some(plan),
            cover::Outcome::Interrupted => None,
            cover::Outcome::Impossible => {
                bound += 1;

                // This smaller search is only a source of candidates.
                // Its failure can never justify another increase.
                for list in &mut lists {
                    list.retain(|&(v, _)| v <= SCALE / 2);
                }
                match cover::solve(&lists, &self.demand, slack + SCALE, stop) {
                    cover::Outcome::Found(plan) => Some(plan),
                    _ => None,
                }
            }
        };

        Some((bound as f64, plan))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn complete_ties_or_abandon_the_stronger_bound() {
        for days in [6, 7] {
            let calendar = Calendar::project(&Cost::new(days));
            let prices = [0; WIDTH];
            let mut work = 0;
            let dp = Pricing::prepare(&calendar, &prices, &|| false).unwrap();
            assert!(dp.collect(0, 0, &mut work).is_none());
            let mut work = 1000;
            let dp = Pricing::prepare(&calendar, &prices, &|| false).unwrap();
            let pool = dp.collect(0, 0, &mut work);

            if days == 6 {
                assert_eq!(pool.unwrap(), (0..64).map(|m| (0, m)).collect::<Vec<_>>());
            } else {
                assert!(pool.is_none());
            }
        }
    }

    #[test]
    fn truncated_candidates_cannot_rule_out_a_tied_optimum() {
        // Of 128 free masks the first 64 all miss day seven. A valid
        // cover exists outside the proposal pool.
        let calendar = Calendar::project(&Cost::new(7));
        let prices = [0; WIDTH];
        let mut work = 10_000;
        let suffix = Suffix::build(&calendar, &prices, &mut work, &|| false).unwrap();
        let pool = suffix.candidates(0, &mut work, &|| false).unwrap();
        assert_eq!(pool.len(), 64);
        assert!(pool.iter().all(|&(_, mask)| mask < 64));
        let mut demand = [0; WIDTH];
        demand[6] = 1;
        let dual = Dual {
            families: vec![(calendar, 2)],
            workers: vec![(0, prices); 2],
            demand,
        };
        assert_eq!(dual.lower(|| false), (0., None));
    }

    #[test]
    fn group_repricing_discards_incomplete_searches() {
        let mut cost = Cost::new(3);
        cost.groups.push(1);
        cost.runs[2 * WIDTH * WIDTH + 1] = 5;
        let calendar = Calendar::project(&cost);
        let mut prices = [0; WIDTH];
        prices[0] = SCALE;
        let mut work = 100;
        let suffix = Suffix::build(&calendar, &prices, &mut work, &|| false).unwrap();
        assert_eq!(suffix.relaxed().0, -SCALE);
        assert!(suffix.exact(&mut 0, &|| false).is_none());
        assert!(suffix.exact(&mut 1025, &|| true).is_none());
        assert_eq!(suffix.exact(&mut work, &|| false).unwrap().0, 0);
    }

    #[test]
    fn counted_pricing_handles_the_last_day_and_aborts_without_a_minimum() {
        let mut cost = Cost::new(31);
        cost.count.fill(100);
        cost.count[2] = 0;
        cost.runs[30 * WIDTH + 31] = 3;
        cost.local[28].fill(5);
        let calendar = Calendar::project(&cost);
        let mut prices = [0; WIDTH];
        prices[0] = 6 * SCALE;
        prices[30] = 7 * SCALE;
        let mut work = 10_000;
        assert_eq!(calendar.counted(&prices, &mut work, &|| true), None);
        assert_eq!(
            calendar.counted(&prices, &mut work, &|| false),
            Some((-5 * SCALE, 1 | (1 << 30)))
        );
    }

    #[test]
    fn exact_prices_match_exhaustive_masks_and_discard_partial_searches() {
        let mut seed = 131u32;
        let mut draw = || {
            seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
            seed >> 16
        };

        for days in 3..=10 {
            let mut cost = Cost::new(days);
            cost.groups = vec![3, 6, 1 << (days - 1)];

            for trial in 0..24 {
                for c in cost
                    .runs
                    .iter_mut()
                    .chain(&mut cost.count)
                    .chain(cost.local.iter_mut().flatten())
                {
                    *c = (draw() % 23) as u16;
                }

                if trial % 2 == 0 {
                    cost.runs[2 * WIDTH * WIDTH..].fill(0);
                }

                let prices: Prices = std::array::from_fn(|_| i64::from(draw()) - 32768);
                let calendar = Calendar::project(&cost);
                let mut work = 0;
                assert!(Pricing::minimum(&calendar, &prices, &mut work, &|| false).is_none());
                let mut work = 1_000_000;
                let (value, witness) =
                    Pricing::minimum(&calendar, &prices, &mut work, &|| false).unwrap();

                let mut blocks = vec![];
                let prices_by_run = Cost {
                    local: cost.local.clone(),
                    runs: cost.runs.clone(),
                    count: cost.count,
                    groups: cost.groups.clone(),
                }
                .pack(&mut blocks);

                let full = |mask: u32| {
                    let mut sum = i64::from(prices_by_run.calendar(&blocks, days, mask)) * SCALE;

                    for (d, &price) in prices.iter().enumerate().take(days) {
                        if mask & (1 << d) != 0 {
                            sum -= price;
                        }
                    }

                    for (d, table) in cost.local.iter().enumerate() {
                        let selected = (mask >> d) & 7;
                        let min = table
                            .iter()
                            .enumerate()
                            .filter(|(code, _)| {
                                let pattern = (*code % 5 != 0) as u32
                                    + 2 * (*code / 5 % 5 != 0) as u32
                                    + 4 * (*code >= 25) as u32;
                                pattern == selected
                            })
                            .map(|(_, c)| *c)
                            .min()
                            .unwrap();
                        sum += i64::from(min) * SCALE;
                    }

                    sum
                };

                let suffix = Suffix::build(&calendar, &prices, &mut work, &|| false).unwrap();
                let (relaxed, _) = suffix.relaxed();
                let (exact, plan) = suffix.exact(&mut work, &|| false).unwrap();
                assert_eq!(exact, value);
                assert_eq!(full(plan), exact);

                assert!(relaxed <= value);

                if trial % 2 == 0 {
                    assert_eq!(relaxed, value);
                }

                assert_eq!(value, full(witness));
                assert_eq!(value, (0..1 << days).map(full).min().unwrap());
            }
        }
    }
}
