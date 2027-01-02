//! Exact output profiles when both amounts and costs have small common units.
//! A period keeps the cheapest subset for each output and pattern of
//! shared packing rows. At a fixed pattern a cheaper prefix with higher
//! output permits every continuation of a more expensive, smaller one.

use super::super::{bits, candidate, subsets};
use super::{Incumbent, Model, Problem, rounding, units};
use crate::scalar::products::product_sum_sign;

const MAX_FLAGS: usize = 8;
const WIDTH: usize = 1 << MAX_FLAGS;
const MAX_CELLS: usize = u16::MAX as usize + 1;
const MAX_RECORDS: usize = u16::MAX as usize + 1;

#[derive(Default)]
struct Decision {
    home: Option<usize>,
    group: Option<usize>,
    flags: usize,
}

struct Action {
    id: usize,
    group: usize,
    cost: i64,
    shift: usize,
    flags: usize,
}

#[derive(Default)]
struct Period {
    actions: Vec<Action>,
    before: usize,
    after: usize,
    occupied: usize,
    stride: usize,
    capacity: usize,
    rate: i64,
    unit: f64,
}

fn periods(p: &Problem, m: &Model, domain: &[u8]) -> Option<Vec<Period>> {
    let mut at: Vec<_> = (0..p.num_vars()).map(|_| Decision::default()).collect();
    let mut periods: Vec<_> = (0..m.stages.len()).map(|_| Period::default()).collect();

    for (s, stage) in m.stages.iter().enumerate() {
        // Store output in local batches. The same product can be
        // measured in different units on opposite sides of a ramp.
        let mut amounts = [0.; 64];

        if stage.choices.len() > amounts.len() {
            return None;
        }

        for (&j, v) in stage.choices.iter().zip(&mut amounts) {
            if m.targets[j] > 0. {
                at[j].home = Some(s);
                *v = m.targets[j];
            }
        }
        periods[s].unit = units::divisor(&amounts[..stage.choices.len()], 0., 0.);
    }

    // Put unassigned alternatives next to their competitors where
    // possible. This choice only affects the width of the tables.
    let live = |i: usize| {
        p.constraints()
            .row(i)
            .0
            .iter()
            .map(|&j| j as usize)
            .filter(|&j| domain[j] != 0)
    };

    for g in &m.packs {
        if let Some(t) = live(g.row).find_map(|j| at[j].home) {
            for j in live(g.row) {
                at[j].home.get_or_insert(t);
            }
        }
    }

    for (s, stage) in m.stages.iter().enumerate() {
        for &j in &stage.choices {
            at[j].home.get_or_insert(s);
        }
    }

    // A disjoint local packing is handled as one multiple-choice
    // update. Each remaining packing needs a bit on the interval
    // from its first possible use through its last.
    let mut spans = [(0, 0, 0); MAX_FLAGS * super::model::MAX_STAGES];
    let mut count = 0;

    for (g, row) in m.packs.iter().enumerate() {
        let ids = live(row.row);

        if ids.clone().take(2).count() < 2 {
            continue;
        }

        let first = ids.clone().filter_map(|j| at[j].home).min()?;
        let last = ids.clone().filter_map(|j| at[j].home).max()?;

        if first == last && ids.clone().all(|j| at[j].group.is_none()) {
            for j in ids {
                at[j].group = Some(g);
            }
        } else {
            *spans.get_mut(count)? = (first, last, row.row);
            count += 1;
        }
    }

    // Greedy interval coloring in start order uses the maximum number
    // of simultaneously live rows. Later rows can reuse expired bits.
    spans[..count].sort_unstable();

    for &(first, last, row) in &spans[..count] {
        let bit = 1 << periods[first].occupied.trailing_ones();

        if bit >= WIDTH {
            return None;
        }
        for (t, p) in periods.iter_mut().enumerate().take(last + 1).skip(first) {
            p.occupied |= bit;

            if t > first {
                p.before |= bit;
            }
            if t < last {
                p.after |= bit;
            }
        }

        for j in live(row) {
            at[j].flags |= bit;
        }
    }

    // A row price transferred into the objective can put part of
    // the cost on a total. A step in output must have an exact price.
    let rate = |j: usize, unit: f64| {
        let (lo, hi) = rounding::product(p.sense().sign() * p.objective()[j], unit);
        (lo == hi).then_some(lo)
    };

    let price = units::price_unit(
        p.objective()
            .iter()
            .zip(&m.sign)
            .filter_map(|(&c, &s)| (s != 0.).then_some(Some(c)))
            .chain(
                m.stages
                    .iter()
                    .zip(&periods)
                    .map(|(s, t)| rate(s.total, t.unit)),
            ),
    )?;

    let mut counts = [0; super::model::MAX_STAGES];

    for a in &at {
        if let Some(s) = a.home {
            counts[s] += 1;
        }
    }
    for (period, count) in periods.iter_mut().zip(counts) {
        period.actions.reserve_exact(count.min(64));
    }

    for (stage, period) in m.stages.iter().zip(&mut periods) {
        period.stride = (period.occupied + 1).next_power_of_two();
        let q = (m.upper[stage.total] / period.unit).floor();

        if !(0. ..(MAX_CELLS / period.stride) as f64).contains(&q) {
            return None;
        }
        // Every possible batch count times its unit must be exact.
        // This keeps the two original products in the ramp comparison.
        if !period.unit.is_normal()
            || i128::from(units::parts(period.unit).0) * (q as i128) > 1_i128 << 53
        {
            return None;
        }
        period.capacity = q as usize;
        let rate = units::quotient(rate(stage.total, period.unit)?, price)?;

        // At most 2^16 output steps in each of 16 periods. Leave
        // space in the accumulator for all the switch costs too.
        if rate.abs() > (1_u64 << 40) as f64 {
            return None;
        }
        period.rate = rate as i64;
    }

    for (j, a) in at.into_iter().enumerate() {
        let Some(s) = a.home else { continue };
        let period = &mut periods[s];
        let q = units::quotient(m.targets[j], period.unit)?;

        if q.fract() != 0. {
            return None;
        }

        if q > period.capacity as f64 {
            continue;
        }

        let cost = units::quotient(p.objective()[j] * p.sense().sign() * m.sign[j], price)?;

        // At most 64 choices per period and 16 periods. All partial
        // sums fit in a signed word, including negative contributions.
        if cost.abs() > (1_u64 << 50) as f64 || period.actions.len() >= 64 {
            return None;
        }

        period.actions.push(Action {
            id: j,
            group: a.group.unwrap_or(m.packs.len() + j),
            cost: cost as i64,
            shift: q as usize * period.stride + a.flags,
            flags: a.flags,
        });
    }

    for period in &mut periods {
        period.actions.sort_unstable_by_key(|a| a.group);
    }

    Some(periods)
}

#[derive(Clone, Copy)]
struct Cell {
    cost: i64,
    choices: u64,
}

impl Period {
    fn fill(&self, cells: &mut Vec<Cell>, work: &mut super::Work<'_>) -> Option<()> {
        cells.clear();
        cells.resize(
            (self.capacity + 1) * self.stride,
            Cell {
                cost: i64::MAX,
                choices: 0,
            },
        );
        cells[0].cost = 0;
        let mut top = 0;
        let mut offset = 0;

        for group in self.actions.chunk_by(|x, y| x.group == y.group) {
            work.spend((top + 1) * group.len())?;
            // Every transition moves to an equal or larger index.
            // Read the source once so even a zero-output action is
            // mutually exclusive with the rest of the group.
            let mut end = top;

            for k in (0..=top).rev() {
                let old = cells[k];

                if old.cost == i64::MAX {
                    continue;
                }

                for (i, a) in group.iter().enumerate() {
                    if k & a.flags != 0 {
                        continue;
                    }
                    let next = k + a.shift;

                    if let Some(dst) = cells.get_mut(next)
                        && old.cost + a.cost < dst.cost
                    {
                        *dst = Cell {
                            cost: old.cost + a.cost,
                            choices: old.choices | (1 << (offset + i)),
                        };

                        end = end.max(next);
                    }
                }
            }
            top = end;
            offset += group.len();
        }

        cells.truncate(top + 1);
        Some(())
    }
}

#[derive(Default)]
struct Record {
    cost: i64,
    choices: u64,
    // The cell and record caps bound both indices. A packing
    // pattern fits in at most MAX_FLAGS bits.
    parent: u16,
    output: u16,
    mask: u8,
}

fn extend(
    records: &mut Vec<Record>,
    start: usize,
    period: &Period,
    cells: &[Cell],
    link: Option<super::model::Link>,
    previous_unit: f64,
    work: &mut super::Work<'_>,
) -> Option<usize> {
    let end = records.len();
    let ending = period.before & !period.after;
    let continuing = period.before & period.after;
    let mut allowed = [0; WIDTH];
    let mut retained = [0; WIDTH];
    let mut cursor = start;

    for (q, row) in cells.chunks(period.stride).enumerate().rev() {
        work.spend(period.stride)?;

        // As q decreases, the ramp admits more previous outputs.
        // Price every compatible incoming mask only once per prefix.
        while cursor < end {
            let last = &records[cursor];

            if let Some(limit) = link {
                let now = q as f64 * period.unit;
                let prev = last.output as f64 * previous_unit;
                let lo = rounding::product(limit.now, now);
                let hi = rounding::product(limit.before, prev);

                if rounding::sum(lo.0, hi.0).0 > limit.rhs
                    || (rounding::sum(lo.1, hi.1).1 > limit.rhs
                        && product_sum_sign(
                            [[limit.now, now], [limit.before, prev], [-limit.rhs, 1.]].into_iter(),
                        )
                        .is_gt())
                {
                    break;
                }
            }

            // On rows ending here only compatibility matters. For the
            // others retain exactly which permits are already spent.
            let prior = usize::from(last.mask);
            let free = ending & !prior;
            work.spend(1 << free.count_ones())?;

            for mask in subsets(free) {
                let slot = &mut allowed[mask | (prior & continuing)];

                if last.cost < records[*slot].cost {
                    *slot = cursor;
                }
            }

            cursor += 1;
        }

        for (mask, cell) in row.iter().enumerate() {
            if cell.cost == i64::MAX {
                continue;
            }

            // A continuing row can have been used earlier only if the
            // current plan leaves it free. Pass either use to the next
            // period, including periods without an incident column.
            let free = continuing & !mask;

            if free != 0 {
                work.spend((1 << free.count_ones()) - 1)?;
            }

            for prior in subsets(free) {
                let parent = allowed[(mask & ending) | prior];

                if parent == 0 {
                    continue;
                }

                let cost = records[parent].cost + cell.cost + period.rate * q as i64;
                let index = (mask & period.after) | prior;
                let best = &mut retained[index];

                if cost >= records[*best].cost {
                    continue;
                }

                if *best == 0 || usize::from(records[*best].output) != q {
                    if records.len() >= MAX_RECORDS {
                        return None;
                    }

                    *best = records.len();
                    records.push(Record::default());
                }
                records[*best] = Record {
                    cost,
                    choices: cell.choices,
                    parent: parent as u16,
                    output: q as u16,
                    mask: index as u8,
                };
            }
        }
    }

    (records.len() > end).then_some(end)
}

pub(super) fn solve(
    p: &Problem,
    ids: &[usize],
    m: &Model,
    domain: &[u8],
    stop: &dyn Fn() -> bool,
) -> Option<Incumbent> {
    let periods = periods(p, m, domain)?;
    let mut work = super::Work {
        left: 1 << 24,
        stop,
    };

    // Index zero denotes an unreachable mask. The root at index one
    // has no preceding decisions and can reach every first-period plan.
    let mut records = vec![
        Record {
            cost: i64::MAX,
            ..Record::default()
        },
        Record::default(),
    ];

    let size = periods.iter().map(|s| (s.capacity + 1) * s.stride).max()?;
    let mut cells = Vec::with_capacity(size);
    let mut first = 1;
    let mut previous_unit = 1.;

    for (stage, period) in m.stages.iter().zip(&periods) {
        if stop() {
            return None;
        }

        period.fill(&mut cells, &mut work)?;
        first = extend(
            &mut records,
            first,
            period,
            &cells,
            stage.limit,
            previous_unit,
            &mut work,
        )?;

        previous_unit = period.unit;
    }

    // Ignored side rows give a relaxation. Return an optimal plan only
    // when it is also feasible with all the original restrictions.
    let mut winner = (first..records.len()).min_by_key(|&j| records[j].cost)?;
    let mut x = m.origin.clone();

    for (stage, period) in m.stages.iter().zip(&periods).rev() {
        let r = &records[winner];
        let v = &mut x[stage.total];
        let (a, b) = rounding::sum(*v, r.output as f64 * period.unit);

        if a != b {
            return None;
        }

        *v = a;

        for k in bits(r.choices) {
            let j = period.actions[k].id;
            x[j] += m.sign[j];
        }

        winner = usize::from(r.parent);
    }

    for &i in &m.sides {
        let (cols, a) = p.constraints().row(i);
        let terms = cols.iter().zip(a).map(|(&j, &v)| [v, x[j as usize]]);
        let (lo, hi) = (p.row_bounds().lower()[i], p.row_bounds().upper()[i]);

        if lo.is_finite() && product_sum_sign(terms.clone().chain([[-lo, 1.]])).is_lt()
            || hi.is_finite() && product_sum_sign(terms.chain([[-hi, 1.]])).is_gt()
        {
            return None;
        }
    }

    if stop() {
        return None;
    }

    candidate(p, x, ids, 0.)
}
