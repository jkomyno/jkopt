//! Read a rectangular calendar in chain order. Reject missing arcs,
//! overlapping capacities and charges shared across dates.

use super::read::{NONE, Orders, small};
use super::{Axis, Balance, Dispatch, Pool, Problem, STREAMS, Schedule, gated_columns, members};

struct Supply {
    day: usize,
    incoming: usize,
    pool: Pool,
}

// Follow the backlog columns rather than assuming input order.
// A rectangular calendar has the same number of dates on every chain.
pub(super) fn timeline(p: &Problem, o: &Orders, n: usize) -> Option<(Vec<Balance>, Vec<usize>)> {
    let m = o.stages.len();

    if !(1..=32).contains(&n) || !m.is_multiple_of(n) {
        return None;
    }
    let days = m / n;

    let mut slot = vec![NONE; m];

    for (k, (end, _)) in o.last.iter().enumerate().filter(|&(_, &b)| b).enumerate() {
        let mut tail = Some(end);

        for t in (0..days).rev() {
            let i = tail?;
            slot[i] = t * n + k;
            let b = &o.stages[i];
            tail = b.previous;
        }
        if tail.is_some() {
            return None;
        }
    }

    let mut cell = vec![NONE; p.num_vars()];

    let mut column = vec![NONE; m];

    for (j, &i) in o.position.iter().enumerate() {
        if i != NONE {
            cell[j] = slot[i];

            if o.link[j].gate == NONE {
                column[slot[i]] = j;
            }
        }
    }

    let balances = column
        .into_iter()
        .map(|j| {
            let b = &o.stages[o.position[j]];
            Balance {
                column: j,
                amount: b.demand as usize,
                penalty: b.penalty,
                limit: p.var_bounds().upper()[j].ceil() as usize,
            }
        })
        .collect::<Vec<_>>();

    Some((balances, cell))
}

pub(super) fn dimensions(
    n: usize,
    balances: &[Balance],
    mut record: impl FnMut(Axis),
) -> Option<usize> {
    if n > STREAMS {
        return None;
    }

    let mut width = 1;

    for k in 0..n {
        let size = 1 + balances[k..]
            .iter()
            .step_by(n)
            .map(|b| b.amount)
            .sum::<usize>();

        if size > 8192 / width {
            return None;
        }
        record(Axis { step: width, size });
        width *= size;
    }

    Some(width)
}

pub(super) struct Offers<'a> {
    axes: &'a [Axis],
    width: usize,
    work: usize,
    fleet: Vec<Dispatch>,
}

impl Offers<'_> {
    pub(super) fn add(&mut self, mut d: Dispatch) -> Option<()> {
        let active = d.modes[0] | d.modes[1];
        let demand = members(active)
            .map(|k| self.axes[k].size - 1)
            .sum::<usize>();
        d.capacity = d.capacity.min(demand);
        self.work += self.width * (d.capacity + 1) * active.count_ones() as usize;

        if self.work > 4_000_000 || (self.fleet.len() + 1) * self.width > 512_000 {
            return None;
        }

        self.fleet.push(d);
        Some(())
    }
}

fn individual(p: &Problem, o: &Orders, cell: &[usize], offers: &mut Offers<'_>) -> Option<()> {
    let n = offers.axes.len();

    let mut covered = vec![false; p.num_vars()];

    for i in 0..p.num_rows() {
        let Some((gate, mut flows)) = gated_columns(p, &o.integer, i) else {
            continue;
        };

        if p.objective()[gate] == 0. {
            // A single unpriced switch can control several paid stops.
            // Even with unit loads these are not independent trips.
            let mut visits = flows
                .filter(|&j| cell[j] != NONE && o.link[j].gate != NONE)
                .map(|j| o.link[j].gate);

            if let Some(first) = visits.next()
                && visits.any(|z| z != first)
            {
                return None;
            }

            continue;
        }

        let Some(first) = flows.find(|&j| cell[j] != NONE && o.link[j].gate == gate) else {
            continue;
        };

        if std::mem::replace(&mut covered[gate], true) {
            return None;
        }

        let (cols, a) = p.constraints().row(i);
        let mut d = Dispatch {
            gate: gate as u16,
            choice: o.link[gate].choice,
            fee: small(p.sense().sign() * p.objective()[gate])?,
            day: cell[first] / n,
            deliveries: [u16::MAX; STREAMS],
            rates: [0; STREAMS],
            modes: [0; 2],
            capacity: 0,
        };

        let mode = o.link[first].mode;
        let mut split = mode != 0;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if j == gate {
                d.capacity = small(v.abs())? as usize;
                continue;
            }
            if cell[j] == NONE || o.link[j].gate != gate || v.abs() != 1. || cell[j] / n != d.day {
                return None;
            }
            let k = cell[j] % n;

            if d.deliveries[k] != u16::MAX {
                return None;
            }

            covered[j] = true;
            d.deliveries[k] = j as u16;
            d.rates[k] = small(p.sense().sign() * p.objective()[j])? as u32;
            let other = o.link[j].mode;
            split &= mode.abs() == other.abs();
            d.modes[usize::from(mode != other)] |= 1 << k;
        }
        if !split {
            d.modes = [d.modes[0] | d.modes[1], 0];
        }
        offers.add(d)?;
    }

    let flow = |j: usize| cell[j] != NONE && o.link[j].gate != NONE;

    if (0..p.num_vars()).any(|j| flow(j) && !covered[j]) {
        return None;
    }

    let fleet = &mut offers.fleet;
    let member = |d: &Dispatch| o.link[d.gate as usize].member;
    fleet.sort_unstable_by_key(|d| (d.day, d.choice, member(d)));

    for offers in fleet.chunk_by_mut(Dispatch::alternatives) {
        // Several payments activated by the same member are not
        // mutually exclusive. Relax the whole choice in that case.
        if offers.windows(2).any(|w| member(&w[0]) == member(&w[1])) {
            for d in offers {
                d.choice = 0;
            }
        }
    }

    Some(())
}

impl Schedule {
    pub(super) fn read(p: &Problem, o: &Orders) -> Option<Self> {
        let n = o.last.iter().filter(|&&b| b).count();

        if n > STREAMS {
            return None;
        }
        let (balances, cell) = timeline(p, o, n)?;
        let days = balances.len() / n;
        let mut axes = Vec::with_capacity(n);
        let width = dimensions(n, &balances, |a| axes.push(a))?;

        let mut offers = Offers {
            axes: &axes,
            width,
            work: 0,
            fleet: Vec::new(),
        };

        if individual(p, o, &cell, &mut offers).is_none() {
            offers.fleet.clear();
            offers.work = 0;
            super::vehicles::combinations(p, o, n, &cell, &mut offers)?;
            offers.fleet.sort_unstable_by_key(|d| (d.day, d.choice));
        }
        let fleet = offers.fleet;
        let flow = |j: usize| cell[j] != NONE && o.link[j].gate != NONE;

        let pools = supplies(p, o, &cell, n, &balances, flow)?;
        // Otherwise fixing a dispatch mode would still leave a
        // coupling capacity across several source pools.
        let first = &pools[..pools.len() / days];

        if !first.is_empty()
            && fleet.iter().any(|d| {
                d.modes
                    .iter()
                    .any(|&mode| !first.iter().any(|s| u32::from(mode) & !s.streams == 0))
            })
        {
            return None;
        }

        Some(Self {
            width,
            axes,
            balances,
            pools,
            fleet,
        })
    }
}

// For each pool add the stock balances through the current date.
// Remaining stock equals its streams' total backlog minus the
// cumulative excess demand. Each delivery must occur exactly once.
pub(super) fn supplies(
    p: &Problem,
    o: &Orders,
    cell: &[usize],
    n: usize,
    balances: &[Balance],
    flow: impl Fn(usize) -> bool,
) -> Option<Vec<Pool>> {
    let rows = p.row_bounds();
    let days = balances.len() / n;
    let mut stocks = Vec::new();

    let mut seen = vec![false; p.num_vars()];

    for i in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(i);
        let Some(at) = cols.iter().position(|&j| flow(j as usize)) else {
            continue;
        };

        if cols.iter().any(|&j| {
            o.integer[j as usize] || (!flow(j as usize) && p.objective()[j as usize] != 0.)
        }) {
            continue;
        }

        let day = cell[cols[at] as usize] / n;
        let sign = a[at];

        // Ignore separate limits on subsets of a shipment. Until
        // the final date a stock balance must carry stock forward.
        if seen[cols[at] as usize]
            || (days > 1 && cols.iter().all(|&j| flow(j as usize)))
            || (day + 1 < days
                && !cols
                    .iter()
                    .zip(a)
                    .any(|(&j, &v)| !flow(j as usize) && v == sign))
        {
            continue;
        }

        let rhs = small(if sign > 0. {
            rows.upper()[i]
        } else {
            -rows.lower()[i]
        })?;

        let mut incoming = NONE;
        let mut end = NONE;
        let mut streams = 0;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if v.abs() != 1. {
                return None;
            }
            if flow(j) {
                if v != sign || cell[j] / n != day || std::mem::replace(&mut seen[j], true) {
                    return None;
                }
                streams |= 1 << (cell[j] % n);
            } else if v == sign && end == NONE {
                end = j;
            } else if v != sign && incoming == NONE {
                incoming = j;
            } else {
                return None;
            }
        }
        stocks.push(Supply {
            day,
            incoming,
            pool: Pool {
                streams,
                column: end,
                deficit: -rhs,
            },
        });
    }

    if stocks.is_empty() {
        return Some(Vec::new());
    }

    if !stocks.len().is_multiple_of(days) || (0..p.num_vars()).any(|j| flow(j) && !seen[j]) {
        return None;
    }

    stocks.sort_unstable_by_key(|s| (s.day, s.pool.streams));
    let count = stocks.len() / days;
    let mut pools = Vec::<Pool>::with_capacity(stocks.len());
    let mut used = 0;

    for (i, s) in stocks.into_iter().enumerate() {
        let day = i / count;
        let mut pool = s.pool;

        if i.is_multiple_of(count) {
            used = 0;
        }
        if day != s.day || used & pool.streams != 0 {
            return None;
        }
        used |= pool.streams;

        if day == 0 {
            if s.incoming != NONE {
                return None;
            }
        } else {
            let last = &pools[i - count];

            if last.streams != pool.streams || s.incoming != last.column || s.incoming == NONE {
                return None;
            }

            pool.deficit += last.deficit;
        }
        for j in members(pool.streams) {
            pool.deficit += balances[n * day + j].amount as i64;
        }
        pools.push(pool);
    }
    Some(pools)
}
