//! Each binary decision moves load between two sets of resources.
//! With one resource per alternative, try a common price followed
//! by a proof using rounded load inequalities. With more resources
//! or if that fails, price each resource and solve for the moves
//! still cheap enough to matter. Check the original rows as well.

use super::{Incumbent, Problem, candidate};

mod choices;
#[cfg(test)]
mod tests;

const JOBS: usize = 8192;
const RESOURCES: usize = 256;
const SCALE: i64 = 1 << 16;
const LIMIT: i64 = 1 << 32;

#[derive(Clone, Copy, Default)]
struct Load {
    row: u8,
    weight: u8,
}

// Keep one load per alternative inline. Only models with further
// loads need a side vector. A one-based link fits in the unused
// space of Change (at most 2 * JOBS extra loads).
#[derive(Clone, Copy)]
struct Extra {
    load: Load,
    take: bool,
    next: u16,
}

#[derive(Clone, Copy, Default)]
struct Change {
    release: Load,
    take: Load,
    saving: i32,
    extra: u16,
    selected: bool,
}

impl Change {
    fn others(self, extra: &[Extra]) -> impl Iterator<Item = (Load, bool)> {
        let mut at = self.extra;
        std::iter::from_fn(move || {
            if at == 0 {
                return None;
            }
            let e = extra[usize::from(at) - 1];
            at = e.next;
            Some((e.load, self.selected ^ e.take))
        })
    }

    fn changes(self, extra: &[Extra]) -> impl Iterator<Item = (Load, bool)> {
        [(self.release, false), (self.take, true)]
            .into_iter()
            .chain(self.others(extra))
    }

    fn loads(self, take: bool, extra: &[Extra]) -> impl Iterator<Item = Load> {
        let first = if take { self.take } else { self.release };
        std::iter::once(first).chain(
            self.others(extra)
                .filter_map(move |(load, side)| (side == take).then_some(load)),
        )
    }

    fn flip(&mut self, slack: &mut [i32], extra: &[Extra]) {
        for (load, take) in self.others(extra) {
            let w = i32::from(load.weight);
            slack[usize::from(load.row)] += if take { -w } else { w };
        }
        slack[usize::from(self.release.row)] += i32::from(self.release.weight);
        slack[usize::from(self.take.row)] -= i32::from(self.take.weight);
        std::mem::swap(&mut self.take, &mut self.release);
        self.saving = -self.saving;
        self.selected = !self.selected;
    }

    fn relief(self) -> f64 {
        f64::from(self.release.weight) - f64::from(self.take.weight)
    }
}

fn read(p: &Problem, slack: &mut [i32], jobs: &mut [Change]) -> Option<Vec<Extra>> {
    let a = p.constraints();
    let b = p.row_bounds();
    let count = a.nnz().checked_sub(2 * jobs.len())?;
    let mut extra = Vec::with_capacity(count);

    for (i, room) in slack.iter_mut().enumerate() {
        let (lo, hi) = (b.lower()[i], b.upper()[i]);
        let (sign, rhs) = if lo == f64::NEG_INFINITY {
            (1., hi)
        } else if hi == f64::INFINITY {
            (-1., -lo)
        } else {
            return None;
        };
        if rhs.abs() > (JOBS * 255) as f64 || !rhs.is_finite() {
            return None;
        }
        // Each load is integral, even when changing row units puts
        // the capacity between two attainable values.
        *room = rhs.floor() as i32;
        let (cols, values) = a.row(i);
        for (&j, &v) in cols.iter().zip(values) {
            let job = &mut jobs[j as usize];
            let load = Load {
                row: i as u8,
                weight: v.abs() as u8,
            };
            let take = sign * v > 0.;
            let end = if take {
                &mut job.take
            } else {
                &mut job.release
            };
            if end.weight == 0 {
                *end = load;
            } else {
                if extra.len() == count {
                    return None;
                }
                extra.push(Extra {
                    load,
                    take,
                    next: job.extra,
                });
                job.extra = extra.len() as u16;
            }
        }
    }

    // All nonzeros beyond two per job must fit in the side vector.
    // Every job therefore has one primary load of each sign.
    for (job, &c) in jobs.iter_mut().zip(p.objective()) {
        if c.fract() != 0. || c.abs() > 65535. {
            return None;
        }
        job.saving = (-p.sense().sign() * c) as i32;
    }
    Some(extra)
}

// Price the sum of all capacities. A move changes the total load
// by the difference of the endpoint weights. Fix local overloads
// using only moves that strictly reduce their sum.
fn assign(
    p: &Problem,
    jobs: &mut [Change],
    slack: &mut [i32],
    stop: &impl Fn() -> bool,
) -> Option<()> {
    let costs;
    let c = if p.sense().sign() > 0. {
        p.objective()
    } else {
        costs = p.objective().iter().map(|v| -*v).collect::<Vec<_>>();
        &costs
    };
    let price = super::prices::line_search(
        p.var_bounds(),
        c,
        jobs.iter().enumerate().map(|(j, job)| (j, job.relief())),
        -f64::from(slack.iter().sum::<i32>()),
        &mut Vec::with_capacity(jobs.len()),
    )
    .unwrap_or(0.);

    for job in &mut *jobs {
        let relief = job.relief();
        let delta = f64::from(job.saving) + price * relief;
        if delta > 0. || (delta == 0. && relief > 0.) {
            job.flip(slack, &[]);
        }
    }

    for _ in 0..64 {
        if stop() {
            return None;
        }
        if slack.iter().all(|&s| s >= 0) {
            return Some(());
        }
        let mut best = None;
        for (j, mv) in jobs.iter().enumerate() {
            let from = slack[usize::from(mv.release.row)];
            if from >= 0 {
                continue;
            }
            let to = slack[usize::from(mv.take.row)];
            let freed = i32::from(mv.release.weight).min(-from);
            let extra = (i32::from(mv.take.weight) - to.max(0)).max(0);
            let key = (freed - extra, mv.saving, mv.release.weight);
            if key.0 > 0 && best.is_none_or(|(old, _)| key > old) {
                best = Some((key, j));
            }
        }
        jobs[best?.1].flip(slack, &[]);
    }
    None
}

#[derive(Clone, Copy)]
struct Item {
    job: u16,
    weight: u8,
}

struct Resource {
    start: usize,
    split: usize,
    end: usize,
    slack: u32,
    first: usize,
    last: usize,
}

// For any feasible subset of changes the signed load is at most s.
// When d > s, integer rounding gives a homogeneous inequality:
// sum charge(new load) <= sum credit(released load).
// For a signed coefficient a = q*d + r, 0 <= r < d, use
// q*(d-s) + max(r-s,0). For negative a, negate the result to
// get the credit. Scaling any such inequality by a nonnegative
// integer preserves it. To see the rounding, let k be minus the
// sum of the signed quotients in a feasible subset. Its remainders
// sum to at most k*d + s, so k >= 0. With at most k remainders
// above s, their excess is at most k*(d-s). With more than k,
// subtract at least (k+1)*s from the total for the same bound.
fn charge(w: u8, d: u32, s: u32) -> i64 {
    let w = u32::from(w);
    i64::from((w / d) * (d - s) + (w % d).saturating_sub(s))
}

fn credit(w: u8, d: u32, s: u32) -> i64 {
    let w = u32::from(w);
    i64::from((w / d) * (d - s) + (w % d).min(d - s))
}

fn prepare(
    p: &Problem,
    jobs: &[Change],
    slack: &[i32],
    stop: &impl Fn() -> bool,
) -> Option<(Vec<Item>, Vec<Resource>, Vec<u32>)> {
    let mut items = Vec::with_capacity(2 * jobs.len());
    let mut rows = Vec::with_capacity(slack.len());
    let mut count = 0;
    for (i, &s) in slack.iter().enumerate() {
        if stop() {
            return None;
        }
        let s = s as u32;
        let cols = p.constraints().row(i).0;
        let start = items.len();
        let mut largest = 0;
        for &j in cols {
            let end = jobs[j as usize].take;
            if usize::from(end.row) == i {
                items.push(Item {
                    job: j as u16,
                    weight: end.weight,
                });
                largest = largest.max(end.weight);
            }
        }
        let split = items.len();
        for &j in cols {
            let end = jobs[j as usize].release;
            if usize::from(end.row) == i {
                items.push(Item {
                    job: j as u16,
                    weight: end.weight,
                });
                largest = largest.max(end.weight);
            }
        }
        let end = items.len();
        // At zero slack every divisor gives the original weights.
        // Otherwise test consecutive divisors starting just above
        // the slack. Only the length of the interval is needed.
        let first = count;
        count += if s == 0 {
            1
        } else {
            u32::from(largest).saturating_sub(s).max(1) as usize
        };
        rows.push(Resource {
            start,
            split,
            end,
            slack: s,
            first,
            last: count,
        });
    }
    // Prefer a small total charge on other resources. A larger
    // released load has more influence on that estimate. The sum
    // of at most JOBS products of bytes fits in 29 bits.
    let mut weights = Vec::with_capacity(count);
    for row in &rows {
        if stop() {
            return None;
        }
        for k in 0..row.last - row.first {
            let d = row.slack + 1 + k as u32;
            let weight = items[row.split..row.end]
                .iter()
                .map(|v| u32::from(v.weight) * credit(v.weight, d, row.slack) as u32)
                .sum();
            weights.push(weight);
        }
    }
    Some((items, rows, weights))
}

// A job can save its current cost difference and the credit the
// previous pass gave to its released load. Choose a multiplier that
// charges at least this much on the destination. The divisor only
// affects the size of the next credits. All comparisons use integers.
// Each target is below 2^33 (the last credit plus a 16-bit charge
// times SCALE), so the rate is too. Each weight is a sum of at
// most 8192 products of bytes and is below 2^29. Their product
// fits i64, and the next credits are checked before reuse.
fn price(
    row: &Resource,
    items: &[Item],
    weights: &[u32],
    need: &[i64],
    next: &mut [i64],
) -> Option<()> {
    let mut best = i64::MAX;
    let mut choice = None;
    let mut critical = 0;
    let incoming = &items[row.start..row.split];
    'trial: for (k, &weight) in weights[row.first..row.last].iter().enumerate() {
        let d = row.slack + 1 + k as u32;
        let weight = i64::from(weight);
        let mut rate = 0;
        let first = critical;
        for k in 0..incoming.len() {
            let t = if k == 0 {
                first
            } else if k == first {
                0
            } else {
                k
            };
            let v = incoming[t];
            let cost = need[usize::from(v.job)];
            if cost <= 0 {
                continue;
            }
            let a = charge(v.weight, d, row.slack);
            if cost > rate * a {
                if a == 0 {
                    return None;
                }
                rate = (cost + a - 1) / a;
                critical = t;
                if rate * weight >= best {
                    continue 'trial;
                }
            }
        }
        let score = rate * weight;
        if score < best {
            best = score;
            choice = Some((rate, d));
            if rate == 0 {
                break;
            }
        }
    }
    let (rate, d) = choice?;
    for v in &items[row.split..row.end] {
        let amount = rate * credit(v.weight, d, row.slack);
        if amount > LIMIT {
            return None;
        }
        next[usize::from(v.job)] = amount;
    }
    Some(())
}

fn proves(p: &Problem, jobs: &[Change], slack: &[i32], stop: &impl Fn() -> bool) -> Option<()> {
    let (items, rows, weights) = prepare(p, jobs, slack, stop)?;
    let mut need = vec![0_i64; jobs.len()];
    let mut next = vec![0_i64; jobs.len()];
    let mut room = 16_000_000usize;
    for _ in 0..80 {
        for (v, job) in need.iter_mut().zip(jobs) {
            *v += i64::from(job.saving) * SCALE;
        }
        for r in &rows {
            if stop() {
                return None;
            }
            room = room.checked_sub((r.last - r.first) * (1 + r.split - r.start))?;
            price(r, &items, &weights, &need, &mut next)?;
        }
        // Summing the priced inequalities cancels the previous
        // credits up to their increases. A feasible improvement
        // would have to save at least one full unit of cost. The
        // offset cancels between any two binary points.
        let mut excess = 0;
        for ((&new, &target), job) in next.iter().zip(&need).zip(jobs) {
            excess += (new - target + i64::from(job.saving) * SCALE).max(0);
            if excess >= SCALE {
                break;
            }
        }
        if excess < SCALE {
            return Some(());
        }
        std::mem::swap(&mut need, &mut next);
    }
    None
}

pub(super) fn solve(p: &Problem, ids: &[usize], stop: impl Fn() -> bool) -> Option<Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();
    if ids.len() != n
        || !(2..=JOBS).contains(&n)
        || !(2..=RESOURCES).contains(&m)
        || !(2 * n..=4 * n).contains(&p.constraints().nnz())
        || p.quadratic().is_some()
        || !p.cones().is_empty()
        || stop()
        || p.var_bounds().lower().iter().any(|&v| v != 0.)
        || p.var_bounds().upper().iter().any(|&v| v != 1.)
        // Reject unscaled coefficients before allocating either table.
        || p.constraints().values().iter().any(|v| !(1. ..=255.).contains(&v.abs()) || v.fract() != 0.)
    {
        return None;
    }
    let mut room = [0; RESOURCES];
    let slack = &mut room[..m];
    let mut small = [Change::default(); choices::SIZE];
    let mut large;
    let jobs = if n <= small.len() {
        &mut small[..n]
    } else {
        large = vec![Change::default(); n];
        &mut large[..]
    };
    let extra = read(p, slack, jobs)?;
    if !extra.is_empty()
        || n <= choices::SIZE
        || assign(p, jobs, slack, &stop)
            .and_then(|()| proves(p, jobs, slack, &stop))
            .is_none()
    {
        choices::solve(jobs, slack, &extra, &stop)?;
    }
    candidate(
        p,
        jobs.iter().map(|v| f64::from(v.selected)).collect(),
        ids,
        0.,
    )
}
