//! Single-machine relaxation for disjunctive job starts. Binary complements
//! force one direction of every separation. Dropping the inactive side
//! leaves a permutation problem with release dates and nondecreasing costs.

pub(super) mod batches;
mod exchange;

use super::{Incumbent, Problem, candidate, units::quotient};
use crate::Sense;

const MAX: usize = 24;

// Keep all arithmetic exact, including the two optional objective totals.
// At most MAX jobs, each finishing by (MAX + 1) * LIMIT.
const LIMIT: f64 = 1_000_000.;

fn small(v: f64) -> Option<i64> {
    (v.abs() <= LIMIT && v.fract() == 0.).then_some(v as i64)
}

// A total for two jobs also has three terms. Only a
// separation has both clock signs alongside a large switch.
fn switch_term(coeff: &[f64]) -> Option<usize> {
    if coeff.len() != 3 || !coeff.contains(&1.) || !coeff.contains(&-1.) {
        return None;
    }

    coeff.iter().position(|v| v.abs() > 1.)
}

struct Job {
    start: usize,
    late: usize,
    release: i64,
    due: i64,
    duration: i64,
}

impl Job {
    fn place(&self, time: i64) -> (i64, i64) {
        let start = time.max(self.release);
        (start + self.duration, start + (start - self.due).max(0))
    }
}

#[derive(Clone, Copy)]
struct Switch {
    column: u16,
    // Value which permits the reverse order.
    relaxed: bool,
}

// If clock i is recorded as start_i + a_i, its lag to j must be
// w_ij = p_i + a_j - a_i. Store only the outgoing and incoming sums
// and the sum of squares. This avoids keeping an extra matrix of lags
// or scanning the switch rows a third time.
#[derive(Default)]
struct Lags {
    out: [i64; MAX],
    incoming: [i64; MAX],
    squares: i64,
}

impl Lags {
    fn add(&mut self, i: usize, j: usize, w: i64) {
        self.out[i] += w;
        self.incoming[j] += w;
        self.squares += w * w;
    }

    fn recover(&self, jobs: &mut [Job]) -> Option<i64> {
        let n = jobs.len() as i64;
        let sum: i64 = self.out[..jobs.len()].iter().sum();
        let total = sum / (n - 1);

        if total * (n - 1) != sum || total < n || total > n * LIMIT as i64 {
            return None;
        }

        let mut residual = self.squares;
        let mut reference = None;
        let mut offset = 0;
        let mut first = 0;

        for (i, job) in jobs.iter_mut().enumerate() {
            let (r, c) = (self.out[i], self.incoming[i]);
            // r+c = (n-2) p_i + sum(p). For two jobs only the sum
            // matters. Keep the original lengths when possible.
            let p = if n == 2 {
                if self.out[..2]
                    .iter()
                    .all(|&x| (1..=LIMIT as i64).contains(&x))
                {
                    r
                } else {
                    (total + i as i64) / 2
                }
            } else {
                (r + c - total) / (n - 2)
            };

            if p < 1 || p > LIMIT as i64 || (n - 2) * p + total != r + c {
                return None;
            }
            // (n-1) p_i - r = n a_i - sum(a). Pin the first
            // origin temporarily and require integral differences.
            let phase = (n - 1) * p - r;
            let difference = phase - *reference.get_or_insert(phase);

            if difference % n != 0 {
                return None;
            }
            let a = difference / n;
            job.duration = p;
            job.release -= a;
            job.due -= a;
            first = first.min(job.release);
            offset += a;
            residual -= p * r + a * (c - r);
        }

        // The fit has the same row and column sums as w. Its dot
        // product with w equals its own squared norm, leaving exactly
        // sum((w_ij - p_i - a_j + a_i)^2). With <= 24 jobs and
        // |w| <= 2e6, all intermediate magnitudes are below 2e16.
        if residual != 0 {
            return None;
        }

        for job in jobs {
            job.release -= first;
            job.due -= first;

            if job.release > LIMIT as i64 || job.due.abs() > LIMIT as i64 {
                return None;
            }
        }

        Some(offset + n * first)
    }
}

struct Model {
    jobs: Vec<Job>,
    // switch[i*n+j] controls the requirement that i precede j.
    switch: Vec<Option<Switch>>,
    totals: Vec<(usize, usize, i64)>,
    offset: i64,
}

impl Model {
    fn read(p: &Problem, integers: &[usize]) -> Option<Self> {
        let cols = p.num_vars();
        let rows = p.row_bounds();
        let vars = p.var_bounds();

        if p.sense() != Sense::Minimize
            || cols > MAX * (MAX + 1) + 2
            || p.num_rows() > 2 * MAX * MAX + 2
            || integers.is_empty()
        {
            return None;
        }

        let mut binary = vec![false; cols];

        for &j in integers {
            binary[j] = vars.lower()[j] == 0. && vars.upper()[j] == 1.;
        }

        let mut jobs = Vec::new();

        let mut mate = vec![None; cols];
        let mut edges = 0;
        let mut totals = Vec::new();

        for i in 0..p.num_rows() {
            let (js, vs) = p.constraints().row(i);
            let (lo, hi) = (rows.lower()[i], rows.upper()[i]);
            let (sign, rhs) = if hi.is_finite() { (1., hi) } else { (-1., -lo) };

            match (js, vs) {
                ([a, b], [s, t])
                    if lo == hi
                        && s.abs() == 1.
                        && t.abs() == 1.
                        && ((*s == *t && lo == *s) || (*s == -*t && lo == 0.))
                        && binary[*a as usize]
                        && binary[*b as usize] =>
                {
                    // x+y=1 and x=y are the two possible encodings
                    // after either ordering bit has been reversed.
                    let (a, b) = (*a as usize, *b as usize);

                    for (j, k) in [(a, b), (b, a)] {
                        let pair = (k as u16, *s != *t);

                        if mate[j].replace(pair).is_some_and(|old| old != pair) {
                            return None;
                        }
                    }
                }
                ([a, b], [s, t]) if s.abs() == 1. && *s == -*t => {
                    let (a, b) = (*a as usize, *b as usize);
                    let (start, late) = if *s == sign { (a, b) } else { (b, a) };
                    let release = small(vars.lower()[start])?;

                    if vars.lower()[late] != 0. || jobs.len() == MAX {
                        return None;
                    }
                    jobs.push(Job {
                        start,
                        late,
                        release,
                        due: small(rhs)?,
                        duration: 0,
                    });
                }
                _ if switch_term(vs).is_some() => {
                    edges += usize::from(lo.is_finite()) + usize::from(hi.is_finite());
                }
                _ if totals.len() < 2 => {
                    // Normalize sum(x) - price * total <= rhs. The price
                    // and total can both change sign with the choice of
                    // units. The row multiplier must stay positive.
                    let k = js.iter().position(|&j| p.objective()[j as usize] != 0.)?;
                    let j = js[k] as usize;
                    let unit = quotient(-sign * vs[k], p.objective()[j])?;

                    if unit <= 0.
                        || vs
                            .iter()
                            .enumerate()
                            .any(|(l, &v)| l != k && v != sign * unit)
                    {
                        return None;
                    }
                    totals.push((i, j, small(quotient(rhs, unit)?)?));
                }
                _ => return None,
            }
        }

        let n = jobs.len();

        if n < 2 || edges != n * (n - 1) {
            return None;
        }

        let mut used = vec![false; cols];

        let mut index = vec![None; cols];
        let mut cost = p.objective().to_vec();
        let mut offset = small(p.offset())?;

        // Each total contributes at least the sum of its unpriced
        // members less the normalized right hand side.
        for &(i, j, rhs) in &totals {
            if std::mem::replace(&mut used[j], true) {
                return None;
            }
            for &k in p.constraints().row(i).0 {
                let k = k as usize;

                if k != j {
                    if p.objective()[k] != 0. {
                        return None;
                    }
                    cost[k] += 1.;
                }
            }

            offset -= rhs;
        }

        for (i, job) in jobs.iter().enumerate() {
            for j in [job.start, job.late] {
                if std::mem::replace(&mut used[j], true) || cost[j] != 1. {
                    return None;
                }
            }
            index[job.start] = Some(i as u8);
        }

        let mut switch = vec![None; n * n];
        let mut lags = Lags::default();

        // Read switch rows again only after all job indices are
        // known. Write each direction straight into its final slot.
        for r in 0..p.num_rows() {
            let (js, vs) = p.constraints().row(r);

            let Some(k) = switch_term(vs) else {
                continue;
            };
            let z = js[k] as usize;

            if !binary[z] || cost[z] != 0. {
                return None;
            }

            let job = |v| {
                let col = js[vs.iter().position(|&x| x == v)?] as usize;
                index[col].map(usize::from)
            };
            let (a, b) = (job(1.)?, job(-1.)?);
            let m = small(vs[k])?;

            // Opposite sides of a range may control both directions.
            // In upper form a positive switch relaxes at zero.
            for (i, j, big, rhs) in [(a, b, m, rows.upper()[r]), (b, a, -m, -rows.lower()[r])] {
                if !rhs.is_finite() {
                    continue;
                }

                if i == j || switch[i * n + j].is_some() {
                    return None;
                }
                lags.add(i, j, big.max(0) - small(rhs)?);
                switch[i * n + j] = Some(Switch {
                    column: z as u16,
                    relaxed: big < 0,
                });
            }
        }

        for i in 0..n {
            for j in 0..i {
                let a = switch[i * n + j]?;
                let b = switch[j * n + i]?;
                // Exactly one direction must be active. A shared
                // switch takes opposite values. Separate switches
                // need a matching equality or complement relation.
                let col = a.column as usize;

                if std::mem::replace(&mut used[col], true) {
                    return None;
                }
                if a.column == b.column {
                    if a.relaxed == b.relaxed || mate[col].is_some() {
                        return None;
                    }
                } else if std::mem::replace(&mut used[b.column as usize], true)
                    || mate[col] != Some((b.column, a.relaxed != b.relaxed))
                {
                    return None;
                }
            }
        }
        if used.contains(&false) {
            return None;
        }

        offset += lags.recover(&mut jobs)?;
        Some(Self {
            jobs,
            switch,
            totals,
            offset,
        })
    }

    fn cost(&self, order: &[usize]) -> i64 {
        let mut time = 0;
        let mut cost = 0;

        for &j in order {
            let (finish, extra) = self.jobs[j].place(time);
            cost += extra;
            time = finish;
        }
        cost
    }

    fn seed(&self) -> Vec<usize> {
        let mut priority: Vec<_> = (0..self.jobs.len()).collect();
        priority.sort_unstable_by_key(|&j| (self.jobs[j].duration, j));
        let mut order = Vec::with_capacity(priority.len());

        for j in priority {
            let mut best = (i64::MAX, 0);

            for i in 0..=order.len() {
                order.insert(i, j);
                best = best.min((self.cost(&order), i));
                order.remove(i);
            }
            order.insert(best.1, j);
        }
        order
    }

    fn point(&self, p: &Problem, ids: &[usize], order: &[usize]) -> Option<Incumbent> {
        let mut x = vec![0.; p.num_vars()];
        let mut time = 0;

        for (k, &i) in order.iter().enumerate() {
            let job = &self.jobs[i];
            let start = time.max(job.release);
            x[job.start] = p.var_bounds().lower()[job.start] + (start - job.release) as f64;
            x[job.late] = (start - job.due).max(0) as f64;

            for &j in &order[..k] {
                let after = self.switch[i * order.len() + j]?;
                let before = self.switch[j * order.len() + i]?;
                x[after.column as usize] = f64::from(after.relaxed);
                x[before.column as usize] = f64::from(!before.relaxed);
            }

            time = start + job.duration;
        }

        for &(i, j, rhs) in &self.totals {
            let due = p
                .constraints()
                .row(i)
                .0
                .iter()
                .map(|&k| x[k as usize])
                .sum::<f64>()
                - rhs as f64;
            x[j] = quotient(due, p.objective()[j])?;
        }

        candidate(p, x, ids, 0.)
    }

    // If even the last release in a prefix plus every duration
    // fits before the next release, the prefix may be run first.
    // Moving its jobs ahead in their original order can only advance
    // their starts. Later jobs can still start at their original times.
    fn windows(&self) -> [usize; MAX] {
        let n = self.jobs.len();
        let mut jobs: [usize; MAX] = std::array::from_fn(|i| i);
        jobs[..n].sort_unstable_by_key(|&j| self.jobs[j].release);
        let mut window = [0; MAX];
        let mut number = 0;
        let mut finish = 0;
        let mut span = 0;

        for &j in &jobs[..n] {
            let job = &self.jobs[j];

            if span > 0 && job.release >= finish {
                number += 1;
                span = 0;
            }
            window[j] = number;
            span += job.duration;
            finish = job.release + span;
        }
        window
    }

    // The kth start cannot precede the sum of the k-1 shortest jobs
    // after the earliest release. Matching these sorted lower bounds
    // with sorted due dates minimizes total tardiness by pair exchange.
    fn bound(&self, time: i64, remaining: &[usize]) -> i64 {
        let mut shortest = [(0, 0); MAX];
        let mut dates = [0; MAX];
        let mut release = i64::MAX;

        for (k, &j) in remaining.iter().enumerate() {
            let job = &self.jobs[j];
            shortest[k] = (job.duration, job.due);
            dates[k] = job.due;
            release = release.min(job.release);
        }
        let n = remaining.len();
        shortest[..n].sort_unstable();
        dates[..n].sort_unstable();

        // Each job costs max(t, 2t-due). Keep the line active in
        // shortest-job order, giving that job weight one or two.
        // This underestimates the cost in ANY order. The cheapest
        // order for those lines sorts duration / weight, by exchange.
        //
        // A weight-two job of length p passes earlier weight-one
        // jobs of length q with 2q>p, saving exactly 2q-p each.
        // Lengths only grow, so remove expired entries once.
        let mut light = [0; MAX];
        let (mut front, mut end, mut load) = (0, 0, 0);
        let mut ranked = 0;
        let mut priced = 0;
        let mut t = time.max(release);

        for (k, &(p, due)) in shortest[..n].iter().enumerate() {
            ranked += t + (t - dates[k]).max(0);
            priced += t;

            if t > due {
                while front < end && light[front] <= p {
                    load -= light[front];
                    front += 1;
                }
                let savings = load - (end - front) as i64 * p;
                priced += t - due - savings;
            } else {
                light[end] = 2 * p;
                end += 1;
                load += 2 * p;
            }
            t += p;
        }
        ranked.max(priced)
    }
}

// The largest finish is (MAX+1)*LIMIT. Each job costs at most
// twice that plus LIMIT, so the entire prefix fits in u32.
#[derive(Clone, Copy, Default)]
struct Prefix {
    jobs: u32,
    finish: u32,
    cost: u32,
}

struct Search<'a> {
    model: &'a Model,
    best: &'a mut [usize],
    cost: i64,
    visits: usize,
    history: [Prefix; 256],
}

impl Search<'_> {
    // Every prefix is scheduled as early as possible. Delaying a job
    // cannot improve its cost or permit any successor to start sooner.
    fn visit(
        &mut self,
        order: &mut [usize],
        used: u32,
        time: i64,
        cost: i64,
        stop: &impl Fn() -> bool,
    ) -> bool {
        if self.visits == 65_536 || (self.visits.is_multiple_of(64) && stop()) {
            return false;
        }
        self.visits += 1;

        if cost >= self.cost {
            return true;
        }

        let k = used.count_ones() as usize;

        if k == order.len() {
            self.best.copy_from_slice(order);
            self.cost = cost;
            return true;
        }

        if used != 0 {
            // An earlier, cheaper prefix with exactly the same jobs
            // can follow any remaining order. Check the full mask:
            // collisions can only discard a pruning opportunity.
            let index = (used.wrapping_mul(0x9e37_79b9) >> 24) as usize;
            let prior = &mut self.history[index];

            if prior.jobs == used
                && i64::from(prior.finish) <= time
                && i64::from(prior.cost) <= cost
            {
                return true;
            }

            *prior = Prefix {
                jobs: used,
                finish: time as u32,
                cost: cost as u32,
            };
        }

        if cost + self.model.bound(time, &order[k..]) >= self.cost {
            return true;
        }
        let choices = self.model.choices(order, k, time);

        for i in k..order.len() {
            if choices & (1 << order[i]) == 0 {
                continue;
            }
            order.swap(k, i);
            let (finish, extra) = self.model.jobs[order[k]].place(time);
            let next = used | (1 << order[k]);
            let done = self.visit(order, next, finish, cost + extra, stop);
            order.swap(k, i);

            if !done {
                return false;
            }
        }
        true
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
    found: impl FnOnce(),
) -> Option<(Incumbent, Option<f64>)> {
    let model = Model::read(p, ids)?;
    let order = model.seed();
    let seed = model.point(p, ids, &order)?;

    found();

    let windows = model.windows();
    let mut best = [0; MAX];
    let best = &mut best[..order.len()];
    best.copy_from_slice(&order);
    best.sort_by_key(|&j| windows[j]);

    let mut lower = 0;
    let mut visits = 0;
    let mut interrupted = false;
    let mut scratch = [0; MAX];

    for block in best.chunk_by_mut(|a, b| windows[*a] == windows[*b]) {
        let sequence = &mut scratch[..block.len()];
        sequence.copy_from_slice(block);
        let mut search = Search {
            model: &model,
            best: block,
            cost: model.cost(sequence),
            visits,
            history: [Prefix::default(); 256],
        };

        // Share the original work budget. An interrupted or unvisited
        // block contributes only its independent lower bound.
        if !interrupted && search.visit(sequence, 0, 0, 0, &stop) {
            lower += search.cost;
        } else {
            interrupted = true;
            lower += model.bound(0, sequence);
        }
        visits = search.visits;
    }

    let point = if best == order.as_slice() {
        seed
    } else {
        model.point(p, ids, best).unwrap_or(seed)
    };
    Some((point, Some((model.offset + lower) as f64)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn instance(data: &[(i64, i64, i64)], big: f64, broken: bool) -> (Problem, Vec<usize>) {
        let n = data.len();
        let cols = n * (n + 1);
        let mut lo = vec![0.; cols];

        let mut hi = vec![1.; cols];

        let mut cost = vec![0.; cols];
        let mut lower = Vec::new();
        let mut upper = Vec::new();
        let mut entries = Vec::new();
        let mut push = |l, u, row: &[(usize, f64)]| {
            entries.extend(row.iter().map(|&(j, v)| (lower.len(), j, v)));
            lower.push(l);
            upper.push(u);
        };

        let mut next = 2 * n;

        for (i, &(release, due, duration)) in data.iter().enumerate() {
            lo[i] = release as f64;

            for j in [i, i + n] {
                cost[j] = 1.;
                hi[j] = f64::INFINITY;
            }
            push(f64::NEG_INFINITY, due as f64, &[(i, 1.), (n + i, -1.)]);

            for (j, &(_, _, other)) in data[..i].iter().enumerate() {
                push(1., 1., &[(next, 1.), (next + 1, 1.)]);
                push(
                    duration as f64,
                    f64::INFINITY,
                    &[(i, -1.), (j, 1.), (next, big)],
                );
                let z = if broken { next } else { next + 1 };
                push(other as f64, f64::INFINITY, &[(i, 1.), (j, -1.), (z, big)]);

                next += 2;
            }
        }

        let a = Csr::from_triplets(lower.len(), cols, entries).unwrap();
        let p = Problem::minimize(
            cost,
            a,
            Bounds::new(lower, upper).unwrap(),
            Bounds::new(lo, hi).unwrap(),
        )
        .unwrap()
        .with_offset(-7.)
        .unwrap();
        (p, (2 * n..cols).rev().collect())
    }

    // Bill the starts in an independent signed unit and leave
    // lateness directly priced. The total is free on both sides.
    fn bill(p: &Problem, n: usize, unit: f64, scale: f64) -> Problem {
        let mut a = Vec::new();
        let m = p.num_rows();
        let total = p.num_vars();

        for i in 0..m {
            let (cols, vs) = p.constraints().row(i);
            a.extend(cols.iter().zip(vs).map(|(&j, &v)| (i, j as usize, v)));
        }

        let mut cost = p.objective().to_vec();
        cost[..n].fill(0.);
        cost.push(unit);
        a.extend((0..n).map(|j| (m, j, scale)));
        a.push((m, total, -scale * unit));

        let extra = 11.;
        let extend = |v: &[f64], x: f64| [v, &[x]].concat();
        let vars = p.var_bounds();
        let rows = p.row_bounds();
        let lo = if scale < 0. {
            extra * scale
        } else {
            f64::NEG_INFINITY
        };
        let hi = if scale > 0. {
            extra * scale
        } else {
            f64::INFINITY
        };
        Problem::minimize(
            cost,
            Csr::from_triplets(m + 1, total + 1, a).unwrap(),
            Bounds::new(extend(rows.lower(), lo), extend(rows.upper(), hi)).unwrap(),
            Bounds::new(
                extend(vars.lower(), f64::NEG_INFINITY),
                extend(vars.upper(), f64::INFINITY),
            )
            .unwrap(),
        )
        .unwrap()
        .with_offset(p.offset() + extra)
        .unwrap()
    }

    #[test]
    fn signed_total_prices_preserve_the_permutation_bound() {
        let data = [
            (0, 1, 2),
            (3, 5, 4),
            (1, 4, 2),
            (2, 0, 6),
            (5, 4, 3),
            (7, 2, 4),
        ];

        for n in 2..=data.len() {
            let (p, ids) = instance(&data[..n], 500., false);
            let mut order: Vec<_> = (0..n).collect();
            let best = enumerate(&data[..n], &mut order, 0) as f64;

            for unit in [-4., -1., 0.25, 1., 2.] {
                for scale in [-3., 1., 7.] {
                    let q = bill(&p, n, unit, scale);
                    let (point, bound) = trial(&q, &ids, || false, || {}).unwrap();
                    assert_eq!(
                        (point.objective, bound, point.violation),
                        (best, Some(best), 0.)
                    );
                }
            }
        }
    }

    #[test]
    fn a_rounded_bill_cannot_certify_a_schedule() {
        let (p, ids) = instance(&[(0, 1, 2), (3, 5, 4), (1, 4, 2)], 500., false);
        // The rounded product divided by the unit appears to
        // restore the row scale, but the ratio is not exact.
        let unit = 1.0_f64.next_up();
        assert_eq!((3. * unit) / unit, 3.);
        let q = bill(&p, 3, unit, 3.);
        assert!(Model::read(&q, &ids).is_none());
        // The start sum on the proposed order is six. The
        // private total needs a nonrepresentable price division.
        let q = bill(&p, 3, 3., 1.);
        let model = Model::read(&q, &ids).unwrap();
        assert!(model.point(&q, &ids, &[0, 2, 1]).is_none());
    }

    #[test]
    fn only_verified_schedules_supply_incumbents() {
        let data = [(0, 1, 2), (3, 5, 4), (1, 4, 2)];
        let (p, ids) = instance(&data, 100., false);
        let model = Model::read(&p, &ids).unwrap();
        let order = model.seed();
        assert_eq!(model.bound(0, &order), 6);
        let point = model.point(&p, &ids, &order).unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, -1.);
        assert!(Model::read(&p, &ids[1..]).is_none());

        let (p, ids) = instance(&data, 100., true);
        assert!(Model::read(&p, &ids).is_none());

        // A too-small M can cut off the relaxed optimum.
        let (p, ids) = instance(&data, 2., false);
        assert!(trial(&p, &ids, || false, || {}).is_none());
    }

    fn enumerate(data: &[(i64, i64, i64)], order: &mut [usize], k: usize) -> i64 {
        if k == order.len() {
            let mut time = 0;
            let mut value = -7;

            for &j in order.iter() {
                let (release, due, duration) = data[j];
                time = time.max(release);
                value += time + (time - due).max(0);
                time += duration;
            }
            return value;
        }

        let mut best = i64::MAX;

        for i in k..order.len() {
            order.swap(k, i);
            best = best.min(enumerate(data, order, k + 1));
            order.swap(k, i);
        }
        best
    }

    fn translated(p: &Problem, origins: &[i64]) -> Problem {
        let mut lower = p.var_bounds().lower().to_vec();
        let mut lo = p.row_bounds().lower().to_vec();
        let mut hi = p.row_bounds().upper().to_vec();

        for (x, &a) in lower.iter_mut().zip(origins) {
            *x += a as f64;
        }

        for r in 0..p.num_rows() {
            let (cols, vs) = p.constraints().row(r);
            let d = cols
                .iter()
                .zip(vs)
                .map(|(&j, &v)| v * origins.get(j as usize).copied().unwrap_or(0) as f64)
                .sum::<f64>();
            lo[r] += d;
            hi[r] += d;
        }
        let mut q = p
            .clone()
            .with_offset(p.offset() - origins.iter().sum::<i64>() as f64)
            .unwrap();
        q.set_var_bounds(Bounds::new(lower, p.var_bounds().upper().to_vec()).unwrap())
            .unwrap();
        q.set_row_bounds(Bounds::new(lo, hi).unwrap()).unwrap();
        q
    }

    #[test]
    fn independent_start_origins_preserve_the_optimum() {
        let mut draw = super::super::random_index(713906);

        for size in 2..=7 {
            for _ in 0..24 {
                let jobs: Vec<_> = (0..size)
                    .map(|_| (draw(15) as i64, draw(29) as i64 - 3, 1 + draw(10) as i64))
                    .collect();
                let (p, ids) = instance(&jobs, 500., false);
                let mut order: Vec<_> = (0..size).collect();
                let best = enumerate(&jobs, &mut order, 0) as f64;
                let origin: Vec<_> = jobs.iter().map(|_| draw(45) as i64 - 22).collect();
                let q = translated(&p, &origin);
                let (point, bound) = trial(&q, &ids, || false, || {}).unwrap();
                assert_eq!(bound, Some(best));
                assert_eq!(point.violation, 0.);
                assert_eq!(point.objective, best);
            }
        }
    }

    #[test]
    fn signed_lags_must_form_one_consistent_clock_per_job() {
        let mut draw = super::super::random_index(75313);

        for n in 2..=MAX {
            let mut lags = Lags::default();
            let origins: Vec<_> = (0..n).map(|_| draw(500_001) as i64 - 250_000).collect();
            let duration: Vec<_> = (0..n).map(|_| draw(499_999) as i64 + 1).collect();
            let mut jobs: Vec<_> = origins
                .iter()
                .enumerate()
                .map(|(i, &a)| Job {
                    start: i,
                    late: n + i,
                    release: a,
                    due: a + 1,
                    duration: 0,
                })
                .collect();

            for i in 0..n {
                for j in 0..n {
                    if i != j {
                        lags.add(i, j, duration[i] + origins[j] - origins[i]);
                    }
                }
            }
            let cost = lags.recover(&mut jobs).unwrap();
            let recovered: Vec<_> = jobs
                .iter()
                .zip(&origins)
                .map(|(job, &a)| a - job.release)
                .collect();
            assert_eq!(cost, recovered.iter().sum::<i64>());

            for i in 0..n {
                for j in 0..n {
                    if i != j {
                        assert_eq!(
                            jobs[i].duration + recovered[j] - recovered[i],
                            duration[i] + origins[j] - origins[i]
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn equal_row_and_column_sums_can_hide_inconsistent_lags() {
        let (mut p, ids) = instance(&[(0, 2, 7); 3], 100., false);
        // Add one around a cycle and subtract one on its reverse.
        // Every total and every two-job round trip is unchanged.
        let mut lo = p.row_bounds().lower().to_vec();

        for (r, side) in lo.iter_mut().enumerate() {
            let (cols, vs) = p.constraints().row(r);

            if let ([a, b, _], [s, _, _]) = (cols, vs) {
                let forward = (*a + 1) % 3 == *b;
                *side += if forward { *s } else { -*s };
            }
        }
        p.set_row_bounds(Bounds::new(lo, p.row_bounds().upper().to_vec()).unwrap())
            .unwrap();
        assert!(Model::read(&p, &ids).is_none());
    }

    #[test]
    fn both_cost_bounds_hold_under_every_permutation_after_a_fixed_start() {
        let mut stronger = 0;

        for seed in 0..48 {
            let jobs: Vec<_> = (0..6)
                .map(|i| {
                    let p = 1 + (seed * 13 + i * 5 + seed * i) % 11;
                    ((seed + i * i) % 8, 24 - 3 * p + i, p)
                })
                .collect();
            let (p, ids) = instance(&jobs, 200., false);
            let model = Model::read(&p, &ids).unwrap();
            let mut order = [0, 1, 2, 3, 4, 5];

            for time in [0, 2, 9, 24] {
                let bound = model.bound(time, &order);
                let delayed: Vec<_> = jobs.iter().map(|&(r, d, p)| (r.max(time), d, p)).collect();
                let optimum = enumerate(&delayed, &mut order, 0) + 7;
                assert!(bound <= optimum, "{seed} {time} {bound} {optimum}");

                let mut lengths = jobs.iter().map(|j| j.2).collect::<Vec<_>>();
                let mut dues = jobs.iter().map(|j| j.1).collect::<Vec<_>>();
                lengths.sort_unstable();
                dues.sort_unstable();
                let mut start = delayed.iter().map(|j| j.0).min().unwrap();
                let mut ranked = 0;

                for (p, d) in lengths.into_iter().zip(dues) {
                    ranked += start + (start - d).max(0);
                    start += p;
                }
                assert!(bound >= ranked);
                stronger += usize::from(bound > ranked);
                order.rotate_left(1);
            }
        }
        assert!(stronger > 0);
    }

    #[test]
    fn some_retained_first_job_starts_an_optimal_permutation() {
        let mut state = 731913u64;
        let mut draw = |limit| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            ((state >> 32) as i64) % limit
        };

        let mut eliminated = 0;

        for seed in 0..192 {
            let time = draw(17);
            let jobs: Vec<_> = (0..6)
                .map(|_| {
                    let p = draw(17) + 1;
                    let release = draw(1 + seed % 32).max(time);
                    let due = if seed % 2 == 0 {
                        60 - 3 * p
                    } else {
                        draw(80) - 15
                    };
                    (release, due, p)
                })
                .collect();
            let (p, ids) = instance(&jobs, 500., false);
            let model = Model::read(&p, &ids).unwrap();
            let mut order = [0, 1, 2, 3, 4, 5];
            let choices = model.choices(&order, 0, time);
            let optimum = enumerate(&jobs, &mut order, 0);
            let mut best = i64::MAX;

            for i in 0..order.len() {
                if choices & (1 << i) == 0 {
                    eliminated += 1;
                    continue;
                }
                order.swap(0, i);
                best = best.min(enumerate(&jobs, &mut order, 1));
                order.swap(0, i);
            }
            assert_eq!(best, optimum, "{seed} {jobs:?}");
        }
        assert!(eliminated > 0);
    }

    #[test]
    fn equal_adjacent_costs_keep_the_shorter_first_optimum() {
        // Orders [0,1,2] and [1,0,2] both cost 9 before the offset.
        // A shorter-first tie at the root and an index tie on the
        // next pair would exclude both optimal continuations.
        let data = [(0, 0, 3), (0, 2, 2), (0, 8, 2)];
        let (p, ids) = instance(&data, 100., false);
        let model = Model::read(&p, &ids).unwrap();
        assert_ne!(model.choices(&[1, 0, 2], 1, 2) & 1, 0);
        let (point, bound) = trial(&p, &ids, || false, || {}).unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, 2.);
        assert_eq!(bound, Some(2.));
    }

    #[test]
    fn release_gaps_preserve_cost_and_unvisited_bounds() {
        for delay in [0, 5, 11, 12, 60] {
            let data = [
                (delay, 7, 5),
                (0, 0, 2),
                (delay + 1, 19, 3),
                (3, 3, 2),
                (2, 8, 4),
                (delay + 45, 10, 1),
            ];
            let (p, ids) = instance(&data, 1000., false);
            let model = Model::read(&p, &ids).unwrap();
            let windows = model.windows();
            assert!(windows[5] > windows[0]);

            if delay >= 11 {
                assert!(windows[0] > windows[3]);
            }

            let expected = enumerate(&data, &mut [0, 1, 2, 3, 4, 5], 0) as f64;

            for limit in 0..=4 {
                let passes = std::cell::Cell::new(0);
                let stop = || {
                    passes.set(passes.get() + 1);
                    passes.get() > limit
                };
                let (point, bound) = trial(&p, &ids, stop, || {}).unwrap();
                assert_eq!(point.violation, 0.);
                assert!(bound.unwrap() <= expected && expected <= point.objective);

                if limit == 4 {
                    assert_eq!(point.objective, expected);
                    assert_eq!(bound, Some(expected));
                }
            }
        }
    }

    #[test]
    fn one_bit_can_control_a_pair_of_sides_or_rows() {
        // Start 0 after start 1 plus 3 when x=0, and before
        // start 1 minus 5 when x=1.
        for merged in [true, false] {
            for broken in [true, false] {
                let mut entries = vec![
                    (0, 0, 1.),
                    (0, 2, -1.),
                    (1, 1, 1.),
                    (1, 3, -1.),
                    (2, 0, 1.),
                    (2, 1, -1.),
                    (2, 4, 50.),
                ];

                let mut lo = vec![f64::NEG_INFINITY, f64::NEG_INFINITY, 3.];
                let mut hi = vec![2., 20., f64::INFINITY];

                if merged {
                    // Only the round trip is invariant under translation.
                    // A zero-length round trip admits no positive split.
                    hi[2] = if broken { 53. } else { 45. };
                } else {
                    entries.extend([
                        (3, 0, -1.),
                        (3, 1, 1.),
                        (3, 4, if broken { 50. } else { -50. }),
                    ]);
                    lo.push(if broken { 5. } else { -45. });
                    hi.push(f64::INFINITY);
                }

                let p = Problem::minimize(
                    vec![1., 1., 1., 1., 0.],
                    Csr::from_triplets(lo.len(), 5, entries).unwrap(),
                    Bounds::new(lo, hi).unwrap(),
                    Bounds::new(
                        vec![0.; 5],
                        vec![
                            f64::INFINITY,
                            f64::INFINITY,
                            f64::INFINITY,
                            f64::INFINITY,
                            1.,
                        ],
                    )
                    .unwrap(),
                )
                .unwrap();

                if broken {
                    assert!(Model::read(&p, &[4]).is_none());
                } else {
                    let (point, bound) = trial(&p, &[4], || false, || {}).unwrap();
                    assert_eq!(point.violation, 0.);
                    assert_eq!(point.objective, 4.);
                    assert_eq!(bound, Some(4.));
                }
            }
        }
    }

    #[test]
    fn reversed_order_bits_must_still_force_exactly_one_direction() {
        let data = [(0, -1, 2), (4, 5, 4), (1, 3, 2)];
        let (p, ids) = instance(&data, 100., false);
        let expected = enumerate(&data, &mut [0, 1, 2], 0) as f64;

        for mask in 0..1 << ids.len() {
            let mut rows = Vec::new();
            let mut lo = p.row_bounds().lower().to_vec();
            let mut hi = p.row_bounds().upper().to_vec();

            for i in 0..p.num_rows() {
                let (columns, vs) = p.constraints().row(i);
                let reverse = (i + mask) % 3 != 0;

                for (&j, &v) in columns.iter().zip(vs) {
                    let j = j as usize;
                    let flip = j >= 6 && mask & (1 << (j - 6)) != 0;

                    if flip {
                        lo[i] -= v;
                        hi[i] -= v;
                    }
                    rows.push((i, j, if flip != reverse { -v } else { v }));
                }
                if reverse {
                    (lo[i], hi[i]) = (-hi[i], -lo[i]);
                }
            }
            let other = p
                .with_linear_rows(
                    Csr::from_triplets(p.num_rows(), p.num_vars(), rows).unwrap(),
                    Bounds::new(lo, hi).unwrap(),
                )
                .unwrap();
            let (point, bound) = trial(&other, &ids, || false, || {}).unwrap();
            assert_eq!(point.violation, 0.);
            assert_eq!(point.objective, expected);
            assert_eq!(bound, Some(expected));
        }

        // If both opposite edges can be relaxed at once, the
        // permutation optimum is no longer a valid lower bound.
        let mut a = p.constraints().clone();
        let k = (0..p.num_rows())
            .find(|&r| a.row(r).1.contains(&100.))
            .unwrap();

        let row = a.row_mut(k).1;
        *row.iter_mut().find(|x| **x == 100.).unwrap() = -100.;
        let mut lower = p.row_bounds().lower().to_vec();
        lower[k] -= 100.;
        let bounds = Bounds::new(lower, p.row_bounds().upper().to_vec()).unwrap();
        let bad = p.with_linear_rows(a, bounds).unwrap();
        assert!(Model::read(&bad, &ids).is_none());
    }

    #[test]
    fn permutations_bound_interrupted_search_and_match_complete_search() {
        let mut state = 85_u64;
        let mut draw = |modulus| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            (state >> 32) as i64 % modulus
        };

        let mut improved = 0;

        for n in 2..=8 {
            for _ in 0..12 {
                let data: Vec<_> = (0..n)
                    .map(|_| (draw(20), draw(40) - 5, draw(9) + 1))
                    .collect();

                let expected = enumerate(&data, &mut (0..n).collect::<Vec<_>>(), 0) as f64;
                let (p, ids) = instance(&data, 1000., false);
                let (seed, bound) = trial(&p, &ids, || true, || {}).unwrap();
                assert!(bound.unwrap() <= expected && expected <= seed.objective);
                improved += usize::from(seed.objective > expected);
                let result = crate::solve_milp(&p, &ids, Default::default(), 1).unwrap();
                assert_eq!(result.nodes, 0);
                assert_eq!(result.status, crate::MilpStatus::Optimal);
                assert_eq!(result.best_bound, Some(expected));
                let point = result.incumbent.unwrap();
                assert_eq!(point.violation, 0.);
                assert_eq!(point.objective, expected);
            }
        }
        assert!(improved > 0);
    }
}
