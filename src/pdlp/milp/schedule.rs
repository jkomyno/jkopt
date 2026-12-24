//! Single-machine relaxation for disjunctive job starts. Binary complements
//! force one direction of every separation. Dropping the inactive side
//! leaves a permutation problem with release dates and nondecreasing costs.

pub(super) mod batches;

use super::{Incumbent, Problem, candidate};
use crate::Sense;

const MAX: usize = 24;

// Keep all arithmetic exact, including the two optional objective totals.
// At most MAX jobs, each finishing by (MAX + 1) * LIMIT.
const LIMIT: f64 = 1_000_000.;

fn small(v: f64) -> Option<i64> {
    (v.abs() <= LIMIT && v.fract() == 0.).then_some(v as i64)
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

struct Model {
    jobs: Vec<Job>,
    // switch[i*n+j] relaxes the requirement that i precede j.
    switch: Vec<usize>,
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
            || integers.len() < 2
        {
            return None;
        }

        let mut binary = vec![false; cols];

        for &j in integers {
            binary[j] = vars.lower()[j] == 0. && vars.upper()[j] == 1.;
        }

        let mut jobs = Vec::new();

        let mut mate = vec![None; cols];
        let mut edges = Vec::new();
        let mut totals = Vec::new();

        for i in 0..p.num_rows() {
            let (js, vs) = p.constraints().row(i);
            let (lo, hi) = (rows.lower()[i], rows.upper()[i]);

            match (js, vs) {
                ([a, b], [1., 1.]) if lo == 1. && hi == 1. => {
                    let (a, b) = (*a as usize, *b as usize);

                    for (j, k) in [(a, b), (b, a)] {
                        if !binary[j] || mate[j].replace(k).is_some_and(|old| old != k) {
                            return None;
                        }
                    }
                }
                ([a, b], [s, t]) if s.abs() == 1. && *s == -*t => {
                    let (a, b) = (*a as usize, *b as usize);
                    let (start, late) = if *s == 1. { (a, b) } else { (b, a) };
                    let release = small(vars.lower()[start])?;

                    if release < 0 || vars.lower()[late] != 0. || jobs.len() == MAX {
                        return None;
                    }
                    jobs.push(Job {
                        start,
                        late,
                        release,
                        due: small(hi)?,
                        duration: 0,
                    });
                }
                ([_, _, _], _) if vs.iter().any(|&v| v > 1.) => {
                    let col = |v| Some(js[vs.iter().position(|&x| x == v)?] as usize);
                    let k = vs.iter().position(|&v| v > 1.)?;
                    let duration = small(lo)?;

                    if duration <= 0 || small(vs[k]).is_none() {
                        return None;
                    }
                    edges.push((col(-1.)?, col(1.)?, js[k] as usize, duration));
                }
                _ if totals.len() < 2 => {
                    let k = vs.iter().position(|&v| v == -1.)?;

                    if vs.iter().enumerate().any(|(l, &v)| l != k && v != 1.) {
                        return None;
                    }

                    totals.push((i, js[k] as usize, small(hi)?));
                }
                _ => return None,
            }
        }

        let n = jobs.len();

        if n < 2 || edges.len() != n * (n - 1) || cols != n * (n + 1) + totals.len() {
            return None;
        }
        let mut used = vec![false; cols];

        let mut index = vec![None; cols];
        let mut cost = p.objective().to_vec();
        let mut offset = small(p.offset())?;

        // sum(x) - total <= rhs and unit cost on total imply the same
        // lower bound as pricing every member and subtracting rhs.
        for &(i, j, rhs) in &totals {
            if std::mem::replace(&mut used[j], true) || p.objective()[j] != 1. {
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
            index[job.start] = Some(i);
        }

        let mut switch = vec![usize::MAX; n * n];

        for (a, b, z, duration) in edges {
            let (i, j) = (index[a]?, index[b]?);

            if i == j
                || std::mem::replace(&mut used[z], true)
                || cost[z] != 0.
                || switch[i * n + j] != usize::MAX
                || (jobs[i].duration != 0 && jobs[i].duration != duration)
            {
                return None;
            }
            switch[i * n + j] = z;
            jobs[i].duration = duration;
        }

        for i in 0..n {
            for j in 0..i {
                if mate[switch[i * n + j]] != Some(switch[j * n + i]) {
                    return None;
                }
            }
        }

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
            x[job.start] = start as f64;
            x[job.late] = (start - job.due).max(0) as f64;

            for &j in &order[..k] {
                x[self.switch[i * order.len() + j]] = 1.;
            }

            time = start + job.duration;
        }

        for &(i, j, rhs) in &self.totals {
            x[j] = p
                .constraints()
                .row(i)
                .0
                .iter()
                .map(|&k| x[k as usize])
                .sum::<f64>()
                - rhs as f64;
        }

        candidate(p, x, ids, 0.)
    }

    // The kth start cannot precede the sum of the k-1 shortest jobs
    // after the earliest release. Matching these sorted lower bounds
    // with sorted due dates minimizes total tardiness by pair exchange.
    fn bound(&self, time: i64, remaining: &[usize]) -> i64 {
        let mut lengths = [0; MAX];
        let mut dates = [0; MAX];
        let mut release = i64::MAX;

        for (k, &j) in remaining.iter().enumerate() {
            let job = &self.jobs[j];
            lengths[k] = job.duration;
            dates[k] = job.due;
            release = release.min(job.release);
        }
        let n = remaining.len();
        lengths[..n].sort_unstable();
        dates[..n].sort_unstable();

        let mut t = time.max(release);
        let mut cost = 0;

        for k in 0..n {
            cost += t + (t - dates[k]).max(0);
            t += lengths[k];
        }
        cost
    }
}

struct Search<'a> {
    model: &'a Model,
    best: Vec<usize>,
    cost: i64,
    visits: usize,
}

impl Search<'_> {
    // Every prefix is scheduled as early as possible. Delaying a job
    // cannot improve its cost or permit any successor to start sooner.
    fn visit(
        &mut self,
        order: &mut [usize],
        k: usize,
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
        if k == order.len() {
            self.best.copy_from_slice(order);
            self.cost = cost;
            return true;
        }
        if cost + self.model.bound(time, &order[k..]) >= self.cost {
            return true;
        }
        for i in k..order.len() {
            order.swap(k, i);
            let (finish, extra) = self.model.jobs[order[k]].place(time);
            let done = self.visit(order, k + 1, finish, cost + extra, stop);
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
    let mut order = model.seed();
    let seed = model.point(p, ids, &order)?;

    found();

    let mut search = Search {
        model: &model,
        best: order.clone(),
        cost: model.cost(&order),
        visits: 0,
    };
    let complete = search.visit(&mut order, 0, 0, 0, &stop);

    // The relaxed optimum is a lower bound even if the inactive sides
    // exclude its schedule. An interrupted search can only use the root
    // bound, never the cost of the best permutation seen so far.
    let lower = if complete {
        search.cost
    } else {
        model.bound(0, &order)
    };

    let point = if search.best == order {
        seed
    } else {
        model.point(p, ids, &search.best).unwrap_or(seed)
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
