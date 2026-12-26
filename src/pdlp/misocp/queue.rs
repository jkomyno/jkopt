//! Single-source service assignment. Choose the fastest available tier,
//! insert the largest jobs first and rebalance by marginal queue cost.

mod partition;

use super::{Problem, Search, seed::equality};

struct Server {
    balance: usize,
    rate: f64,
    load: f64,
    utilization: usize,
    delay: usize,
    gate: usize,
}

impl Server {
    fn cost(&self, p: &Problem, load: f64) -> f64 {
        if load >= self.rate {
            return f64::INFINITY;
        }
        p.objective()[self.delay] * load / (self.rate - load)
    }
}

pub(super) fn solve(
    p: &Problem,
    ints: &[usize],
    budget: u64,
    stop: impl Fn() -> bool,
) -> Option<Search> {
    if ints.len() <= p.cones().len()
        || ints.len() > 4096
        || p.cones().iter().any(|c| c.offset() != [0.; 3])
    {
        return None;
    }
    let mut discrete = vec![false; p.num_vars()];

    for &j in ints {
        discrete[j] = true;
    }

    let mut gate = vec![None; p.num_vars()];
    let mut delay = gate.clone();
    let mut jobs = Vec::new();
    let mut balances = Vec::new();

    // Recover u <= y and 2h = t - u for each capacity choice.
    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);

        if p.row_bounds().upper()[r] == 0.
            && let ([i, j], [-1., 1.]) = (cols, a)
            && discrete[*i as usize]
        {
            gate[*j as usize] = Some(*i as usize);
        }

        if equality(p, r) == Some(0.) {
            if let ([i, j, _], [-1., 1., 2.]) = (cols, a)
                && !discrete[*i as usize]
            {
                delay[*j as usize] = Some(*i as usize);
            } else if cols
                .iter()
                .zip(a)
                .any(|(&j, &v)| discrete[j as usize] && v > 0.)
                && a.iter().any(|&v| v < 0.)
            {
                balances.push(r);
            }
        } else if equality(p, r) == Some(1.)
            && cols.len() > 1
            && cols.iter().all(|&j| discrete[j as usize])
            && a.iter().all(|&v| v == 1.)
        {
            jobs.push(cols);
        }
    }

    if jobs.is_empty() || balances.is_empty() {
        return None;
    }

    let mut assignments = vec![None; p.num_vars()];
    let mut servers = Vec::new();

    for r in balances {
        let (cols, a) = p.constraints().row(r);
        let mut fastest = None;
        let mut rate = 0.;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if discrete[j] && v > 0. {
                assignments[j] = Some((servers.len(), v));
            } else if !discrete[j] && -v > rate {
                fastest = Some(j);
                rate = -v;
            }
        }
        let u = fastest?;
        servers.push(Server {
            balance: r,
            rate,
            load: 0.,
            utilization: u,
            delay: delay[u]?,
            gate: gate[u]?,
        });
    }
    for job in &jobs {
        for &j in *job {
            assignments[j as usize]?;
        }
    }

    jobs.sort_by(|a, b| {
        assignments[b[0] as usize]
            .unwrap()
            .1
            .total_cmp(&assignments[a[0] as usize].unwrap().1)
    });
    let mut x = vec![0.; p.num_vars()];

    for _ in 0..8 {
        if stop() {
            return None;
        }

        let mut changes = 0;

        for job in &jobs {
            let prev = job.iter().map(|&j| j as usize).find(|&j| x[j] == 1.);
            if let Some(j) = prev {
                let (s, w) = assignments[j]?;
                servers[s].load -= w;
                x[j] = 0.;
            }

            let mut best = f64::INFINITY;
            let mut choice = None;

            for &j in *job {
                let j = j as usize;
                let (s, w) = assignments[j]?;
                let server = &servers[s];
                let price = p.objective()[j] + server.cost(p, server.load + w)
                    - server.cost(p, server.load);

                if price < best {
                    best = price;
                    choice = Some(j);
                }
            }
            let j = choice?;
            let (s, w) = assignments[j]?;
            servers[s].load += w;
            x[j] = 1.;
            changes += usize::from(choice != prev);
        }

        if changes == 0 {
            break;
        }
    }

    let mut nodes = 0;
    let mut bound = None;

    if let Some(model) = partition::detect(p, &jobs, &servers, &discrete) {
        let upper = servers
            .iter()
            .map(|s| p.objective()[s.gate] + s.cost(p, s.load))
            .sum::<f64>()
            + x.iter().zip(p.objective()).map(|(a, b)| a * b).sum::<f64>();
        let result = model.solve(upper, budget, &stop);
        nodes = result.nodes;
        bound = Some((result.lower + p.offset()).next_down());

        if let Some(groups) = result.groups {
            for s in &mut servers {
                s.load = 0.;
            }
            for (i, job) in jobs.iter().enumerate() {
                for &j in *job {
                    let (site, w) = assignments[j as usize]?;
                    let chosen = groups[site] & (1 << i) != 0;
                    x[j as usize] = f64::from(chosen);

                    if chosen {
                        servers[site].load += w;
                    }
                }
            }
        }
    }

    for s in servers {
        x[s.gate] = f64::from(bound.is_none() || s.load > 0.);
        x[s.utilization] = s.load.max(0.) / s.rate;
        x[s.delay] = s.load.max(0.) / (s.rate - s.load);
    }

    for r in 0..p.num_rows() {
        if let Some(rhs) = equality(p, r) {
            let (cols, a) = p.constraints().row(r);

            if let Some((&j, &v)) = cols.last().zip(a.last())
                && !discrete[j as usize]
                && x[j as usize] == 0.
            {
                let sum = cols
                    .iter()
                    .zip(a)
                    .map(|(&i, c)| x[i as usize] * c)
                    .sum::<f64>();
                x[j as usize] = (rhs - sum) / v;
            }
        }
    }

    Some(Search {
        point: Some(x),
        bound,
        nodes,
    })
}
