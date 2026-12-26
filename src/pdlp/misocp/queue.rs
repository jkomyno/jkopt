//! Single-source service assignment. Choose the fastest available tier,
//! insert the largest jobs first and rebalance by marginal queue cost.

mod partition;

use super::{Problem, Search, seed::equality};

#[derive(Clone, Copy)]
enum Definition {
    Gate(usize),
    Half { delay: usize, utilization: usize },
    Sum { delay: usize, gate: Option<usize> },
    Copy(usize),
}

fn definition(p: &Problem, r: usize, integer: &[bool]) -> Option<(usize, Definition)> {
    let (cols, a) = p.constraints().row(r);
    let rhs = equality(p, r);

    match (cols, a) {
        ([i, j], [v, w]) => {
            let (i, j) = match (*v, *w) {
                (-1., 1.) => (*i as usize, *j as usize),
                (1., -1.) => (*j as usize, *i as usize),
                _ => return None,
            };

            if integer[i] && p.row_bounds().upper()[r] == 0. {
                Some((j, Definition::Gate(i)))
            } else if rhs == Some(0.) {
                Some((j, Definition::Copy(i)))
            } else if rhs == Some(1.) {
                Some((
                    j,
                    Definition::Sum {
                        delay: i,
                        gate: None,
                    },
                ))
            } else {
                None
            }
        }
        ([i, j, k], [v, w, z]) if rhs == Some(0.) => {
            let mut terms = [(*i as usize, *v), (*j as usize, *w), (*k as usize, *z)];
            terms.sort_unstable_by(|&(i, a), &(j, b)| {
                a.total_cmp(&b).then(integer[j].cmp(&integer[i]))
            });

            match terms {
                [(delay, -1.), (utilization, 1.), (h, 2.)] if !integer[delay] => {
                    Some((h, Definition::Half { delay, utilization }))
                }
                [(gate, -1.), (delay, -1.), (z, 1.)] if integer[gate] => Some((
                    z,
                    Definition::Sum {
                        delay,
                        gate: Some(gate),
                    },
                )),
                _ => None,
            }
        }
        _ => None,
    }
}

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

    fn choose_tier(&mut self, p: &Problem, definitions: &[Option<Definition>]) {
        let (cols, a) = p.constraints().row(self.balance);
        let mut best = p.objective()[self.gate] + self.cost(p, self.load);

        for (&j, &v) in cols.iter().zip(a) {
            let rate = -v;

            if rate > self.load
                && let Some(Definition::Gate(gate)) = definitions[j as usize]
            {
                let cost = p.objective()[gate]
                    + p.objective()[self.delay] * self.load / (rate - self.load);

                if cost < best {
                    best = cost;
                    self.rate = rate;
                    self.gate = gate;
                    self.utilization = j as usize;
                }
            }
        }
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

    let mut jobs = Vec::new();
    let mut balances = Vec::new();

    for r in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(r);

        if equality(p, r) == Some(0.) {
            if cols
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

    let mut definitions = vec![None; p.num_vars()];

    let mut delays = vec![None; p.num_vars()];

    for r in 0..p.num_rows() {
        if let Some((j, def)) = definition(p, r, &discrete) {
            definitions[j] = Some(def);

            if let Definition::Half { delay, utilization } = def {
                delays[utilization] = Some(delay);
            }
        }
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
        let Definition::Gate(gate) = definitions[u]? else {
            return None;
        };
        servers.push(Server {
            balance: r,
            rate,
            load: 0.,
            utilization: u,
            delay: delays[u]?,
            gate,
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

    if let Some(model) = partition::detect(p, &jobs, &servers, &discrete, &definitions) {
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

    for mut s in servers {
        if bound.is_some() && s.load > 0. {
            s.choose_tier(p, &definitions);
        }

        x[s.gate] = f64::from(bound.is_none() || s.load > 0.);
        x[s.utilization] = s.load.max(0.) / s.rate;
        x[s.delay] = s.load.max(0.) / (s.rate - s.load);
    }

    for (j, def) in definitions.into_iter().enumerate() {
        x[j] = match def {
            Some(Definition::Half { delay, utilization }) => (x[delay] - x[utilization]) * 0.5,
            Some(Definition::Sum { delay, gate }) => x[delay] + gate.map_or(1., |i| x[i]),
            Some(Definition::Copy(delay)) => x[delay],
            _ => continue,
        };
    }

    Some(Search {
        point: Some(x),
        bound,
        nodes,
    })
}
