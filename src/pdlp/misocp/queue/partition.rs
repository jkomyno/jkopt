//! Price complete groups of jobs for each server. A feasible assignment
//! picks one group per server and covers each job exactly once.

use super::{Definition, Problem, Server};
use crate::Sense;

#[derive(Clone, Copy)]
struct Tier {
    gate: usize,
    delay: usize,
}

struct Offer {
    rate: f64,
    fee: f64,
}

struct Site {
    offers: Vec<Offer>,
    penalty: f64,
    costs: Vec<f64>,
}

pub(super) struct Model {
    jobs: Vec<f64>,
    sites: Vec<Site>,
}

// Verify the auxiliary definitions independently of the greedy proposal.
// Each rotated cone uses 2h = t - u, q = t and z = t + (1 or y).
fn tiers(
    p: &Problem,
    integer: &[bool],
    definitions: &[Option<Definition>],
) -> Option<Vec<Option<Tier>>> {
    let mut tiers = vec![None; p.num_vars()];

    for c in p.cones() {
        let (mut h, mut z, q, factor) = super::super::rotated(p, c)?;

        if matches!(definitions[z], Some(Definition::Half { .. })) {
            std::mem::swap(&mut h, &mut z);
        }

        let Definition::Half {
            delay: t,
            utilization: u,
        } = definitions[h]?
        else {
            return None;
        };

        let Definition::Sum {
            delay,
            gate: switch,
        } = definitions[z]?
        else {
            return None;
        };

        let Definition::Gate(y) = definitions[u]? else {
            return None;
        };

        if factor != std::f64::consts::SQRT_2
            || delay != t
            || !matches!(definitions[q], Some(Definition::Copy(i)) if i == t)
            || switch.is_some_and(|s| s != y)
            || integer[u]
            || integer[t]
        {
            return None;
        }
        tiers[u] = Some(Tier { gate: y, delay: t });
    }

    Some(tiers)
}

pub(super) fn detect(
    p: &Problem,
    jobs: &[&[u32]],
    servers: &[Server],
    integer: &[bool],
    definitions: &[Option<Definition>],
) -> Option<Model> {
    if p.sense() != Sense::Minimize
        || jobs.len() > 32
        || servers.len() > 16
        || p.objective()
            .iter()
            .chain(p.var_bounds().lower())
            .any(|&v| v < 0.)
    {
        return None;
    }
    let tiers = tiers(p, integer, definitions)?;

    let mut owner = vec![None; p.num_vars()];

    let mut used = vec![false; p.num_vars()];
    let mut sites = Vec::new();

    for server in servers {
        let (cols, a) = p.constraints().row(server.balance);
        let mut gates = Vec::new();
        let mut offers = Vec::new();
        let penalty = p.objective()[server.delay];

        if penalty <= 0. || used[server.delay] || tiers[server.utilization]?.gate != server.gate {
            return None;
        }
        used[server.delay] = true;

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;

            if integer[j] && v > 0. {
                if owner[j].replace((sites.len(), v)).is_some() {
                    return None;
                }
            } else {
                let t = tiers[j]?;

                if v >= 0. || -v > server.rate || t.delay != server.delay || used[t.gate] {
                    return None;
                }
                used[t.gate] = true;
                gates.push(t.gate);
                offers.push(Offer {
                    rate: -v,
                    fee: p.objective()[t.gate],
                });
            }
        }
        gates.sort_unstable();
        let exclusive = (gates.len() == 1 && p.var_bounds().upper()[gates[0]] <= 1.)
            || (0..p.num_rows()).any(|r| {
                let (cols, a) = p.constraints().row(r);
                p.row_bounds().upper()[r] <= 1.
                    && a.iter().all(|&v| v == 1.)
                    && cols.iter().map(|&i| i as usize).eq(gates.iter().copied())
            });

        if !exclusive {
            return None;
        }

        offers.sort_unstable_by(|a, b| b.rate.total_cmp(&a.rate).then(a.fee.total_cmp(&b.fee)));
        let mut cheapest = f64::INFINITY;
        offers.retain(|offer| {
            let improves = offer.fee < cheapest;
            cheapest = cheapest.min(offer.fee);
            improves
        });

        sites.push(Site {
            offers,
            penalty,
            costs: Vec::new(),
        });
    }

    let mut weights = Vec::new();

    for (i, &job) in jobs.iter().enumerate() {
        if job.len() != sites.len() {
            return None;
        }
        let weight = owner[job[0] as usize]?.1;

        for &j in job {
            let j = j as usize;
            let (s, w) = owner[j]?;

            if w != weight || used[j] || sites[s].costs.len() != i {
                return None;
            }
            used[j] = true;
            sites[s].costs.push(p.objective()[j]);
        }

        weights.push(weight);
    }
    Some(Model {
        jobs: weights,
        sites,
    })
}

#[derive(Clone, Copy)]
struct Group {
    mask: u32,
    cost: f64,
}

pub(super) struct Result {
    pub lower: f64,
    pub groups: Option<Vec<u32>>,
    pub nodes: u64,
}

// For t below the incumbent cutoff the rotated cone implies
// u <= (1 + e*t) t/(1+t), with e = 1 - 2/factor². Inflate the rate
// outward to account for the binary64 representation of sqrt(2).
impl Site {
    fn fastest(&self) -> f64 {
        self.offers[0].rate
    }

    fn relax(&mut self, cutoff: f64) {
        let factor = std::f64::consts::SQRT_2;
        let e = ((factor * factor).next_up() * 0.5 - 1.).next_up();
        let t = (cutoff / self.penalty).next_up();
        let inflation = (1. + (e * t).next_up()).next_up();

        for offer in &mut self.offers {
            offer.rate = (offer.rate * inflation).next_up();
        }
    }

    // Minimum of fee + penalty*w/(rate-w) - price*w, also allowing closure.
    fn floor(&self, price: f64) -> f64 {
        let mut floor = 0_f64;

        for offer in &self.offers {
            let d = ((price * offer.rate).next_up().sqrt().next_up()
                - self.penalty.sqrt().next_down())
            .next_up()
            .max(0.);
            floor = floor.min((offer.fee - (d * d).next_up()).next_down());
        }
        floor
    }
}

struct Catalog<'a> {
    weights: &'a [f64],
    site: &'a Site,
    price: f64,
    floor: f64,
    slack: f64,
    groups: Vec<Group>,
    visited: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Catalog<'_> {
    fn collect(&mut self, first: usize, mask: u32, lo: f64, hi: f64, regret: f64) -> bool {
        self.visited += 1;

        if self.visited.is_multiple_of(512)
            && ((self.stop)() || self.visited > 4_000_000 || self.groups.len() > 250_000)
        {
            return false;
        }
        let s = self.site;
        let remaining = (s.fastest() - lo).next_up();

        if remaining <= 0. {
            return true;
        }

        let cost = if mask == 0 {
            -self.floor
        } else {
            let mut best = f64::INFINITY;

            for offer in &s.offers {
                let space = (offer.rate - lo).next_up();

                if space <= 0. {
                    break;
                }
                let wait = ((lo * s.penalty).next_down() / space).next_down();
                let fixed = (offer.fee - self.floor).next_down();
                let net = (wait - (self.price * hi).next_up()).next_down();
                best = best.min((net + fixed).next_down());
            }
            (regret + best).next_down().max(0.)
        };

        // For w < R, the slope M*R/(R-w)^2 is smallest at the highest rate.
        if cost <= self.slack {
            self.groups.push(Group { mask, cost });
        } else if (s.fastest() * s.penalty).next_down()
            >= (self.price * (remaining * remaining).next_up()).next_up()
        {
            return true;
        }
        for i in first..self.weights.len() {
            let extra = (regret + s.costs[i]).next_down();

            if extra <= self.slack
                && !self.collect(
                    i + 1,
                    mask | (1 << i),
                    (lo + self.weights[i]).next_down(),
                    (hi + self.weights[i]).next_up(),
                    extra,
                )
            {
                return false;
            }
        }
        true
    }
}

struct Cover<'a> {
    tables: Vec<Vec<Group>>,
    all: u32,
    best: f64,
    path: Vec<u32>,
    result: &'a mut Result,
    budget: u64,
    stop: &'a dyn Fn() -> bool,
}

impl Cover<'_> {
    // Every complete cover pays each job price exactly once. Change it
    // until the cheapest and second-cheapest servers straddle zero.
    fn price(&mut self, mut lower: f64, n: usize) -> Option<f64> {
        if self.tables.iter().any(Vec::is_empty) {
            return Some(self.best);
        }

        for _ in 0..8 {
            for i in 0..n {
                if (self.stop)() {
                    return None;
                }

                let (mut first, mut second) = (f64::INFINITY, f64::INFINITY);

                for table in &self.tables {
                    let mut with = f64::INFINITY;
                    let mut without = f64::INFINITY;

                    for g in table {
                        if g.mask & (1 << i) == 0 {
                            without = without.min(g.cost);
                        } else {
                            with = with.min(g.cost);
                        }
                    }
                    let delta = with - without;
                    second = second.min(first.max(delta));
                    first = first.min(delta);
                }
                let shift = first.midpoint(second);

                if !shift.is_finite() {
                    continue;
                }
                lower = (lower + shift).next_down();

                for table in &mut self.tables {
                    for g in table {
                        if g.mask & (1 << i) != 0 {
                            g.cost = (g.cost - shift).next_down();
                        }
                    }
                }
            }

            for table in &mut self.tables {
                let least = table.iter().map(|g| g.cost).fold(f64::INFINITY, f64::min);
                lower = (lower + least).next_down();

                for g in table {
                    g.cost = (g.cost - least).next_down().max(0.);
                }
            }

            for table in &mut self.tables {
                table.retain(|g| (lower + g.cost).next_down() < self.best);

                if table.is_empty() {
                    return Some(self.best);
                }
            }
        }

        Some(lower)
    }

    fn visit(&mut self, open: u32, used: u32, value: f64) -> bool {
        if self.result.nodes >= self.budget || (self.stop)() {
            return false;
        }
        self.result.nodes += 1;

        if open == 0 {
            if used == self.all && value < self.best {
                self.best = value;
                self.result.groups = Some(self.path.clone());
            }
            return true;
        }

        let mut next = 0;
        let mut fewest = usize::MAX;
        let mut reachable = used;
        let mut bound = value;

        for (j, table) in self.tables.iter().enumerate() {
            if open & (1 << j) == 0 {
                continue;
            }

            let mut count = 0;

            for g in table {
                if (value + g.cost).next_down() >= self.best {
                    break;
                }

                if g.mask & used != 0 {
                    continue;
                }

                if count == 0 {
                    bound = (bound + g.cost).next_down();
                }
                count += 1;
                reachable |= g.mask;
            }
            if count == 0 || bound >= self.best {
                return true;
            }

            if count < fewest {
                fewest = count;
                next = j;
            }
        }
        if reachable != self.all {
            return true;
        }

        let remaining = open ^ (1 << next);

        for k in 0..self.tables[next].len() {
            let group = self.tables[next][k];
            let cost = (value + group.cost).next_down();

            if cost >= self.best {
                break;
            }
            if group.mask & used == 0 && (remaining != 0 || used | group.mask == self.all) {
                self.path[next] = group.mask;

                if !self.visit(remaining, used | group.mask, cost) {
                    return false;
                }
            }
        }
        true
    }
}

impl Model {
    pub(super) fn solve(mut self, upper: f64, budget: u64, stop: &dyn Fn() -> bool) -> Result {
        let mut result = Result {
            lower: 0.,
            nodes: 0,
            groups: None,
        };

        let cutoff = upper + 1e-9 * upper.max(1.);

        if !cutoff.is_finite() {
            return result;
        }

        let mut spare = -self.jobs.iter().sum::<f64>();
        let mut total = 0.;

        for s in &mut self.sites {
            s.relax(cutoff);
            total += (s.fastest() * s.penalty).sqrt();
            spare += s.fastest();
        }
        if spare <= 0. || !spare.is_finite() {
            return result;
        }
        let price = (total / spare).powi(2);

        if !price.is_finite()
            || self
                .sites
                .iter()
                .any(|s| !(price * s.fastest()).is_finite())
        {
            return result;
        }

        let mut lower = 0.;

        for (i, &w) in self.jobs.iter().enumerate() {
            let min = self
                .sites
                .iter()
                .map(|s| s.costs[i])
                .fold(f64::INFINITY, f64::min);
            lower = (lower + (min + (price * w).next_down()).next_down()).next_down();

            for s in &mut self.sites {
                s.costs[i] = (s.costs[i] - min).next_down().max(0.);
            }
        }
        for s in &self.sites {
            lower = (lower + s.floor(price)).next_down();
        }
        if !lower.is_finite() {
            return result;
        }
        result.lower = lower.min(cutoff);
        let mut slack = ((cutoff - lower) / 8.).max(0.);

        for _ in 0..4 {
            if result.nodes >= budget || stop() {
                break;
            }
            result.nodes += 1;
            let target = (lower + slack).min(cutoff);
            let mut tables = Vec::new();

            for site in &self.sites {
                let mut table = Catalog {
                    weights: &self.jobs,
                    site,
                    price,
                    floor: site.floor(price),
                    slack: (target - lower).next_up(),
                    groups: vec![],
                    visited: 0,
                    stop,
                };

                if !table.collect(0, 0, 0., 0., 0.) {
                    return result;
                }
                tables.push(table.groups);
            }

            let mut cover = Cover {
                tables,
                all: u32::MAX >> (32 - self.jobs.len()),
                best: target,
                path: vec![0; self.sites.len()],
                result: &mut result,
                budget,
                stop,
            };
            let Some(bound) = cover.price(lower, self.jobs.len()) else {
                return result;
            };
            cover.result.lower = cover.result.lower.max(bound.min(target));

            if bound < target {
                for table in &mut cover.tables {
                    table.sort_unstable_by(|a, b| a.cost.total_cmp(&b.cost));
                }
                if !cover.visit((1 << self.sites.len()) - 1, 0, bound) {
                    return result;
                }
            }

            result.lower = cover.best;

            if result.groups.is_some() || target >= cutoff {
                break;
            }

            slack *= 2.;
        }

        result
    }
}
