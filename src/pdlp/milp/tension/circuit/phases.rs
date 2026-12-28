//! Search in phase space. A simultaneous shift only changes the links
//! crossing the shifted set. Their circular cost tables give the whole
//! line search in one pass, including links with several daily services.

use super::{Graph, LIMIT, Phases, bits};
use crate::pdlp::milp::random_index;

// At most 512 closing arcs and 63 tree edges contribute at once.
const BLOCKED: i32 = 3_000_000;
const LEVELS: [i32; 9] = [2400, 3700, 5500, 8500, 13000, 23000, 44000, 90000, BLOCKED];

struct Link {
    a: usize,
    b: usize,
    cost: Phases,
    narrow: bool,
}

fn links(graph: &Graph) -> Option<Vec<Link>> {
    let n = graph.n;
    let p = graph.period as usize;
    let mut index = vec![usize::MAX; n * n];
    let mut links = Vec::with_capacity(graph.edges.len());
    for e in &graph.edges {
        let (a, b) = (e.a.min(e.b), e.a.max(e.b));
        let k = &mut index[a * n + b];
        if *k == usize::MAX {
            *k = links.len();
            links.push(Link {
                a,
                b,
                cost: [0; LIMIT],
                narrow: false,
            });
        }
        let link = &mut links[*k];
        for (d, v) in link.cost[..p].iter_mut().enumerate() {
            let diff = if a == e.a { d as i32 } else { -(d as i32) };
            let lag = (diff - e.origin).rem_euclid(graph.period);
            *v = if lag <= e.width {
                (*v + e.price * lag).min(BLOCKED)
            } else {
                BLOCKED
            };
        }
    }
    for link in &mut links {
        let count = link.cost[..p].iter().filter(|&&c| c < BLOCKED).count();
        if count == 0 {
            return None;
        }
        link.narrow = count * 6 <= p;
    }
    Some(links)
}

struct Shift {
    events: u64,
    start: usize,
    end: usize,
}

fn shifts(links: &[Link], n: usize) -> (Vec<Shift>, Vec<(u16, bool)>) {
    let mut near = [0_u64; LIMIT];
    for e in links.iter().filter(|e| e.narrow) {
        near[e.a] |= 1 << e.b;
        near[e.b] |= 1 << e.a;
    }
    let component = |i: usize, skip: u64| {
        let mut todo = 1_u64 << i;
        let mut done = 0;
        while todo != 0 {
            let j = todo.trailing_zeros() as usize;
            done |= 1 << j;
            todo = (todo | near[j]) & !(skip | done);
        }
        done
    };
    let mut groups = Vec::new();
    let mut parts = [0_u64; LIMIT];

    for i in 0..n {
        parts[i] = component(i, 0);
        groups.push(parts[i]);
        for j in bits(near[i]) {
            groups.push(component(i, 1 << j));
        }
        if near[i].count_ones() > 1 {
            groups.push(1 << i);
        }
    }
    for e in links {
        groups.push(parts[e.a] | parts[e.b]);
    }
    groups.sort_unstable();
    groups.dedup();

    let mut cuts = Vec::with_capacity(groups.len());
    let mut terms = Vec::new();
    for events in groups {
        let start = terms.len();
        for (i, e) in links.iter().enumerate() {
            let a = events >> e.a & 1;
            if a != events >> e.b & 1 {
                terms.push((i as u16, a != 0));
            }
        }
        if terms.len() != start {
            cuts.push(Shift {
                events,
                start,
                end: terms.len(),
            });
        }
    }
    (cuts, terms)
}

// Smooth a link by the cost of moving to the nearest legal, lower
// priced difference. Two sweeps compute min_d(cost[d] + rate*dist(d,j))
// for every j on a circle. The last level uses the original table.
fn profile(link: &Link, p: usize, level: i32) -> [i32; LIMIT * 2] {
    let mut c = [0; LIMIT * 2];
    let rate = if link.narrow {
        level.max(50_000)
    } else {
        level
    };
    c[..p].copy_from_slice(&link.cost[..p]);
    c.copy_within(..p, p);
    for j in 1..2 * p {
        c[j] = c[j].min(c[j - 1] + rate);
    }
    for j in (0..2 * p - 1).rev() {
        c[j] = c[j].min(c[j + 1] + rate);
    }
    for j in 0..p {
        c[j] = c[j].min(c[j + p]);
    }
    for j in p..2 * LIMIT {
        c[j] = c[j - p];
    }
    c
}

struct Search {
    period: i32,
    links: Vec<Link>,
    terms: Vec<(u16, bool)>,
    tables: Vec<[i32; LIMIT * 2]>,
}

impl Search {
    fn move_set(
        &self,
        time: &mut Phases,
        cut: &Shift,
        level: usize,
        temp: i32,
        draw: &mut impl FnMut(usize) -> usize,
    ) {
        let mut score = [0; LIMIT];
        let base = level * self.links.len();
        let p = self.period as usize;
        for &(i, reverse) in &self.terms[cut.start..cut.end] {
            let link = &self.links[i as usize];
            let diff = (time[link.b] - time[link.a] + self.period) as usize;
            let d = if diff >= p { diff - p } else { diff };
            let table = &self.tables[base + i as usize];
            if reverse {
                let end = LIMIT + (d + p + 1 - LIMIT % p) % p;
                for (v, &c) in score.iter_mut().zip(table[end - LIMIT..end].iter().rev()) {
                    *v += c;
                }
            } else {
                for (v, &c) in score.iter_mut().zip(&table[d..d + LIMIT]) {
                    *v += c;
                }
            }
        }
        let best = *score[..p].iter().min().unwrap();
        let limit = if temp > 0 {
            let sample = (draw(1 << 24) + 1) as f64 / (1 << 24) as f64;
            best.saturating_add((-sample.ln() * f64::from(temp)) as i32)
        } else {
            best
        };
        let mut options = [0; LIMIT];
        let mut count = 0;
        for (k, &v) in score[..p].iter().enumerate() {
            options[count] = k as i32;
            count += usize::from(v <= limit);
        }
        let dx = options[if temp == 0 { 0 } else { draw(count) }];
        if dx != 0 {
            for j in bits(cut.events) {
                time[j] += dx;
                if time[j] >= self.period {
                    time[j] -= self.period;
                }
            }
        }
    }
    fn value(&self, time: &Phases) -> Option<i32> {
        let mut total = 0;
        for link in &self.links {
            let diff = (time[link.b] - time[link.a]).rem_euclid(self.period);
            let c = link.cost[diff as usize];
            if c == BLOCKED {
                return None;
            }
            total += c;
        }
        Some(total)
    }
}

pub(super) fn search(graph: &Graph, stop: &dyn Fn() -> bool) -> Option<Phases> {
    let links = links(graph)?;
    let (mut moves, terms) = shifts(&links, graph.n);
    let p = graph.period as usize;
    let tables = LEVELS
        .into_iter()
        .flat_map(|level| links.iter().map(move |link| profile(link, p, level)))
        .collect();
    let search = Search {
        period: graph.period,
        links,
        terms,
        tables,
    };
    let mut draw = random_index(714729);
    let mut best = None;
    let mut value = i32::MAX;
    let mut remaining = 450_000_000_usize;
    'restart: for k in 0..112 {
        let seed = best.filter(|_| draw(4) != 0);
        let mut x = seed.unwrap_or_else(|| std::array::from_fn(|_| draw(p) as i32));
        let heat = if seed.is_some() {
            [55000, 22000, 14000, 29000][k % 4]
        } else {
            75000
        };
        for r in 0..22 {
            let work = LIMIT * search.terms.len();
            if stop() || work > remaining {
                break 'restart;
            }
            remaining -= work;
            for k in (1..moves.len()).rev() {
                moves.swap(k, draw(k + 1));
            }
            let level = (r * LEVELS.len() / 19).min(LEVELS.len() - 1);
            let temp = if r >= 19 {
                0
            } else {
                heat * (22 - r as i32).pow(2) / 22_i32.pow(2)
            };
            for cut in &moves {
                search.move_set(&mut x, cut, level, temp, &mut draw);
            }
            if let Some(v) = search.value(&x)
                && v < value
            {
                value = v;
                best = Some(x);
            }
        }
    }
    best
}
