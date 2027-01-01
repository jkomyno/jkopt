//! Search in phase space. A simultaneous shift only changes the links
//! crossing the shifted set. Their circular cost tables give the whole
//! line search in one pass, including links with several daily services.

use super::{Graph, LIMIT, Phases, bits};
use crate::pdlp::milp::random_index;

// At most 512 closing arcs and 63 tree edges contribute at once.
const BLOCKED: i32 = 3_000_000;
const NARROW_RATE: i32 = 50_000;
// One entry per annealing sweep, followed by the exact tariffs.
const LEVELS: [i32; 7] = [2400, 3700, 5500, 13000, 23000, 44000, BLOCKED];

struct Link {
    a: usize,
    b: usize,
    cost: Phases,
    narrow: bool,
    // Add to the oriented time difference before taking its residue.
    bias: i32,
    table: [u16; LEVELS.len()],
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
                table: [0; LEVELS.len()],
                narrow: false,
                bias: 2 * graph.period,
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
        // Put a largest price drop at the start of the period.
        // Tied drops can leave two rotations apart. Only identical
        // cost vectors will share storage, so this is harmless.
        let shift =
            (0..p).max_by_key(|&j| (link.cost[(j + p - 1) % p] - link.cost[j], -link.cost[j]))?;
        link.cost[..p].rotate_left(shift);
        link.bias -= shift as i32;
    }

    links.sort_unstable_by(|a, b| a.cost[..p].cmp(&b.cost[..p]));

    Some(links)
}

struct Shift {
    events: u64,
    touched: u64,
    start: usize,
    reverse: usize,
    end: usize,
}

fn shifts(links: &[Link], n: usize) -> (Vec<Shift>, Vec<u16>) {
    let mut near = [0_u64; LIMIT];
    let mut neighbors = [0_u64; LIMIT];

    for e in links {
        neighbors[e.a] |= 1 << e.b;
        neighbors[e.b] |= 1 << e.a;

        if e.narrow {
            near[e.a] |= 1 << e.b;
            near[e.b] |= 1 << e.a;
        }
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

    let narrow: usize = near[..n].iter().map(|m| m.count_ones() as usize).sum();
    let mut groups = Vec::with_capacity(n + narrow + narrow / 2 + links.len());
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
    // The graph has one tariff per unordered pair. Count each
    // crossing once, from its endpoint inside the shifted group.
    let count = groups
        .iter()
        .map(|&events| {
            bits(events)
                .map(|j| (neighbors[j] & !events).count_ones() as usize)
                .sum::<usize>()
        })
        .sum();
    let mut terms = Vec::with_capacity(count);

    for events in groups {
        let start = terms.len();
        let mut reverse = start;
        let mut touched = 0_u64;

        for (i, e) in links.iter().enumerate() {
            let a = events >> e.a & 1;

            if a != events >> e.b & 1 {
                // Keep the two orientations contiguous. Costs are
                // integral, so their order within each part is free.
                let last = terms.len();
                terms.push(i as u16);

                if a == 0 {
                    terms.swap(reverse, last);
                    reverse += 1;
                }

                touched |= 1_u64 << e.a | 1_u64 << e.b;
            }
        }
        if terms.len() != start {
            cuts.push(Shift {
                events,
                touched,
                start,
                reverse,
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
        level.max(NARROW_RATE)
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

// Compare eight scores at a time, keeping each result at its
// final bit position. Exclude padding before sampling a rank.
fn choices(score: &Phases, p: usize, limit: i32) -> u64 {
    let mut mask = 0u64;

    for block in score.as_chunks::<32>().0.iter().rev() {
        let mut cols = [0u32; 8];

        for (i, costs) in block.as_chunks::<8>().0.iter().enumerate() {
            for j in 0..8 {
                cols[j] |= u32::from(costs[j] <= limit) << (i * 8 + j);
            }
        }

        mask = (mask << 32) | u64::from(cols.into_iter().fold(0, |x, y| x | y));
    }

    mask & (u64::MAX >> (LIMIT - p))
}

struct Search {
    period: i32,
    modulo: [u8; LIMIT * 3],
    reverse_end: [u8; LIMIT],
    links: Vec<Link>,
    terms: Vec<u16>,
    tables: Vec<[i32; LIMIT * 2]>,
}

impl Search {
    fn new(period: i32, mut links: Vec<Link>, terms: Vec<u16>) -> Self {
        let p = period as usize;
        let same = |a: &Link, b: &Link| a.narrow == b.narrow && a.cost[..p] == b.cost[..p];
        let size = links
            .chunk_by(same)
            .map(|group| if group[0].narrow { 2 } else { LEVELS.len() })
            .sum();
        let mut tables = Vec::with_capacity(size);

        for group in links.chunk_by_mut(same) {
            let (link, others) = group.split_first_mut().unwrap();

            for (level, rate) in LEVELS.into_iter().enumerate() {
                // Narrow links use just one slope before the final
                // exact sweep. Even with no sharing, 575*7 fits u16.
                if link.narrow && level > 0 && rate <= NARROW_RATE {
                    link.table[level] = link.table[0];
                } else {
                    link.table[level] = tables.len() as u16;
                    tables.push(profile(link, p, rate));
                }
            }

            for other in others {
                other.table = link.table;
            }
        }

        // End a reversed window at residue d. Its first lookup uses
        // (end-1) mod p, and at least LIMIT elements precede end.
        let reverse_end = std::array::from_fn(|d| (LIMIT + (d + p + 1 - LIMIT % p) % p) as u8);

        Self {
            period,
            // The input is in (0, 3p) for every directed link,
            // including the shift to its common tariff.
            modulo: std::array::from_fn(|i| (i % p) as u8),
            reverse_end,
            links,
            terms,
            tables,
        }
    }

    fn move_set(
        &self,
        time: &mut Phases,
        cut: &Shift,
        level: usize,
        temp: i32,
        draw: &mut impl FnMut(usize) -> usize,
    ) -> bool {
        let mut score = [0; LIMIT];
        // All backward windows use the same reversal. Sum them
        // forwards first, then reverse their sum just once.
        let mut backward = [0; LIMIT];
        let p = self.period as usize;

        for (indexes, reverse) in [
            (cut.start..cut.reverse, false),
            (cut.reverse..cut.end, true),
        ] {
            for &i in &self.terms[indexes] {
                let link = &self.links[i as usize];
                let diff = (time[link.b] - time[link.a] + link.bias) as usize;
                let d = self.modulo[diff] as usize;
                let table = &self.tables[link.table[level] as usize];

                if reverse {
                    let end = self.reverse_end[d] as usize;

                    for (v, &c) in backward.iter_mut().zip(&table[end - LIMIT..end]) {
                        *v += c;
                    }
                } else {
                    for (v, &c) in score.iter_mut().zip(&table[d..d + LIMIT]) {
                        *v += c;
                    }
                }
            }
        }

        if cut.reverse < cut.end {
            for (v, c) in score.iter_mut().zip(backward.iter().rev()) {
                *v += *c;
            }
        }

        let best = *score[..p].iter().min().unwrap();

        // Zero shift wins ties when no random choice is requested.
        if temp == 0 && score[0] == best {
            return false;
        }
        let limit = if temp > 0 {
            let sample = (draw(1 << 24) + 1) as f64 / (1 << 24) as f64;
            best.saturating_add((-sample.ln() * f64::from(temp)) as i32)
        } else {
            best
        };

        let options = choices(&score, p, limit);
        let rank = if temp == 0 {
            0
        } else {
            draw(options.count_ones() as usize)
        };

        let dx = bits(options).nth(rank).expect("minimum is eligible") as i32;

        if dx != 0 {
            for j in bits(cut.events) {
                time[j] += dx;

                if time[j] >= self.period {
                    time[j] -= self.period;
                }
            }
        }

        dx != 0
    }

    // With exact prices and deterministic ties, the next visit to a
    // locally optimal shift can only move if a crossing link changed.
    // Two sweeps cover every change since the preceding visit, even
    // when the order of the shifts is shuffled between sweeps.
    fn settle(&self, x: &mut Phases, moves: &[Shift], previous: u64) -> u64 {
        let mut changed = 0_u64;

        for cut in moves {
            if (previous | changed) & cut.touched != 0
                && self.move_set(x, cut, LEVELS.len() - 1, 0, &mut |_| unreachable!())
            {
                changed |= cut.events;
            }
        }

        changed
    }

    fn value(&self, time: &Phases) -> Option<i32> {
        let mut total = 0;

        for link in &self.links {
            let diff = self.modulo[(time[link.b] - time[link.a] + link.bias) as usize];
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
    let search = Search::new(graph.period, links, terms);

    let mut draw = random_index(714729);
    let mut best = None;
    let mut value = i32::MAX;
    let mut remaining = 450_000_000_usize;
    // Independent starts avoid repeatedly entering the same winding
    // pattern. Anneal for seven sweeps, then settle with exact costs.
    let heat = graph.period * super::PEAK_PRICE / 15;

    for _ in 0..224 {
        let mut x = std::array::from_fn(|_| draw(p) as i32);

        let mut previous = u64::MAX;

        for r in 0..10 {
            let work = LIMIT * search.terms.len();

            if stop() || work > remaining {
                return best;
            }
            remaining -= work;

            for k in (1..moves.len()).rev() {
                moves.swap(k, draw(k + 1));
            }

            if r >= LEVELS.len() {
                previous = search.settle(&mut x, &moves, previous);
            } else {
                let temp = heat * (10 - r as i32).pow(2) / 100;

                for cut in &moves {
                    search.move_set(&mut x, cut, r, temp, &mut draw);
                }
            }
        }
        if let Some(v) = search.value(&x)
            && v < value
        {
            value = v;
            best = Some(x);
        }
    }

    best
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rotated_links_reuse_the_same_prices_at_every_phase() {
        for p in 2..=LIMIT as i32 {
            let width = (p - 1) / 2;
            let edges = (0..p.min((LIMIT - 1) as i32))
                .map(|origin| super::super::Edge {
                    a: 0,
                    b: origin as usize + 1,
                    origin,
                    width,
                    price: 71,
                    column: 0,
                })
                .collect();

            let graph = Graph {
                n: (p as usize + 1).min(LIMIT),
                period: p,
                edges,
                chords: Vec::new(),
            };
            let group = links(&graph).unwrap();
            let engine = Search::new(p, group, Vec::new());
            assert_eq!(
                engine.tables.len(),
                if engine.links[0].narrow {
                    2
                } else {
                    LEVELS.len()
                }
            );

            for link in &engine.links {
                let origin = link.b as i32 - 1;

                for d in 1 - p..p {
                    let k = engine.modulo[(d + link.bias) as usize] as usize;
                    let lag = (d - origin).rem_euclid(p);
                    let direct = if lag <= width { 71 * lag } else { BLOCKED };
                    assert_eq!(link.cost[k], direct);
                    assert_eq!(
                        engine.tables[link.table[LEVELS.len() - 1] as usize][k],
                        direct
                    );
                }
            }
        }
    }

    #[test]
    fn both_orientations_sum_the_same_circular_arcs_as_a_direct_scan() {
        let mut draw = random_index(982147);

        for p in 2..=LIMIT {
            let links = (0..12)
                .map(|i| Link {
                    bias: 2 * p as i32,
                    a: i.min(6),
                    b: if i < 6 { 6 } else { i + 1 },
                    narrow: i % 3 == 0,
                    table: [0; LEVELS.len()],
                    cost: std::array::from_fn(|_| draw(15000) as i32),
                })
                .collect::<Vec<_>>();
            let search = Search::new(p as i32, links, (0..12).collect());
            let cut = Shift {
                events: 1 << 6,
                touched: !0,
                start: 0,
                reverse: 6,
                end: 12,
            };

            for level in 0..LEVELS.len() {
                let mut x = std::array::from_fn(|_| draw(p) as i32);
                let mut expected = x;
                let start = x[6] as usize;
                let dx = (0..p)
                    .min_by_key(|&d| {
                        expected[6] = ((start + d) % p) as i32;
                        search
                            .links
                            .iter()
                            .map(|link| {
                                let phase =
                                    (expected[link.b] - expected[link.a]).rem_euclid(p as i32);
                                search.tables[link.table[level] as usize][phase as usize]
                            })
                            .sum::<i32>()
                    })
                    .unwrap();
                search.move_set(&mut x, &cut, level, 0, &mut |_| panic!("unexpected draw"));
                expected[6] = ((start + dx) % p) as i32;
                assert_eq!(x, expected);
            }
        }
    }

    #[test]
    fn both_shift_directions_and_the_circular_envelope_match_direct_costs() {
        let mut draw = random_index(73011);

        for p in 2..=LIMIT {
            let mut cost = std::array::from_fn(|_| {
                if draw(4) == 0 {
                    BLOCKED
                } else {
                    draw(100_000) as i32
                }
            });
            cost[0] = 16;
            let link = Link {
                bias: 2 * p as i32,
                a: 0,
                b: 1,
                cost,
                narrow: false,
                table: [0; LEVELS.len()],
            };
            let profile = profile(&link, p, LEVELS[0]);

            for (i, &v) in profile.iter().enumerate() {
                let best = (0..p)
                    .map(|j| {
                        let d = (i % p).abs_diff(j);
                        cost[j] + LEVELS[0] * d.min(p - d) as i32
                    })
                    .min()
                    .unwrap();
                assert_eq!(v, best);
            }

            let engine = Search::new(p as i32, vec![link], vec![0]);

            for (d, &end) in engine.reverse_end[..p].iter().enumerate() {
                let end = end as usize;
                assert_eq!((end - 1) % p, d);
                assert!((LIMIT..2 * LIMIT).contains(&end));
            }

            for i in [0, 1] {
                let mut x = std::array::from_fn(|_| draw(p) as i32);
                let cut = Shift {
                    events: 1 << i,
                    touched: 3,
                    start: 0,
                    reverse: i,
                    end: 1,
                };
                engine.move_set(&mut x, &cut, 0, 0, &mut draw);
                let delta = (x[1] - x[0]).rem_euclid(p as i32) as usize;
                assert_eq!(profile[delta], *cost[..p].iter().min().unwrap());
            }
        }
    }

    #[test]
    fn shared_profiles_match_direct_prices_at_every_sweep() {
        for p in 2..=LIMIT {
            let links = [true, false]
                .into_iter()
                .map(|narrow| Link {
                    bias: 2 * p as i32,
                    a: 0,
                    b: 1,
                    narrow,
                    table: [0; LEVELS.len()],
                    cost: std::array::from_fn(
                        |j| if j < p / 2 { j as i32 * 27000 } else { BLOCKED },
                    ),
                })
                .collect();
            let search = Search::new(p as i32, links, Vec::new());
            assert_eq!(search.tables.len(), LEVELS.len() + 2);

            for link in &search.links {
                for (i, &rate) in [2400, 3700, 5500, 13000, 23000, 44000, BLOCKED]
                    .iter()
                    .enumerate()
                {
                    let table = &search.tables[link.table[i] as usize];
                    assert_eq!(*table, profile(link, p, rate));

                    if rate == BLOCKED {
                        assert_eq!(table[..p], link.cost[..p]);
                    }
                }
            }
        }
    }

    #[test]
    fn shift_ranks_preserve_ties_and_exclude_padding() {
        let mut draw = random_index(52179);

        for p in 2..=LIMIT {
            let score = std::array::from_fn(|i| if i < p { draw(7) as i32 } else { 0 });

            for limit in -1..=7 {
                let expected = (0..p).filter(|&j| score[j] <= limit);
                assert!(bits(choices(&score, p, limit)).eq(expected));
            }
        }
    }

    #[test]
    fn skipping_unchanged_cuts_preserves_every_shuffled_sweep() {
        let mut draw = random_index(973453);

        for p in 2..=LIMIT {
            let links = (0..LIMIT)
                .map(|a| Link {
                    bias: 2 * p as i32,
                    a,
                    b: (a + 1) % LIMIT,
                    table: [0; LEVELS.len()],
                    narrow: a % 4 == 0,
                    cost: std::array::from_fn(|_| draw(4) as i32),
                })
                .collect::<Vec<_>>();
            let (mut moves, terms) = shifts(&links, LIMIT);

            for cut in &moves {
                let mut seen = 0_u64;

                for (offset, &i) in terms[cut.start..cut.end].iter().enumerate() {
                    let i = i as usize;
                    let edge = &links[i];
                    let left = (cut.events >> edge.a) & 1;
                    assert_ne!(left, (cut.events >> edge.b) & 1);
                    assert_eq!(left != 0, cut.start + offset >= cut.reverse);
                    assert_eq!(seen >> i & 1, 0);
                    seen |= 1 << i;
                }

                let crossing = links
                    .iter()
                    .filter(|e| (cut.events >> e.a ^ cut.events >> e.b) & 1 != 0)
                    .count();
                assert_eq!(seen.count_ones() as usize, crossing);
            }

            let search = Search::new(p as i32, links, terms);
            let mut expected = std::array::from_fn(|_| draw(p) as i32);
            let mut actual = expected;
            let mut previous = u64::MAX;

            for _ in 0..8 {
                for j in (1..moves.len()).rev() {
                    moves.swap(j, draw(j + 1));
                }
                let changed = search.settle(&mut actual, &moves, previous);
                let mut all = 0;

                for cut in &moves {
                    if search.move_set(&mut expected, cut, LEVELS.len() - 1, 0, &mut |_| {
                        panic!("deterministic sweep used randomness")
                    }) {
                        all |= cut.events;
                    }
                }
                assert_eq!(actual, expected);
                assert_eq!(changed, all);
                previous = changed;
            }
        }
    }
}
