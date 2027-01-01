//! Check that every load belongs to a unique carrier, link and order.
//! Extra restrictions may be dropped here and must hold in the lift.

use super::super::{GOODS, Limit, Order, Split, integral};
use super::{Fleet, K, N, NONE, Rate, Reader, Term, Vehicle, agree};

// Vehicle and local link for a switch or one of its load variables.
#[derive(Clone, Copy)]
struct Link {
    vehicle: u8,
    edge: u8,
}

#[derive(Clone, Copy)]
struct Hold {
    link: Link,
    size: u16,
}

// A column can have only one role. Keep a load separate from
// all other loads until its split equality has been checked.
#[derive(Clone, Copy)]
enum Column {
    Other,
    Gate(Link),
    Load(Hold),
    Part(Hold),
    Total(u16),
}

impl Column {
    fn part(self) -> Option<Hold> {
        if let Self::Part(h) = self {
            Some(h)
        } else {
            None
        }
    }

    fn total(self) -> Option<usize> {
        if let Self::Total(i) = self {
            Some(usize::from(i))
        } else {
            None
        }
    }
}

#[derive(Clone, Copy)]
struct Capacity {
    index: u16,
    cap: u16,
    len: u16,
    sign: i8,
    weighted: bool,
}

impl Fleet {
    fn locate(&self, out: &mut [Column]) {
        // Alignment only changes local edge numbers. The same
        // gate columns are assigned again, so no reset is needed.
        for (vehicle, v) in self.vehicles.iter().enumerate() {
            for (edge, &j) in v.gates.iter().enumerate() {
                if j != NONE {
                    out[usize::from(j)] = Column::Gate(Link {
                        vehicle: vehicle as u8,
                        edge: edge as u8,
                    });
                }
            }
        }
    }

    // Each commodity and directed link has its own total. Each part
    // occurs once. Knowing the exact incidence makes a column or
    // vehicle permutation irrelevant.
    fn totals(&mut self, r: &Reader<'_>, cols: &mut [Column]) -> Option<()> {
        let k = self.vehicles.len();

        for (row, rhs) in r.rows.equalities() {
            if rhs != 0 || row.len() != k + 1 {
                continue;
            }

            let Some(&Term(q, v)) = row.iter().find(|&&Term(j, _)| {
                matches!(cols[usize::from(j)], Column::Other | Column::Total(_)) && !r.bit(j)
            }) else {
                continue;
            };

            if v.abs() != 1
                || !row.iter().all(|&Term(j, a)| {
                    j == q
                        || a == -v
                            && matches!(cols[usize::from(j)], Column::Load(_) | Column::Part(_))
                })
            {
                continue;
            }

            let mut s = Split {
                total: q,
                parts: [NONE; K],
            };

            let mut m = 0;

            for &Term(j, _) in row {
                let col = &mut cols[usize::from(j)];
                *col = match *col {
                    Column::Other => Column::Total(self.split.len() as u16),
                    Column::Load(h) => {
                        s.parts[m] = j;
                        m += 1;
                        Column::Part(h)
                    }
                    _ => return None,
                };
            }

            self.split.push(s);
        }

        (!self.split.is_empty()).then_some(())
    }

    // A row with positive load coefficients and a single negative
    // switch associates its parts with one vehicle. Prefer the
    // aggregate row when individual indicator bounds also exist.
    fn holds(&mut self, r: &Reader<'_>, cols: &mut [Column]) -> Option<()> {
        let mut selected = [[None; N * N]; K];

        for (idx, (row, lo, hi)) in r.rows.entries().enumerate() {
            let sign = if hi == 0 {
                1
            } else if lo == 0 {
                -1
            } else {
                continue;
            };

            if row.len() < 2 {
                continue;
            }

            let Some((g, a, link)) = row.iter().find_map(|&Term(j, a)| {
                if let Column::Gate(l) = cols[usize::from(j)] {
                    Some((j, a, l))
                } else {
                    None
                }
            }) else {
                continue;
            };
            let cap = -a * sign;

            if cap <= 0
                || cap > i32::from(u16::MAX)
                || !row
                    .iter()
                    .all(|&Term(j, b)| j == g || b * sign > 0 && !r.bit(j))
            {
                continue;
            }

            let slot = &mut selected[usize::from(link.vehicle)][usize::from(link.edge)];
            let weighted = row.iter().any(|t| t.1.abs() != 1);
            let len = row.len() as u16;

            if slot.is_none_or(|old: Capacity| (old.len, old.weighted) < (len, weighted)) {
                *slot = Some(Capacity {
                    len,
                    weighted,
                    index: idx as u16,
                    sign: sign as i8,
                    cap: cap as u16,
                });
            }
        }

        let mut common = 1u32;

        for chosen in selected.iter().flatten().flatten() {
            let cap = u32::from(chosen.cap);
            let d = integral::gcd(i64::from(common), i64::from(cap)) as u32;
            common = common / d * cap;

            if common > u32::from(u16::MAX) {
                return None;
            }
        }

        for (i, candidates) in selected.iter().take(self.vehicles.len()).enumerate() {
            for (edge, &pick) in candidates.iter().enumerate() {
                let Some(chosen) = pick else {
                    continue;
                };

                let gate = self.vehicles[i].gates[edge];
                let row = r.rows.row(usize::from(chosen.index));
                let sign = i32::from(chosen.sign);
                let link = Link {
                    vehicle: i as u8,
                    edge: edge as u8,
                };

                for &Term(f, a) in row {
                    if f == gate {
                        continue;
                    }

                    let size = u16::try_from(a * sign)
                        .ok()?
                        .checked_mul(common as u16 / chosen.cap)?;

                    let slot = &mut cols[usize::from(f)];

                    if !matches!(slot, Column::Other) {
                        return None;
                    }

                    *slot = Column::Load(Hold { link, size });
                }
            }
        }
        self.capacity = common;
        Some(())
    }

    // The total for an edge is shared by the vehicles. Its split
    // fixes the two endpoints in each vehicle's local order.
    fn align(&mut self, cols: &[Column]) -> Option<()> {
        let k = self.vehicles.len();
        let mut names = [[NONE; N]; K];

        for s in &mut self.split {
            let mut by_vehicle = [NONE; K];

            for &j in &s.parts[..k] {
                let a = cols[usize::from(j)].part()?;
                agree(&mut by_vehicle[usize::from(a.link.vehicle)], j)?;
            }
            s.parts = by_vehicle;
            let first = cols[usize::from(s.parts[0])].part()?;
            let edge = usize::from(first.link.edge);

            for (i, &j) in s.parts[..k].iter().enumerate() {
                let a = cols[usize::from(j)].part()?;

                if first.size != a.size {
                    return None;
                }

                agree(
                    &mut names[i][usize::from(a.link.edge) / N],
                    (edge / N) as u16,
                )?;
                agree(
                    &mut names[i][usize::from(a.link.edge) % N],
                    (edge % N) as u16,
                )?;
            }
        }

        // Stops touching no shipment have no global label. Any
        // bijection on those stops preserves every commodity split.
        for (v, mut map) in self.vehicles.iter_mut().zip(names) {
            for j in 0..self.n {
                if map[j] == NONE {
                    map[j] = (0..self.n as u16).find(|u| !map.contains(u))?;
                }
            }

            let mut t = Vehicle::new();
            t.paid = v.paid;
            t.terminal = v.terminal;

            for (i, &u) in map[..self.n].iter().enumerate() {
                let a = usize::from(u);

                if a >= self.n || t.clocks[a] != NONE {
                    return None;
                }
                t.clocks[a] = v.clocks[i];
                t.first[a] = v.first[i];
                t.last[a] = v.last[i];

                for (j, &b) in map[..self.n].iter().enumerate() {
                    t.gates[a * N + usize::from(b)] = v.gates[i * N + j];
                }
            }

            *v = t;
        }
        Some(())
    }
}

impl Fleet {
    // Connectivity suggests a grouping only. Require all unit source,
    // unit sink and conservation equalities before using that group.
    fn orders(&mut self, r: &Reader<'_>, cols: &[Column]) -> Option<Rate> {
        let mut groups = integral::Signs::new(self.split.len());
        let total = |j: u16| cols[usize::from(j)].total();
        let mut joined = [0u64; super::MAX_COLUMNS.div_ceil(64)];

        for (row, rhs) in r.rows.equalities() {
            if rhs == 0
                && let [Term(x, 1), Term(y, -1)] = *row
            {
                for j in [x, y] {
                    joined[usize::from(j) / 64] |= 1 << (j % 64);
                }
            }

            if row.len() > 1 && row.iter().all(|t| total(t.0).is_some()) {
                let a = total(row[0].0)?;

                for &Term(j, _) in &row[1..] {
                    groups.join(a, total(j)?, false);
                }
            }
        }

        let mut lookup = vec![NONE; self.split.len()];

        for (i, s) in self.split.iter().enumerate() {
            let slot = &mut lookup[groups.root(i).0];
            let h = cols[usize::from(s.parts[0])].part()?;

            if *slot == NONE {
                if self.orders.len() == GOODS {
                    return None;
                }

                *slot = self.orders.len() as u16;
                self.orders.push(Order {
                    size: u32::from(h.size),
                    flow: [NONE; N * N],
                    source: N,
                    target: N,
                    protected: 0,
                });
            }
            let o = &mut self.orders[usize::from(*slot)];

            if o.size != u32::from(h.size) {
                return None;
            }

            agree(&mut o.flow[usize::from(h.link.edge)], i as u16)?;
        }

        let mut terms = Vec::with_capacity(2 * N);
        let mut rate = None;

        for idx in 0..self.orders.len() {
            let o = &mut self.orders[idx];
            let mut protected = 0;

            for u in 0..self.n {
                let mut check = |part: Option<usize>| {
                    terms.clear();

                    for v in 0..self.n {
                        for (i, a) in [(o.flow[u * N + v], 1), (o.flow[v * N + u], -1)] {
                            if i == NONE {
                                continue;
                            }
                            let s = &self.split[usize::from(i)];
                            terms.push(Term(part.map_or(s.total, |k| s.parts[k]), a));
                        }
                    }

                    if terms.is_empty() {
                        return Some(2);
                    }

                    let rhs = if terms.iter().all(|t| t.1 > 0) {
                        1
                    } else if terms.iter().all(|t| t.1 < 0) {
                        -1
                    } else {
                        0
                    };

                    r.rows.balance(&mut terms, rhs, &joined).then_some(rhs)
                };

                match check(None)? {
                    1 if o.source == N => o.source = u,
                    -1 if o.target == N => o.target = u,
                    0 => {
                        // Total balance fixes the last carrier when
                        // its own conservation row is absent.
                        if (0..self.vehicles.len())
                            .filter(|&i| check(Some(i)) != Some(0))
                            .take(2)
                            .count()
                            == 2
                        {
                            self.transfers |= 1 << u;
                        } else {
                            protected |= 1 << u;
                        }
                    }
                    2 => {}
                    _ => return None,
                }
            }

            if o.source == N || o.target == N {
                return None;
            }

            o.protected = protected as u8;
            self.pricing(r, &self.orders[idx], protected, &mut rate)?;
        }

        // If every path between any two vertices has equal length,
        // any positive rate can be absorbed by the potentials.
        Some(rate.unwrap_or(Rate { num: 1, den: 1 }))
    }

    fn limits(&mut self, r: &Reader<'_>, cols: &[Column], rate: Rate) -> Option<()> {
        for (row, sign, rhs) in r.rows.sides() {
            if rhs < 0 {
                continue;
            }
            let mut limit = Limit {
                users: 0,
                terms: [0; N * N],
                bound: rhs as u32,
                soft: false,
            };

            let mut which = None;
            let good = row.iter().all(|&Term(j, a)| {
                let x = a * sign;

                if let Column::Gate(link) = cols[usize::from(j)] {
                    if x < 0 || which.is_some_and(|k| k != link.vehicle) {
                        return false;
                    }
                    which = Some(link.vehicle);
                    limit.terms[usize::from(link.edge)] = x as u32;
                    true
                } else if x < 0
                    && !limit.soft
                    && !r.bit(j)
                    && matches!(cols[usize::from(j)], Column::Other | Column::Load(_))
                {
                    // For the same vehicle count any positive excess
                    // costs more than all possible shipping savings.
                    // Before the penalty term the excess is integral.
                    let factor = (GOODS * K * (N - 1) + 1) as i128 * i128::from(-x);
                    limit.soft = true;
                    r.cost(j) * rate.den >= rate.num * factor
                } else {
                    false
                }
            });

            if good && let Some(i) = which {
                if let Some(old) = self.limits.iter_mut().find(|old| {
                    old.bound == limit.bound && old.soft == limit.soft && old.terms == limit.terms
                }) {
                    old.users |= 1 << i;
                } else {
                    if self.limits.len() >= 64 {
                        return None;
                    }

                    limit.users = 1 << i;
                    self.limits.push(limit);
                }
            }
        }
        Some(())
    }
}

impl Fleet {
    pub(super) fn shipments(&mut self, r: &Reader<'_>) -> Option<Rate> {
        let p = r.p;
        let mut cols = vec![Column::Other; p.num_vars()];
        self.locate(&mut cols);
        self.holds(r, &mut cols)?;
        self.totals(r, &mut cols)?;

        if cols.iter().enumerate().any(|(j, col)| {
            !r.binary[j] && matches!(col, Column::Other | Column::Load(_)) && r.cost(j as u16) < 0
        }) {
            return None;
        }
        self.align(&cols)?;
        let rate = self.orders(r, &cols)?;
        self.locate(&mut cols);
        self.limits(r, &cols, rate)?;

        Some(rate)
    }
}
