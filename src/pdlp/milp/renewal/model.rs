use super::{Class, LIFE, Model, Period, Problem, Stock};
use crate::Sense;

// Round every charge down, every resale credit up. All units
// are nonnegative, so this only enlarges the spending budget.
// There are at most 2 * LIFE items per term, with fewer than
// 128 units per class and prices at most 256 before scaling.
const SCALE: f64 = (1_u64 << 40) as f64;

fn amount(x: f64) -> Option<i64> {
    (x.abs() <= 256.).then(|| (x * SCALE).floor() as i64)
}

fn integer(x: f64) -> Option<u32> {
    ((0.0..=10_000_000.0).contains(&x) && x.fract() == 0.).then_some(x as u32)
}

fn count(x: f64) -> Option<u8> {
    (x <= 127.).then(|| integer(x))?.map(|n| n as u8)
}

fn entries(p: &Problem, r: usize) -> impl Iterator<Item = (usize, f64)> {
    let (cols, vals) = p.constraints().row(r);
    cols.iter().zip(vals).map(|(&j, &v)| (j as usize, v))
}

struct Group {
    life: usize,
    row: usize,
    shortage: usize,
    demand: u32,
}

impl Group {
    fn items<'a>(&'a self, p: &'a Problem) -> impl Iterator<Item = usize> + 'a {
        entries(p, self.row).filter_map(|(j, _)| (j != self.shortage).then_some(j))
    }
}

struct Market {
    groups: [Group; 2],
    demand: u32,
    budget: usize,
}

fn markets(p: &Problem) -> Option<Vec<Market>> {
    let mut groups = vec![None; p.num_vars()];
    let mut pairs = Vec::new();
    let rb = p.row_bounds();

    for r in 0..p.num_rows() {
        let n = p.constraints().row(r).0.len();

        if !(3..=2 * (LIFE + 1)).contains(&n) {
            continue;
        }

        let mut priced = entries(p, r).filter(|&(j, _)| p.objective()[j] > 0.);
        let Some((j, 1.)) = priced.next() else {
            continue;
        };

        match priced.next() {
            None if n <= LIFE + 1 => groups[j] = Some(r),
            Some((other, 1.)) if priced.next().is_none() => pairs.push((r, j, other)),
            _ => {}
        }
    }

    if !(2..=32).contains(&pairs.len()) {
        return None;
    }

    let mut markets = Vec::with_capacity(pairs.len());
    let mut combined = Vec::with_capacity(2 * (LIFE + 1));

    for (r, mut j, mut k) in pairs {
        if !rb.lower()[groups[j]?].is_finite() {
            std::mem::swap(&mut j, &mut k);
        }

        if p.objective()[j] < p.objective()[k] {
            return None;
        }

        let group = |shortage: usize, needs: &[f64]| -> Option<Group> {
            let row = groups[shortage]?;
            Some(Group {
                life: p.constraints().row(row).0.len() - 1,
                row,
                shortage,
                demand: integer(needs[row])?,
            })
        };

        let groups = [group(j, rb.lower())?, group(k, rb.upper())?];

        combined.clear();

        for g in &groups {
            combined.extend(entries(p, g.row));
        }

        combined.sort_unstable_by_key(|&(col, _)| col);

        if !entries(p, r).eq(combined.iter().copied()) {
            return None;
        }

        let budget = (0..p.num_rows()).find(|&row| {
            let cols = p.constraints().row(row).0;
            rb.upper()[row].is_finite()
                && cols.len() > combined.len()
                && groups.iter().all(|g| {
                    g.items(p)
                        .all(|col| cols.binary_search(&(col as u32)).is_ok())
                })
        })?;
        markets.push(Market {
            groups,
            demand: integer(rb.lower()[r])?,
            budget,
        });
    }

    Some(markets)
}

#[derive(Clone, Copy)]
enum Source {
    Purchase(usize),
    Initial(u8, usize),
    Held(usize, usize),
}

struct Links {
    incoming: Vec<Option<Source>>,
    next: Vec<Option<usize>>,
    exit: Vec<Option<usize>>,
    ordered: Vec<usize>,
}

fn coefficient(p: &Problem, r: usize, j: usize) -> Option<f64> {
    let (cols, vs) = p.constraints().row(r);
    let at = cols.binary_search(&(j as u32)).ok()?;
    Some(vs[at])
}

// Follow the conservation equations, regardless of row and column
// order. Each unit is bought once, then kept or sold each period.
fn links(p: &Problem, markets: &[Market], owner: &[Option<(usize, usize)>]) -> Option<Links> {
    let mut incoming = vec![None; p.num_vars()];

    let mut next = vec![None; p.num_vars()];

    let mut exit = vec![None; p.num_vars()];

    let mut follows = vec![None; markets.len()];

    let mut previous = vec![None; markets.len()];

    for r in 0..p.num_rows() {
        let value = p.row_bounds().lower()[r];

        if value != p.row_bounds().upper()[r] || !(2..=3).contains(&p.constraints().row(r).0.len())
        {
            continue;
        }

        let mut goods = entries(p, r).filter(|&(col, _)| owner[col].is_some());
        let Some((j, v)) = goods.next() else { continue };
        let (extra, sign) = entries(p, r).find(|&(col, _)| owner[col].is_none())?;
        let (t, g) = owner[j]?;

        if sign.abs() != 1. || v.abs() != 1. {
            return None;
        }

        let (dest, source) = if let Some((k, y)) = goods.next() {
            if y != -v || value != 0. {
                return None;
            }

            let (s, h) = owner[k]?;

            if t == s || g != h {
                return None;
            }
            let (from, to, a, b) = if v == sign {
                (k, j, s, t)
            } else {
                (j, k, t, s)
            };

            if follows[a].replace(b).is_some_and(|earlier| earlier != b)
                || previous[b].replace(a).is_some_and(|earlier| earlier != a)
                || next[from].replace(to).is_some()
            {
                return None;
            }

            (to, Source::Held(from, extra))
        } else if p.constraints().row(r).0.len() == 2 {
            if sign == v {
                (j, Source::Initial(count(value * v)?, extra))
            } else if value == 0. {
                if coefficient(p, markets[t].budget, extra).is_some_and(|x| x > 0.) {
                    (j, Source::Purchase(extra))
                } else {
                    if exit[j].replace(extra).is_some_and(|other| other != extra) {
                        return None;
                    }

                    continue;
                }
            } else {
                return None;
            }
        } else {
            return None;
        };

        if incoming[dest].replace(source).is_some() {
            return None;
        }
    }

    let mut ordered = Vec::with_capacity(markets.len());
    let mut now = previous.iter().position(Option::is_none)?;

    loop {
        ordered.push(now);
        let Some(t) = follows[now] else { break };

        if ordered.len() == markets.len() {
            return None;
        }

        now = t;
    }
    (ordered.len() == markets.len()).then_some(Links {
        incoming,
        next,
        exit,
        ordered,
    })
}

impl Links {
    fn initial(&self, p: &Problem, g: &Group) -> Option<[u16; LIFE]> {
        let life = g.life;
        let mut order = [u16::MAX; LIFE];

        for col in g.items(p) {
            let mut j = col;
            let mut age = life - 1;

            while let Some(k) = self.next[j] {
                age = age.checked_sub(1)?;
                j = k;
            }
            if std::mem::replace(&mut order[age], col as u16) != u16::MAX {
                return None;
            }
        }
        Some(order)
    }
}

fn setup(p: &Problem, buy: usize, active: usize) -> Option<usize> {
    for r in 0..p.num_rows() {
        if p.constraints().row(r).0.len() != 2
            || p.row_bounds().upper()[r] != 0.
            || !coefficient(p, r, buy).is_some_and(|x| x > 0.)
        {
            continue;
        }

        let (flag, rate) = entries(p, r).find(|&(j, _)| j != buy)?;

        // A newly bought unit is also linked to its first age by an
        // equality. That column already pays the holding cost.
        if flag != active && rate < 0. && p.var_bounds().upper()[flag] == 1. {
            return Some(flag);
        }
    }
    None
}

struct Ledger<'a> {
    p: &'a Problem,
    links: &'a Links,
    charged: Vec<bool>,
    prices: Vec<Option<f64>>,
}

impl Ledger<'_> {
    fn price(&mut self, j: usize) -> Option<i64> {
        if std::mem::replace(&mut self.charged[j], true) {
            return None;
        }
        amount(self.prices[j].take()?)
    }

    fn class(&mut self, g: &Group, start: &mut [u8; LIFE], old: &[u16]) -> Option<Class> {
        let mut active = [0; LIFE];
        let mut sale = [0; LIFE];
        let mut initial_cap = [127; LIFE];
        let life = g.life;

        if old.is_empty() {
            active = self.links.initial(self.p, g)?;

            for (j, &col) in active[..life].iter().enumerate().skip(1) {
                let col = usize::from(col);
                let Source::Initial(n, s) = self.links.incoming[col]? else {
                    return None;
                };
                start[j - 1] = n;
                initial_cap[j] = n.min(count(self.p.var_bounds().upper()[col])?);
                sale[j - 1] = s as u16;
            }
        } else {
            if old.len() != life {
                return None;
            }

            let purchase = g
                .items(self.p)
                .find(|&j| matches!(self.links.incoming[j], Some(Source::Purchase(_))))?;
            active[0] = purchase as u16;

            for (i, &col) in old[..life - 1].iter().enumerate() {
                let col = usize::from(col);
                let next = self.links.next[col]?;
                let Source::Held(parent, s) = self.links.incoming[next]? else {
                    return None;
                };

                if col != parent || !g.items(self.p).any(|j| j == next) {
                    return None;
                }

                active[i + 1] = next as u16;
                sale[i] = s as u16;
            }
            sale[life - 1] = self.links.exit[usize::from(old[life - 1])]? as u16;
        }

        let fresh = usize::from(active[0]);
        let Source::Purchase(buy) = self.links.incoming[fresh]? else {
            return None;
        };
        let limit =
            count(self.p.var_bounds().upper()[buy].min(self.p.var_bounds().upper()[fresh]))?;

        let setup = setup(self.p, buy, fresh);
        let fixed = if let Some(j) = setup {
            self.price(j)?
        } else {
            0
        };
        // Purchase and first use are equal. Their combined price is
        // paid once. Only older stock competes for retention, so a
        // charge moved between these columns cannot affect dominance.
        let purchase = self.price(buy)? + self.price(fresh)?;
        let mut credit = [0; LIFE];
        let mut keep = [0; LIFE];
        let mut capacity = [0; LIFE];

        let sales = life - usize::from(old.is_empty());

        for (i, &j) in sale[..sales].iter().enumerate() {
            credit[i] = -self.price(usize::from(j))?;

            if credit[i] < 0 || (i > 0 && credit[i - 1] < credit[i]) {
                return None;
            }
        }

        for (i, &j) in active[..life].iter().enumerate() {
            let j = usize::from(j);
            capacity[i] = integer(coefficient(self.p, g.row, j)?)?;

            if capacity[i] == 0 {
                return None;
            }
            if i > 0 {
                keep[i] = self.price(j)?;

                if keep[i - 1] > keep[i] {
                    return None;
                }
            }
        }

        if purchase <= 0 || fixed < 0 {
            return None;
        }

        for i in 1..life {
            keep[i] += credit[i - 1];
        }

        Some(Class {
            life,
            active,
            sale,
            buy,
            setup,
            shortage: g.shortage,
            allowance: self.p.var_bounds().upper()[g.shortage] as u32,
            rate: self.p.objective()[g.shortage],
            capacity,
            credit,
            keep,
            purchase,
            fixed,
            limit,
            initial_cap,
        })
    }
}

pub(super) fn shape(p: &Problem, ids: &[usize]) -> bool {
    p.num_vars() == ids.len()
        && (16..=2048).contains(&ids.len())
        && p.num_rows() <= 2048
        && p.sense() == Sense::Minimize
}

impl Model {
    pub(super) fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();

        if !shape(p, ids)
            || p.offset() != 0.
            || p.objective()
                .iter()
                .chain(p.var_bounds().lower())
                .any(|&v| v < 0.)
        {
            return None;
        }
        let markets = markets(p)?;

        let mut owner = vec![None; n];

        let mut used = vec![false; n];

        for (t, m) in markets.iter().enumerate() {
            for (g, group) in m.groups.iter().enumerate() {
                if std::mem::replace(&mut used[group.shortage], true) || group.life > markets.len()
                {
                    return None;
                }
                for j in group.items(p) {
                    if owner[j].replace((t, g)).is_some() {
                        return None;
                    }
                }
            }
        }
        let links = links(p, &markets, &owner)?;
        let mut ledger = Ledger {
            p,
            links: &links,
            charged: used,
            prices: vec![None; n],
        };

        let mut periods = Vec::<Period>::with_capacity(markets.len());
        let mut start = Stock::default();
        let mut max = Stock::default();

        for &idx in &links.ordered {
            let m = &markets[idx];

            ledger.prices.fill(None);

            for (j, x) in entries(p, m.budget) {
                ledger.prices[j] = Some(x);
            }

            let mut make = |i: usize| {
                let previous = periods
                    .last()
                    .map_or(&[][..], |p| &p.classes[i].active[..p.classes[i].life]);
                let class = ledger.class(&m.groups[i], &mut start[i], previous)?;

                if previous.is_empty() {
                    max[i] = start[i];
                }
                max[i].rotate_right(1);
                max[i][0] = class.limit;
                max[i][class.life..].fill(0);

                if max[i].iter().map(|&x| u16::from(x)).sum::<u16>() > 127 {
                    return None;
                }

                Some(class)
            };
            let classes = [make(0)?, make(1)?];
            let budget = amount(p.row_bounds().upper()[m.budget])?;

            // Unused nonnegative spending and any additional constraints
            // can only restrict these choices in the original problem.
            // The opening balance may be negative. Sales are
            // credited before testing whether purchases are affordable.
            if ledger.prices.iter().flatten().any(|&v| v < 0.) {
                return None;
            }

            periods.push(Period {
                classes,
                prefix: [true; 2],
                budget,
                demand: m.demand,
                minimum: m.groups[0].demand,
                maximum: m.groups[1].demand,
            });
        }

        // Dominance of stock after a period depends on all subsequent
        // outputs. More output can only help the minimum, but can break
        // the maximum. Falling back to counts at each age is always safe.
        let mut prefix = [true; 2];

        for period in periods.iter_mut().rev() {
            period.prefix = prefix;

            for (g, c) in period.classes.iter().enumerate() {
                let carried = &c.capacity[1..c.life];
                prefix[g] &= carried
                    .windows(2)
                    .all(|w| if g == 0 { w[0] >= w[1] } else { w[0] == w[1] });
            }
        }

        let mut final_sales = [[0; LIFE]; 2];

        for (class, sales) in periods.last()?.classes.iter().zip(&mut final_sales) {
            for (&col, slot) in class.active[..class.life].iter().zip(sales) {
                let j = links.exit[usize::from(col)]?;

                if std::mem::replace(&mut ledger.charged[j], true) {
                    return None;
                }

                *slot = j as u16;
            }
        }

        Some(Self {
            start,
            periods,
            final_sales,
        })
    }
}
