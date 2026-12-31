//! Bound a choice of admissions by relaxing the placement rows.
//! A cheap assignment can force one of two precedences. Search only
//! those disjunctions, then check every omitted row on the witness.

use super::{Incumbent, MAX, Problem};
use crate::pdlp::milp::candidate;

const N: usize = 16;
const INF: i64 = i64::MAX / 4;

#[derive(Clone, Copy, Debug, Default)]
struct Window {
    lo: i64,
    hi: i64,
}

#[derive(Clone, Copy, Debug)]
struct Order {
    from: usize,
    to: usize,
    gap: i64,
    control: usize,
    on: bool,
}

impl Order {
    fn holds(self, w: &[Window; N]) -> bool {
        w[self.from].lo + self.gap <= w[self.to].lo
    }

    fn room(self, w: &[Window; N]) -> i64 {
        w[self.to].hi - w[self.from].lo - self.gap
    }

    fn enforce(self, w: &mut [Window; N]) -> bool {
        let l = w[self.from].lo + self.gap;
        let h = w[self.to].hi - self.gap;
        let changed = l > w[self.to].lo || h < w[self.from].hi;
        w[self.to].lo = w[self.to].lo.max(l);
        w[self.from].hi = w[self.from].hi.min(h);

        changed
    }
}

#[derive(Clone, Copy)]
struct Choice {
    needs: u16,
    orders: [Order; 2],
}

#[derive(Clone, Copy)]
enum Column {
    Time(usize),
    Paid(usize),
    Gate(Option<Order>),
}

struct Search<'a> {
    choices: &'a [Choice],
    initial: [Window; N],
    prices: &'a [i64],
    best: i64,
    lost: u16,
    dates: [Window; N],
    work: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Search<'_> {
    // At most 64 choices. Each branch commits one of them. A direction
    // that no longer fits can never fit after more bounds are tightened.
    // Once every pair accepts the vector of earliest dates, it is itself
    // a witness, even if some directions were never fixed.
    fn place(&mut self, lost: u16, fixed: [u64; 2], w: &mut [Window; N]) -> Option<bool> {
        loop {
            self.work = self.work.checked_sub(self.choices.len())?;

            if (self.stop)() {
                return None;
            }

            let mut split = None;
            let mut slack = i64::MAX;
            let mut changed = false;

            for (i, pair) in self.choices.iter().enumerate() {
                if pair.needs & lost != 0 {
                    continue;
                }

                let bit = 1u64 << i;
                let [a, b] = pair.orders;
                let left = a.room(w);
                let right = b.room(w);
                let first = left >= 0 && bit & fixed[1] == 0;
                let second = right >= 0 && bit & fixed[0] == 0;

                match (first, second) {
                    (false, false) => return Some(false),
                    (true, false) => changed |= a.enforce(w),
                    (false, true) => changed |= b.enforce(w),
                    (true, true) if left.max(right) < slack && !a.holds(w) && !b.holds(w) => {
                        split = Some((bit, usize::from(left < right)));
                        slack = left.max(right);
                    }
                    _ => {}
                }
            }
            if changed {
                continue;
            }

            let Some((bit, side)) = split else {
                return Some(true);
            };

            let mut child = fixed;
            child[side] |= bit;
            let mut probe = *w;

            if self.place(lost, child, &mut probe)? {
                *w = probe;
                return Some(true);
            }
            child = fixed;
            child[side ^ 1] |= bit;
            return self.place(lost, child, w);
        }
    }

    // If every pair of active dates must be separated, sort them
    // conceptually and join consecutive dates by a path. Root the
    // path at the date with the smallest incident minimum. Every
    // other date needs at least its own minimum on the edge toward
    // the root. These edges are distinct, even with asymmetric gaps.
    fn crowded(&self, lost: u16) -> bool {
        let mut neighbors = [0u16; N];
        let mut least = [INF; N];
        let mut active = 0u16;

        for pair in self.choices {
            let [a, b] = pair.orders;

            if pair.needs & lost != 0 || a.from != b.to || a.to != b.from {
                continue;
            }

            let gap = a.gap.min(b.gap);

            for edge in [a, b] {
                neighbors[edge.from] |= 1 << edge.to;
                least[edge.from] = least[edge.from].min(gap);
                active |= 1 << edge.from;
            }
        }

        let mut span = 0;
        let mut root = INF;
        let (mut lo, mut hi) = (INF, -INF);

        for (i, &minimum) in least.iter().enumerate() {
            if minimum == INF {
                continue;
            }

            if neighbors[i] | (1 << i) != active {
                return false;
            }

            span += minimum;
            root = root.min(minimum);
            lo = lo.min(self.initial[i].lo);
            hi = hi.max(self.initial[i].hi);
        }
        active != 0 && span - root > hi - lo
    }

    // Visit subsets in increasing index order. Once a placement fits,
    // declining more jobs can only make it dearer.
    fn visit(&mut self, first: usize, lost: u16, cost: i64) -> Option<()> {
        let mut w = self.initial;
        self.work = self.work.checked_sub(self.choices.len())?;

        if (self.stop)() {
            return None;
        }
        if !self.crowded(lost) && self.place(lost, [0; 2], &mut w)? {
            self.best = cost;
            self.lost = lost;
            self.dates = w;
            return Some(());
        }
        for j in first..self.prices.len() {
            let price = cost + self.prices[j];

            if price >= self.best {
                break;
            }
            self.visit(j + 1, lost | (1 << j), price)?;
        }
        Some(())
    }
}

// Require an integral row side. A missing or unsuitable side only
// weakens the relaxation. Both endpoints are supported for windows.
fn small(v: f64) -> bool {
    v.abs() <= MAX as f64 && v.fract() == 0.
}

fn side(p: &Problem, i: usize) -> Option<(i64, i64)> {
    let b = p.row_bounds();
    let (lo, hi) = (b.lower()[i], b.upper()[i]);

    if small(hi) {
        Some((1, hi as i64))
    } else if small(lo) {
        Some((-1, -(lo as i64)))
    } else {
        None
    }
}

fn order(p: &Problem, cols: &[Column], i: usize) -> Option<Order> {
    let (js, a) = p.constraints().row(i);

    if js.len() != 3 {
        return None;
    }

    let (s, rhs) = side(p, i)?;
    let (mut from, mut to, mut gate) = (None, None, None);

    for (&j, &v) in js.iter().zip(a) {
        let v = s as f64 * v;

        match cols[j as usize] {
            Column::Time(k) if v == 1. => from = Some(k),
            Column::Time(k) if v == -1. => to = Some(k),
            Column::Gate(_) if small(v) && v != 0. => gate = Some((j as usize, v as i64)),
            _ => return None,
        }
    }
    let (control, weight) = gate?;
    let gap = weight.max(0) - rhs;

    if gap <= 0 {
        return None;
    }

    Some(Order {
        from: from?,
        to: to?,
        gap,
        control,
        on: weight > 0,
    })
}

// Fix the prices in this row at their cheapest values and both gates
// at their inactive values. A violation implies that at least one of
// the two gates must switch on while all these prices stay fixed.
fn choice(p: &Problem, cols: &[Column], i: usize) -> Option<Choice> {
    let (js, a) = p.constraints().row(i);

    if js.len() < 2 || js.len() > N + 2 {
        return None;
    }

    let (s, rhs) = side(p, i)?;
    let mut needs = 0;
    let mut gates = [None; 2];
    let mut next = gates.iter_mut();
    let mut value = 0;

    for (&j, &v) in js.iter().zip(a) {
        if !small(v) {
            return None;
        }

        let j = j as usize;
        let set = match cols[j] {
            Column::Paid(k) => {
                needs |= 1 << k;
                p.sense().sign() * p.objective()[j] < 0.
            }
            Column::Gate(Some(gate)) => {
                *next.next()? = Some(gate);
                !gate.on
            }
            _ => return None,
        };

        if set {
            value += s * v as i64;
        }
    }

    if value <= rhs {
        return None;
    }

    Some(Choice {
        needs,
        orders: [gates[0]?, gates[1]?],
    })
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let n = p.num_vars();
    let m = p.num_rows();

    if !(2..=N).contains(&n.checked_sub(ids.len())?)
        || n > 512
        || m > 1024
        || !small(p.offset())
        || stop()
    {
        return None;
    }
    let sign = p.sense().sign();
    let vars = p.var_bounds();
    let mut jobs = [0usize; N];
    let mut count = 0;
    let mut base = (sign * p.offset()) as i64;

    for &j in ids {
        let c = sign * p.objective()[j];

        if vars.lower()[j] != 0. || vars.upper()[j] != 1. || !small(c) {
            return None;
        }

        if c != 0. {
            *jobs.get_mut(count)? = j;
            count += 1;
            base += (c as i64).min(0);
        }
    }

    if count == 0
        || p.objective().iter().filter(|&&c| c != 0.).count() != count
        || !(0..m).any(|i| p.constraints().row(i).0.len() == 3)
    {
        return None;
    }
    let jobs = &mut jobs[..count];
    jobs.sort_unstable_by_key(|&j| p.objective()[j].abs() as i64);
    let mut prices = [0; N];

    let mut cols = vec![Column::Time(0); n];

    for &j in ids {
        if !matches!(cols[j], Column::Time(_)) {
            return None;
        }
        cols[j] = Column::Gate(None);
    }

    for (k, &j) in jobs.iter().enumerate() {
        cols[j] = Column::Paid(k);
        prices[k] = p.objective()[j].abs() as i64;
    }

    let mut initial = [Window::default(); N];
    let mut used = 0;

    for (j, t) in cols.iter_mut().enumerate() {
        if matches!(t, Column::Time(_)) {
            let w = initial.get_mut(used)?;
            let (l, h) = (vars.lower()[j], vars.upper()[j]);
            w.lo = if small(l) { l as i64 } else { -INF };
            w.hi = if small(h) { h as i64 } else { INF };
            *t = Column::Time(used);
            used += 1;
        }
    }

    let mut gates = 0;

    for i in 0..m {
        let (js, a) = p.constraints().row(i);

        if let ([j], [v]) = (js, a)
            && let Column::Time(k) = cols[*j as usize]
            && v.abs() == 1.
        {
            let b = p.row_bounds();
            let (l, h) = if *v > 0. {
                (b.lower()[i], b.upper()[i])
            } else {
                (-b.upper()[i], -b.lower()[i])
            };

            if small(l) {
                initial[k].lo = initial[k].lo.max(l as i64);
            }

            if small(h) {
                initial[k].hi = initial[k].hi.min(h as i64);
            }
        } else if let Some(arc) = order(p, &cols, i) {
            cols[arc.control] = Column::Gate(Some(arc));
            gates += 1;
        }
    }

    if gates < 2
        || initial[..used]
            .iter()
            .any(|w| w.lo == -INF || w.hi == INF || w.lo > w.hi)
    {
        return None;
    }
    let mut choices = Vec::with_capacity((gates / 2).min(64));

    for i in 0..m {
        if let Some(pair) = choice(p, &cols, i) {
            if choices.len() == 64 {
                return None;
            }
            choices.push(pair);
        }
    }
    if choices.is_empty() {
        return None;
    }

    let mut search = Search {
        choices: &choices,
        initial,
        prices: &prices[..count],
        best: i64::MAX,
        lost: 0,
        dates: initial,
        work: 4_000_000,
        stop: &stop,
    };
    search.visit(0, 0, 0)?;

    if search.best == i64::MAX || stop() {
        return None;
    }

    let mut x = vec![0.; n];

    for (j, col) in cols.iter().enumerate() {
        x[j] = match *col {
            Column::Time(k) => search.dates[k].lo as f64,
            Column::Paid(k) => {
                f64::from((sign * p.objective()[j] < 0.) ^ (search.lost & (1 << k) != 0))
            }
            Column::Gate(g) => f64::from(g.is_some_and(|o| !o.on)),
        };
    }

    for pair in &choices {
        if pair.needs & search.lost == 0 {
            let arc = pair.orders.iter().find(|a| a.holds(&search.dates))?;
            x[arc.control] = f64::from(arc.on);
        }
    }

    let point = candidate(p, x, ids, 0.)?;
    (point.violation == 0. && sign * point.objective == (base + search.best) as f64)
        .then_some(point)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alternative_orders_match_every_date_and_admission_on_tiny_windows() {
        // All four window starts fit by time six. Vary order gaps, allowed
        // windows, interactions and prices independently. Compare with
        // directly enumerating every integral assignment. Positive integer
        // gaps admit integral earliest dates in every feasible order.
        let mut draw = crate::pdlp::milp::random_index(245_189);

        for _ in 0..256 {
            let mut initial = [Window::default(); N];
            let mut choices = Vec::new();
            let mut weights = [0; 4];

            for i in 0..4 {
                let lo = draw(4) as i64;
                initial[i] = Window {
                    lo,
                    hi: lo + draw(4) as i64,
                };

                weights[i] = 1 + draw(6) as i64;

                for j in 0..i {
                    if draw(5) == 0 {
                        continue;
                    }

                    let mut arc = |from, to| Order {
                        from,
                        to,
                        control: 0,
                        on: true,
                        gap: 1 + draw(4) as i64,
                    };
                    choices.push(Choice {
                        needs: (1 << i) | (1 << j),
                        orders: [arc(i, j), arc(j, i)],
                    });
                }
            }

            weights.sort_unstable();

            let mut best = i64::MAX;

            for mut code in 0..5usize.pow(4) {
                let mut lost = 0;
                let mut cost = 0;
                let mut dates = initial;

                for i in 0..4 {
                    let digit = code % 5;
                    code /= 5;

                    if digit == 4 {
                        lost |= 1 << i;
                        cost += weights[i];
                    } else {
                        dates[i].lo += digit as i64;
                    }
                }

                if cost < best
                    && dates.iter().all(|w| w.lo <= w.hi)
                    && choices
                        .iter()
                        .all(|c| c.needs & lost != 0 || c.orders.iter().any(|o| o.holds(&dates)))
                {
                    best = cost;
                }
            }

            let mut t = Search {
                choices: &choices,
                initial,
                prices: &weights,
                best: i64::MAX,
                lost: 0,
                dates: initial,
                work: 50_000,
                stop: &|| false,
            };
            t.visit(0, 0, 0).unwrap();
            assert_eq!(t.best, best);
            assert!(
                choices
                    .iter()
                    .all(|c| c.needs & t.lost != 0 || c.orders.iter().any(|o| o.holds(&t.dates)))
            );
            t.stop = &|| true;
            assert!(t.visit(0, 0, 0).is_none());
        }
    }
}
