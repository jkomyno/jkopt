//! Split each shipment price between its two ends. When an end
//! optimizes in isolation it may disagree with the other end about
//! quantities. Summing these independent minima is a lower bound
//! for *any* split that preserves every original lane cost.

use super::{Budget, Edge, INF, N, Tables};

// Min-plus convolution of a partial margin with one more lane.
// Ignore impossible terms explicitly since a split may be negative.
pub(super) fn extend(a: &[i64], b: &[i64], result: &mut [i64]) {
    result.fill(INF);
    for (j, &price) in a.iter().enumerate() {
        if price == INF {
            continue;
        }
        for (to, &charge) in result[j..].iter_mut().zip(b) {
            if charge != INF {
                *to = (*to).min(price + charge);
            }
        }
    }
}

// Combine the already updated prefix and the untouched suffix to
// price every way the other lanes could fill the remaining margin.
fn excluding(a: &[i64], b: &[i64], cap: usize) -> [i64; N] {
    let mut out = [INF; N];
    for (units, slot) in out[..=cap].iter_mut().enumerate() {
        let count = a.len() - units;
        for (&left, &right) in a.iter().zip(b[..count].iter().rev()) {
            if left != INF && right != INF {
                *slot = (*slot).min(left + right);
            }
        }
    }
    out
}

impl Tables {
    fn clear(&mut self) {
        for row in self.rows.chunks_exact_mut(self.width) {
            row.fill(INF);
            row[0] = 0;
        }
    }
    fn suffix(&mut self, edges: &[Edge], amounts: &[usize]) {
        self.clear();
        for edge in edges.iter().rev() {
            for (s, i) in edge.ends.into_iter().enumerate() {
                let a = &mut self.rows[i * self.width..][..=amounts[i]];
                let b = &mut self.tails[edge.tails[s]..][..a.len()];
                b.copy_from_slice(a);
                extend(b, &self.prices[edge.prices(s)], a);
            }
        }
    }
    fn excluding(&self, edge: &Edge, s: usize, amounts: &[usize]) -> [i64; N] {
        let i = edge.ends[s];
        let before = &self.rows[i * self.width..][..=amounts[i]];
        excluding(before, &self.tails[edge.tails[s]..], edge.cap)
    }
    fn advance(&mut self, edge: &Edge, s: usize, amounts: &[usize]) {
        let i = edge.ends[s];
        let row = &mut self.rows[i * self.width..][..=amounts[i]];
        let mut next = [0; N];
        let next = &mut next[..row.len()];
        extend(row, &self.prices[edge.prices(s)], next);
        row.copy_from_slice(next);
    }
    fn total(&self, amounts: &[usize]) -> Option<i64> {
        let mut total = 0;
        for (i, &n) in amounts.iter().enumerate() {
            let v = self.rows[i * self.width + n];
            if v == INF {
                return None;
            }
            total += v;
        }
        Some(total)
    }
}

pub(super) fn price(
    edges: &mut [Edge],
    amounts: &[usize],
    table: &mut Tables,
    budget: &mut Budget<'_>,
) -> Option<(i64, [i64; N])> {
    let cells = edges
        .iter()
        .map(|e| (e.cap + 1) * (2 + amounts[e.ends[0]] + amounts[e.ends[1]]))
        .sum::<usize>();
    let mut previous = None;
    for _ in 0..24 {
        budget.take(3 * cells)?;
        table.suffix(edges, amounts);
        table.clear();
        for edge in &*edges {
            let a = table.excluding(edge, 0, amounts);
            let b = table.excluding(edge, 1, amounts);
            for k in 0..=edge.cap {
                // Equalize the two changes relative to sending zero.
                // Clipping an impossible alternative affects the
                // suggestion only. The complementary charge is exact.
                let difference = |r: &[i64; N]| (r[k] - r[0]).clamp(-(1 << 38), 1 << 38);
                let cost = edge.cost(k);
                let share = (cost + difference(&b) - difference(&a)) / 2;
                table.prices[edge.shares + k] = share;
                table.prices[edge.shares + edge.cap + 1 + k] = cost - share;
            }
            for s in 0..2 {
                table.advance(edge, s, amounts);
            }
        }
        let lower = table.total(amounts)?;
        if previous == Some(lower) {
            break;
        }
        previous = Some(lower);
        edges.reverse();
    }

    budget.take(3 * cells)?;
    table.suffix(edges, amounts);
    let lower = table.total(amounts)?;
    let mut minima = [0; N];
    for (i, &q) in amounts.iter().enumerate() {
        minima[i] = table.rows[i * table.width + q];
    }
    table.clear();
    for edge in edges {
        for (s, i) in edge.ends.into_iter().enumerate() {
            // The opposite end pays its share plus the loss here.
            // Adding both shares gives the original lane cost, so
            // we can store this sum directly in the old suffix.
            let cost = table.excluding(edge, s, amounts);
            for (k, &v) in cost[..=edge.cap].iter().enumerate() {
                table.tails[edge.tails[s] + k] = if v == INF {
                    INF
                } else {
                    v + edge.cost(k) - minima[i]
                };
            }
            table.advance(edge, s, amounts);
        }
    }
    Some((lower, minima))
}
