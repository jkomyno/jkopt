//! Split each shipment price between its two ends. When an end
//! optimizes in isolation it may disagree with the other end about
//! quantities. Summing these independent minima is a lower bound
//! for *any* split that preserves every original lane cost.

use super::{Budget, Edge, INF, N, Tables};

// Min-plus convolution of a partial margin with one more lane.
// The pricing passes have finite lane prices, while the final
// neighbor penalties can include impossible quantities.
pub(super) fn extend<const FINITE: bool>(a: &[i64], b: &[i64], result: &mut [i64]) {
    result.fill(INF);

    for (j, &price) in a.iter().enumerate() {
        if price == INF {
            continue;
        }

        for (to, &charge) in result[j..].iter_mut().zip(b) {
            if FINITE || charge != INF {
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
            *slot = (*slot).min(left + right);
        }

        // Every finite sum has magnitude below INF/2. With one or
        // two impossible terms the sum fits and stays above INF/2,
        // even in the presence of negative lane prices.
        if *slot >= INF / 2 {
            *slot = INF;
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

    // When the next pass runs in reverse order, its untouched
    // suffix is the updated prefix of this pass. Store that prefix
    // over the suffix as soon as the old one has been read.
    fn advance(&mut self, edge: &Edge, amounts: &[usize]) {
        for (s, i) in edge.ends.into_iter().enumerate() {
            let row = &mut self.rows[i * self.width..][..=amounts[i]];
            let prefix = &mut self.tails[edge.tails[s]..][..row.len()];
            prefix.copy_from_slice(row);
            extend::<true>(prefix, &self.prices[edge.prices(s)], row);
        }
    }

    fn excluding(&self, edge: &Edge, s: usize, amounts: &[usize]) -> [i64; N] {
        let i = edge.ends[s];
        let before = &self.rows[i * self.width..][..=amounts[i]];
        excluding(before, &self.tails[edge.tails[s]..], edge.cap)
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
    budget.take(cells)?;
    table.clear();

    for edge in edges.iter().rev() {
        table.advance(edge, amounts);
    }

    let mut previous = None;
    let mut pair = 0;

    for pass in 1..=24 {
        budget.take(2 * cells)?;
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
            table.advance(edge, amounts);
        }
        edges.reverse();

        let lower = table.total(amounts)?;

        if previous == Some(lower) {
            break;
        }
        if pass % 2 == 0 {
            // Compare whole forward/backward pairs after the first
            // two pairs. A small gain suggests trying to match now.
            // Every attempted allocation is priced again below.
            if pass >= 6 && lower - pair <= lower.abs() / 1024 {
                break;
            }
            pair = lower;
        }

        previous = Some(lower);
    }

    budget.take(2 * cells)?;

    let lower = table.total(amounts)?;
    let mut minima = [0; N];

    for (i, &q) in amounts.iter().enumerate() {
        minima[i] = table.rows[i * table.width + q];
    }

    table.clear();

    for edge in edges {
        let costs = [
            table.excluding(edge, 0, amounts),
            table.excluding(edge, 1, amounts),
        ];
        table.advance(edge, amounts);

        for (s, i) in edge.ends.into_iter().enumerate() {
            // The opposite end pays its share plus the loss here.
            // Adding both shares gives the original lane cost, so
            // we can store this sum directly in the old suffix.
            for (k, &v) in costs[s][..=edge.cap].iter().enumerate() {
                table.tails[edge.tails[s] + k] = if v == INF {
                    INF
                } else {
                    v + edge.cost(k) - minima[i]
                };
            }
        }
    }

    Some((lower, minima))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unavailable_prefixes_stay_unavailable_with_credits() {
        let low = -(1 << 44);
        let blank = [INF, INF, INF, INF];
        assert_eq!(
            &excluding(&[0, low, INF, INF], &[0, INF, INF, INF], 3)[..4],
            &[INF, INF, low, 0]
        );
        assert_eq!(&excluding(&blank, &[0, low, INF, INF], 3)[..4], &blank);

        for size in 1..=N {
            let a = (0..size)
                .map(|k| if k % 4 == 0 { INF } else { low + k as i64 })
                .collect::<Vec<_>>();

            let b = (0..size).map(|k| (k as i64 - 3) * 20).collect::<Vec<_>>();

            let mut plain = vec![INF; size];

            let mut priced = vec![INF; size];
            extend::<false>(&a, &b, &mut plain);
            extend::<true>(&a, &b, &mut priced);
            assert_eq!(plain, priced);
            let opposite = excluding(&a, &b, size - 1);

            plain.reverse();
            assert_eq!(&opposite[..size], plain);
        }
    }
}
