//! Split each shipment price between its two ends. When an end
//! optimizes in isolation it may disagree with the other end about
//! quantities. Summing these independent minima is a lower bound
//! for *any* split that preserves every original lane cost.

use super::{Budget, Edge, INF, N, Row};

// Min-plus convolution of a partial margin with one more lane.
// Ignore impossible terms explicitly since a split may be negative.
pub(super) fn extend(a: &Row, b: &Row, total: usize, cap: usize) -> Row {
    let mut result = [INF; N];
    for (j, &price) in a[..=total].iter().enumerate() {
        if price == INF {
            continue;
        }
        let count = cap.min(total - j) + 1;
        for (to, &charge) in result[j..j + count].iter_mut().zip(b) {
            if charge != INF {
                *to = (*to).min(price + charge);
            }
        }
    }
    result
}

pub(super) const EMPTY: Row = {
    let mut x = [INF; N];
    x[0] = 0;
    x
};

// Combine the already updated prefix and the untouched suffix to
// price every way the other lanes could fill the remaining margin.
fn excluding(a: &Row, b: &Row, total: usize, cap: usize) -> Row {
    let mut out = [INF; N];
    for (units, slot) in out[..=cap].iter_mut().enumerate() {
        let needed = total - units;
        for (&left, &right) in a.iter().zip(b[..=needed].iter().rev()) {
            if left != INF && right != INF {
                *slot = (*slot).min(left + right);
            }
        }
    }
    out
}

fn suffix(edges: &mut [Edge], amounts: &[usize], table: &mut [Row]) {
    table.fill(EMPTY);
    for edge in edges.iter_mut().rev() {
        for (s, i) in edge.ends.into_iter().enumerate() {
            edge.tail[s] = table[i];
            table[i] = extend(&table[i], &edge.price[s], amounts[i], edge.cap);
        }
    }
}

fn total(table: &[Row], amounts: &[usize]) -> Option<i64> {
    let mut bound = 0;
    for (row, &q) in table.iter().zip(amounts) {
        if row[q] == INF {
            return None;
        }
        bound += row[q];
    }
    Some(bound)
}

pub(super) fn price(
    edges: &mut [Edge],
    amounts: &[usize],
    budget: &mut Budget<'_>,
) -> Option<(i64, Vec<i64>)> {
    let mut table = vec![EMPTY; amounts.len()];
    let cells = edges
        .iter()
        .map(|e| (e.cap + 1) * (2 + amounts[e.ends[0]] + amounts[e.ends[1]]))
        .sum::<usize>();
    let mut previous = None;
    for _ in 0..24 {
        budget.take(3 * cells)?;
        suffix(edges, amounts, &mut table);
        table.fill(EMPTY);
        for edge in &mut *edges {
            let [u, v] = edge.ends;
            let a = excluding(&table[u], &edge.tail[0], amounts[u], edge.cap);
            let b = excluding(&table[v], &edge.tail[1], amounts[v], edge.cap);
            for k in 0..=edge.cap {
                // Equalize the two changes relative to sending zero.
                // Clipping an impossible alternative affects the
                // suggestion only. The complementary charge is exact.
                let difference = |r: &Row| (r[k] - r[0]).clamp(-(1 << 38), 1 << 38);
                let cost = edge.cost(k);
                let share = (cost + difference(&b) - difference(&a)) / 2;
                edge.price[0][k] = share;
                edge.price[1][k] = cost - share;
            }
            for (s, i) in edge.ends.into_iter().enumerate() {
                table[i] = extend(&table[i], &edge.price[s], amounts[i], edge.cap);
            }
        }
        let lower = total(&table, amounts)?;
        if previous == Some(lower) {
            break;
        }
        previous = Some(lower);
        edges.reverse();
    }

    // Freeze the split. Recompute the minima and replace each
    // suffix with the exact loss of imposing one lane quantity.
    budget.take(3 * cells)?;
    suffix(edges, amounts, &mut table);
    let lower = total(&table, amounts)?;
    let minima = table
        .iter()
        .zip(amounts)
        .map(|(r, &q)| r[q])
        .collect::<Vec<_>>();
    table.fill(EMPTY);
    for edge in edges {
        for (s, i) in edge.ends.into_iter().enumerate() {
            let mut cost = excluding(&table[i], &edge.tail[s], amounts[i], edge.cap);
            for (k, v) in cost[..=edge.cap].iter_mut().enumerate() {
                if *v != INF {
                    *v += edge.price[s][k] - minima[i];
                    debug_assert!(*v >= 0);
                }
            }
            table[i] = extend(&table[i], &edge.price[s], amounts[i], edge.cap);
            edge.tail[s] = cost;
        }
    }
    Some((lower, minima))
}
