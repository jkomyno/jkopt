//! List the allocations at each margin that can still fit under
//! a joint cost threshold. Taking the best matching allocation at
//! each neighbor independently can only underestimate its loss.

use super::{Budget, Edge, INF, N, Pattern, Row, prices};

const MAX_PROFILES: usize = 16_384;

struct Choice<'a> {
    other: usize,
    cap: usize,
    price: &'a Row,
    with_neighbor: Row,
}

struct List<'a> {
    entries: Vec<Choice<'a>>,
    suffix: Vec<Row>,
}

impl List<'_> {
    fn append(
        &self,
        i: usize,
        units: usize,
        room: i64,
        point: &mut Pattern,
        out: &mut Vec<Pattern>,
        budget: &mut Budget<'_>,
    ) -> Option<()> {
        // A zero remainder forces all other quantities to zero.
        // Their own prices are zero. The suffix test has charged
        // all the corresponding neighbor penalties already.
        if units == 0 {
            if out.len() == MAX_PROFILES {
                return None;
            }
            out.push(*point);
            return Some(());
        }
        let choice = &self.entries[i];
        let limit = units.min(choice.cap);
        budget.take(limit + 1)?;
        let prior = point.loss;
        for k in 0..=limit {
            let next = room - choice.with_neighbor[k];
            if self.suffix[i + 1][units - k] <= next {
                point.quantity[choice.other] = k as u8;
                point.loss = prior + choice.price[k];
                self.append(i + 1, units - k, next, point, out, budget)?;
            }
        }
        point.quantity[choice.other] = 0;
        point.loss = prior;
        Some(())
    }
}

pub(super) fn build(
    amounts: &[usize],
    edges: &[Edge],
    best: &[i64],
    slack: i64,
    out: &mut Vec<Pattern>,
    budget: &mut Budget<'_>,
) -> Option<[usize; N + 1]> {
    out.clear();
    let mut start = [0; N + 1];
    let mut list = List {
        entries: Vec::new(),
        suffix: Vec::new(),
    };
    for (i, &units) in amounts.iter().enumerate() {
        list.entries.clear();
        // Parallel edges are excluded, so these losses refer to
        // distinct neighbors. Charge them only for this local test.
        for edge in edges {
            if !edge.ends.contains(&i) {
                continue;
            }
            let side = usize::from(edge.ends[1] == i);
            let mut augmented = edge.price[side];
            for (v, &loss) in augmented[..=edge.cap].iter_mut().zip(&edge.tail[1 - side]) {
                *v = if loss == INF { INF } else { *v + loss };
            }
            list.entries.push(Choice {
                other: edge.ends[1 - side],
                cap: edge.cap,
                price: &edge.price[side],
                with_neighbor: augmented,
            });
        }
        budget.take((units + 1) * (units + 1) * list.entries.len())?;
        list.entries
            .sort_unstable_by_key(|e| e.with_neighbor[e.cap] / e.cap as i64);
        list.suffix.resize(list.entries.len() + 1, prices::EMPTY);
        list.suffix[list.entries.len()] = prices::EMPTY;
        for (j, a) in list.entries.iter().enumerate().rev() {
            list.suffix[j] = prices::extend(&list.suffix[j + 1], &a.with_neighbor, units, a.cap);
        }
        let limit = best[i] + slack;
        if list.suffix[0][units] > limit {
            return Some(start);
        }
        let mut point = Pattern {
            quantity: [0; N],
            loss: -best[i],
        };
        list.append(0, units, limit, &mut point, out, budget)?;
        out[start[i]..].sort_unstable_by_key(|p| p.loss);
        start[i + 1] = out.len();
    }
    Some(start)
}
