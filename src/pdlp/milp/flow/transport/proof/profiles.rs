//! List the allocations at each margin that can still fit under
//! a joint cost threshold. Taking the best matching allocation at
//! each neighbor independently can only underestimate its loss.

use super::{Budget, Edge, INF, N, Pattern, Tables, prices};

const MAX_PROFILES: usize = 16_384;

pub(super) enum Limit {
    Space,
    Work,
}

#[derive(Clone, Copy, Default)]
struct Choice<'a> {
    other: usize,
    price: &'a [i64],
    with_neighbor: &'a [i64],
}

struct Partial {
    loss: i64,
    used: u64,
    quantity: [u8; N],
}

struct List<'a> {
    entries: &'a [Choice<'a>],
    suffix: &'a [i64],
    width: usize,
}

impl List<'_> {
    fn append(
        &self,
        i: usize,
        units: usize,
        room: i64,
        point: &mut Partial,
        out: &mut Vec<Pattern>,
        budget: &mut Budget<'_>,
    ) -> Result<(), Limit> {
        // A zero remainder forces all other quantities to zero.
        // Their own prices are zero. The suffix test has charged
        // all the corresponding neighbor penalties already.
        if units == 0 {
            if out.len() == MAX_PROFILES {
                return Err(Limit::Space);
            }
            out.push(Pattern::new(point.loss, point.used, &point.quantity));
            return Ok(());
        }

        let choice = &self.entries[i];
        let limit = units.min(choice.price.len() - 1);
        budget.take(limit + 1).ok_or(Limit::Work)?;

        let prior = point.loss;

        for k in 0..=limit {
            let next = room - choice.with_neighbor[k];

            if self.suffix[(i + 1) * self.width + units - k] <= next {
                if k != 0 {
                    point.used |= 1 << choice.other;
                    point.quantity[choice.other] = k as u8;
                }
                point.loss = prior + choice.price[k];
                self.append(i + 1, units - k, next, point, out, budget)?;
            }
        }
        point.used &= !(1 << choice.other);
        point.loss = prior;
        Ok(())
    }
}

pub(super) fn build(
    amounts: &[usize],
    edges: &[Edge],
    best: &[i64],
    table: &mut Tables,
    slack: i64,
    out: &mut Vec<Pattern>,
    budget: &mut Budget<'_>,
) -> Result<[usize; N + 1], Limit> {
    out.clear();

    let mut start = [0; N + 1];
    let mut scratch = [Choice::default(); N];

    for (i, &units) in amounts.iter().enumerate() {
        let mut count = 0;

        // Parallel edges are excluded, so these losses refer to
        // distinct neighbors. Charge them only for this local test.
        for edge in edges {
            if !edge.ends.contains(&i) {
                continue;
            }
            let side = usize::from(edge.ends[1] == i);
            let from = edge.tails[1 - side];
            scratch[count] = Choice {
                other: edge.ends[1 - side],
                price: &table.prices[edge.prices(side)],
                with_neighbor: &table.tails[from..=from + edge.cap],
            };

            count += 1;
        }
        let entries = &mut scratch[..count];
        budget
            .take((units + 1) * (units + 1) * entries.len())
            .ok_or(Limit::Work)?;
        entries.sort_unstable_by_key(|e| {
            let cap = e.price.len() - 1;
            e.with_neighbor[cap] / cap as i64
        });
        // There are at most n-1 neighbors. The n scratch rows from
        // pricing also hold the terminal row for the empty suffix.
        let width = units + 1;
        let suffix = &mut table.rows[..(entries.len() + 1) * width];
        let last = &mut suffix[entries.len() * width..];
        last.fill(INF);
        last[0] = 0;

        for (j, a) in entries.iter().enumerate().rev() {
            let (left, right) = suffix.split_at_mut((j + 1) * width);
            prices::extend::<false>(&right[..width], a.with_neighbor, &mut left[j * width..]);
        }

        let limit = best[i] + slack;

        if suffix[units] > limit {
            return Ok(start);
        }

        let mut point = Partial {
            used: 0,
            quantity: [0; N],
            loss: -best[i],
        };
        List {
            entries,
            suffix,
            width,
        }
        .append(0, units, limit, &mut point, out, budget)?;
        out[start[i]..].sort_unstable_by_key(|p| p.loss);
        start[i + 1] = out.len();
    }

    Ok(start)
}
