//! Price the remaining blocks separately for each shared resource.
//! Each one-dimensional minimum allows all the combinations feasible
//! for the full model. Their maximum is a lower bound, even though
//! some of the blocks pay for several resources at once.

use super::{INF, LINKS, Plan};

const MAX: usize = 64;

struct Tail<'a> {
    plans: &'a [Vec<Plan>],
    table: Vec<u16>,
    base: [i64; MAX + 1],
    step: i64,
    offset: [usize; LINKS],
    span: usize,
    choices: [u16; MAX],
    winner: [u16; MAX],
    best: i64,
    work: usize,
    stop: &'a dyn Fn() -> bool,
}

impl Tail<'_> {
    fn bound(&self, i: usize, room: [usize; LINKS]) -> i64 {
        let at = i * self.span;
        let mut price = 0;

        for (r, q) in room.into_iter().enumerate() {
            price = price.max(self.table[at + self.offset[r] + q]);
        }
        if price == u16::MAX {
            INF
        } else {
            self.base[i] + i64::from(price) * self.step
        }
    }

    fn visit(&mut self, i: usize, room: [usize; LINKS], cost: i64, lower: i64) -> Option<()> {
        if lower >= self.best {
            return Some(());
        }
        if i == self.plans.len() {
            self.best = cost;
            self.winner[..i].copy_from_slice(&self.choices[..i]);
            return Some(());
        }
        let list = &self.plans[i];

        // First try to attain the inherited bound. A successful
        // completion prices the whole subtree, independent of order.
        for tight in [true, false] {
            self.work = self.work.checked_sub(list.len())?;

            if self.work % 1024 < list.len() && (self.stop)() {
                return None;
            }

            for (j, p) in list.iter().enumerate() {
                if p.usage.iter().zip(room).any(|(&q, v)| q as usize > v) {
                    continue;
                }

                let next = std::array::from_fn(|r| room[r] - p.usage[r] as usize);
                let value = cost + p.cost;
                let bound = value + self.bound(i + 1, next);

                if (bound == lower) != tight || bound >= self.best {
                    continue;
                }
                self.choices[i] = j as u16;
                self.visit(i + 1, next, value, bound)?;

                if lower >= self.best {
                    return Some(());
                }
            }
        }
        Some(())
    }
}

pub(super) fn best(
    plans: &[Vec<Plan>],
    shape: [usize; LINKS],
    lower: [usize; LINKS],
    budget: usize,
    stop: &impl Fn() -> bool,
) -> Option<(i64, [u16; MAX])> {
    let span = shape.iter().sum::<usize>();
    let size = shape.into_iter().fold(1usize, usize::saturating_mul);

    if plans.len() > MAX || span * 2 >= size || span * (plans.len() + 1) > 1_000_000 || stop() {
        return None;
    }
    let count = plans.iter().map(Vec::len).sum::<usize>();
    let remaining = budget.checked_sub(span.checked_mul(count)?)?;
    let work = (size.saturating_mul(count) / 4)
        .clamp(4096, 1_000_000)
        .min(remaining);

    if work < count {
        return None;
    }

    let offset = [0, shape[0], shape[0] + shape[1]];

    // Every combination pays at least the minimum cost of each
    // block. Keep only the excess in a table, reserving u16::MAX
    // for impossibility. For a wide range, round each excess down
    // to the nearest step. Only the bound uses the rounded values.
    let mut base = [0; MAX + 1];
    let mut range = 0;

    for (i, list) in plans.iter().enumerate().rev() {
        let low = list.iter().map(|p| p.cost).min()?;
        base[i] = base[i + 1] + low;
        range += list.iter().map(|p| p.cost).max()? - low;
    }

    let limit = i64::from(u16::MAX - 1);
    let step = ((range + limit - 1) / limit).max(1);

    let mut table = vec![u16::MAX; (plans.len() + 1) * span];
    let room = shape.map(|n| n - 1);

    // At the end every capacity must be respected and every minimum
    // met. The table index is the remaining capacity on that axis.
    for r in 0..LINKS {
        let start = span * plans.len() + offset[r];
        table[start..start + shape[r] - lower[r]].fill(0);
    }

    for (i, list) in plans.iter().enumerate().rev() {
        if stop() {
            return None;
        }

        let (before, after) = table.split_at_mut((i + 1) * span);
        let low = base[i] - base[i + 1];

        for (r, &width) in shape.iter().enumerate() {
            let at = offset[r];
            let out = &mut before[i * span + at..i * span + at + width];

            for plan in list {
                let use_r = plan.usage[r] as usize;

                if use_r < width {
                    let excess = ((plan.cost - low) / step) as u16;

                    for (dst, &v) in out[use_r..].iter_mut().zip(&after[at..]) {
                        *dst = (*dst).min(v.saturating_add(excess));
                    }
                }
            }
        }
    }

    let mut tail = Tail {
        plans,
        table,
        base,
        step,
        offset,
        span,
        choices: [0; MAX],
        winner: [0; MAX],
        best: INF / 2,
        work,
        stop,
    };
    tail.visit(0, room, 0, tail.bound(0, room))?;
    (tail.best < INF / 2 && !stop()).then_some((tail.best, tail.winner))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::random_index;

    fn evaluate(
        plans: &[Vec<Plan>],
        indices: &[u16],
        shape: [usize; LINKS],
        lo: [usize; LINKS],
    ) -> Option<i64> {
        let mut usage = [0; LINKS];
        let mut value = 0;

        for (list, &pick) in plans.iter().zip(indices) {
            let p = list[usize::from(pick)];
            value += p.cost;

            for (v, w) in usage.iter_mut().zip(p.usage) {
                *v += w as usize;
            }
        }

        (0..LINKS)
            .all(|r| (lo[r]..shape[r]).contains(&usage[r]))
            .then_some(value)
    }

    #[test]
    fn separate_prices_and_joint_decisions_match_an_exhaustive_grid() {
        let mut draw = random_index(484857);
        let mut feasible = 0;

        // Include excesses larger than one cell, and mixed signs
        // where a rounded tie hides different true costs.
        for trial in 0..4096 {
            let scale = if trial < 2048 { 1 } else { 1_000_003 };
            let shape = std::array::from_fn(|_| 4 + draw(5));
            let lo = shape.map(&mut draw);
            let plans = (0..4)
                .map(|_| {
                    (0..4)
                        .map(|code| Plan {
                            cost: (draw(51) as i64 - 25) * scale + code as i64,
                            usage: std::array::from_fn(|_| draw(4) as i64),
                            code,
                        })
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();

            let expected = (0..256_u16)
                .filter_map(|word| {
                    let indices: [u16; 4] = std::array::from_fn(|k| (word >> (2 * k)) & 3);
                    evaluate(&plans, &indices, shape, lo)
                })
                .min();

            let answer = best(&plans, shape, lo, 100000, &|| false);
            assert_eq!(answer.map(|p| p.0), expected);

            if let Some((cost, picks)) = answer {
                assert_eq!(evaluate(&plans, &picks, shape, lo), Some(cost));
                feasible += 1;
            }
        }
        assert!((1..4096).contains(&feasible));
    }

    #[test]
    fn interruption_does_not_certify_an_unfinished_combination() {
        let plans = vec![
            vec![Plan {
                cost: -1,
                code: 0,
                usage: [1; 3]
            }];
            8
        ];

        let calls = std::cell::Cell::new(0);
        let stop = || {
            calls.set(calls.get() + 1);
            calls.get() > 4
        };
        assert!(best(&plans, [10; 3], [0; 3], 100000, &stop).is_none());
        assert_eq!(
            best(&plans, [10; 3], [0; 3], 100000, &|| false).unwrap().0,
            -8
        );
    }
}
