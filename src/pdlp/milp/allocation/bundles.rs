//! Branch on the owner of each item after threshold matching has
//! failed. Each suffix bounds the utility available to one person,
//! everyone else, and the group as a whole. A failed or interrupted
//! search supplies no certificate.

use super::Choice;
use std::cmp::Reverse;

const ITEMS: usize = 64;
const FREE: u8 = u8::MAX;

#[derive(Clone, Copy)]
struct Item<const K: usize> {
    index: usize,
    value: [u64; K],
    total: u64,
    weighted: u64,
    each: [u64; K],
    other: [u64; K],
    top: [u64; K],
}

struct Search<const K: usize> {
    items: [Item<K>; ITEMS],
    count: usize,
    people: usize,
    weights: [u64; K],
    weight_sum: u64,
    upper: u64,
    score: [u64; K],
    path: [u8; ITEMS],
    best: u64,
    owner: [u8; ITEMS],
    left: usize,
}

impl<const K: usize> Search<K> {
    fn prepare(&mut self, preferences: &[&[Choice]]) {
        let n = self.people;
        let items = &mut self.items[..self.count];

        for (r, &choices) in preferences.iter().enumerate() {
            for c in choices {
                let v = &mut items[c.item()].value[r];
                *v = (*v).max(c.value());
            }
        }

        // Emphasize recipients with fewer opportunities. Any positive
        // weights give a valid bound. Limit their ratio so even the
        // weighted sum of 64 items worth 10^9 each fits in u64.
        let mut totals = [0; K];

        for x in items.iter() {
            for (s, v) in totals.iter_mut().zip(x.value) {
                *s += v;
            }
        }

        let max = *totals[..n].iter().max().unwrap();

        for (w, &s) in self.weights[..n].iter_mut().zip(&totals) {
            let ratio = (32 * max / s.max(1)).min(256);
            *w = (ratio * ratio / 64).max(1);
            self.weight_sum += *w;
        }

        for (i, x) in items.iter_mut().enumerate() {
            x.index = i;
            x.total = *x.value[..n].iter().max().unwrap();
            x.weighted = x
                .value
                .iter()
                .zip(&self.weights)
                .map(|(v, w)| v * w)
                .max()
                .unwrap();
        }

        items.sort_unstable_by_key(|x| Reverse((x.weighted, x.total)));

        // Give each remaining item to the member of each group who
        // values it most. Excluding one person only changes a unique
        // highest bid, in which case the second bid takes its place.
        let mut total = 0;
        let mut weighted = 0;
        let mut each = [0; K];
        let mut other = [0; K];
        let mut top = [0; K];

        for x in items.iter_mut().rev() {
            let first = x.total;
            let winner = x.value[..n].iter().position(|&v| v == first).unwrap();
            let second = (0..n)
                .filter(|&r| r != winner)
                .map(|r| x.value[r])
                .max()
                .unwrap();

            total += first;
            weighted += x.weighted;

            for r in 0..n {
                each[r] += x.value[r];
                other[r] += if r == winner { second } else { first };
                top[r] = top[r].max(x.value[r]);
            }

            x.total = total;
            x.weighted = weighted;
            x.each = each;
            x.other = other;
            x.top = top;
        }
    }

    fn bound(&self, d: usize) -> Option<u64> {
        let x = &self.items[d];
        let scores = &self.score[..self.people];
        let weighted = scores
            .iter()
            .zip(&self.weights)
            .map(|(s, w)| s * w)
            .sum::<u64>();

        if (self.best + 1) * self.weight_sum > weighted + x.weighted {
            return None;
        }

        let total = scores.iter().sum::<u64>();
        let k = self.people as u64;
        let mut upper = self.upper.min((x.total + total) / k);

        if upper <= self.best {
            return None;
        }
        for (r, &s) in scores.iter().enumerate() {
            upper = upper
                .min(x.each[r] + s)
                .min((x.other[r] + total - s) / (k - 1));
        }
        if upper <= self.best {
            return None;
        }

        // To raise the minimum by even one unit, each person must
        // get enough items at their highest remaining individual bid.
        // The individual bound above ensures a positive bid if needed.
        let mut required = 0;

        for (r, &s) in scores.iter().enumerate() {
            if s <= self.best {
                required += 1 + (self.best - s) / x.top[r];
            }
        }
        (required <= (self.count - d) as u64).then_some(upper)
    }

    fn search(&mut self, d: usize, stop: &impl Fn() -> bool) -> bool {
        if self.left == 0 || self.left.is_multiple_of(256) && stop() {
            return false;
        }
        self.left -= 1;

        if d == self.count {
            let value = *self.score[..self.people].iter().min().unwrap();

            if value > self.best {
                self.best = value;
                self.owner = self.path;
            }
            return true;
        }

        let Some(upper) = self.bound(d) else {
            return true;
        };

        let x = &self.items[d];
        let mut ranked = [0usize; K];
        let mut count = 0;
        // A recipient already at the upper bound gains nothing useful.
        // Assigning to anyone else cannot make that recipient worse.
        let priority = |r: usize| {
            (
                self.weights[r] * x.value[r].min(upper.saturating_sub(self.score[r])),
                Reverse(self.score[r]),
            )
        };

        for r in 0..self.people {
            let key = priority(r);

            if key.0 == 0 {
                continue;
            }

            let mut j = count;

            while j > 0 && key > priority(ranked[j - 1]) {
                ranked[j] = ranked[j - 1];
                j -= 1;
            }
            ranked[j] = r;
            count += 1;
        }

        let i = x.index;

        if count == 0 {
            self.path[i] = FREE;
            return self.search(d + 1, stop);
        }
        for &r in &ranked[..count] {
            self.path[i] = r as u8;
            self.score[r] += self.items[d].value[r];
            let done = self.search(d + 1, stop);
            self.score[r] -= self.items[d].value[r];

            if !done {
                return false;
            }

            if self.best >= upper {
                break;
            }
        }
        true
    }
}

fn assign<const K: usize>(
    preferences: &[&[Choice]],
    columns: &mut [usize],
    upper: u64,
    stop: &impl Fn() -> bool,
) -> Option<u64> {
    let mut s = Search::<K> {
        items: [Item {
            index: 0,
            value: [0; K],
            total: 0,
            weighted: 0,
            each: [0; K],
            other: [0; K],
            top: [0; K],
        }; ITEMS],
        count: columns.len(),
        people: preferences.len(),
        left: 65_536,
        score: [0; K],
        path: [FREE; ITEMS],
        owner: [FREE; ITEMS],
        best: 0,
        weights: [0; K],
        weight_sum: 0,
        upper,
    };
    s.prepare(preferences);

    if !s.search(0, stop) {
        return None;
    }
    // Preferences are in nonincreasing order. Multiple columns for
    // the same recipient and item therefore use the best one.
    for (r, &choices) in preferences.iter().enumerate() {
        for c in choices {
            if usize::from(s.owner[c.item()]) == r {
                columns[c.item()] = c.column();
                s.owner[c.item()] = FREE;
            }
        }
    }

    Some(s.best)
}

pub(super) fn solve(
    preferences: &[&[Choice]],
    columns: &mut [usize],
    upper: u64,
    stop: &impl Fn() -> bool,
) -> Option<u64> {
    if columns.len() > ITEMS || stop() {
        return None;
    }
    match preferences.len() {
        2..=4 => assign::<4>(preferences, columns, upper, stop),
        5..=16 => assign::<16>(preferences, columns, upper, stop),
        _ => None,
    }
}
