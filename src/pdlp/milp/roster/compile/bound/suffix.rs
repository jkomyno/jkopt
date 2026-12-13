//! Price completions by run boundary, recent work bits and total days worked.

use super::{Calendar, Prices, SCALE, WIDTH};

type Entry = (i64, u32);
type Layer = [[Entry; WIDTH]; 4];

pub(super) struct Suffix<'a> {
    cal: &'a Calendar,
    prices: &'a Prices,
    windows: [[u16; 8]; WIDTH],
    table: Vec<Layer>,
}

// At each boundary the next run must alternate. Yesterday is the high
// history bit, so its value indexes work runs (0) or rest runs (1).
// Closing a three-day window charges exactly one table entry.
fn runs<'a>(
    cal: &'a Calendar,
    prices: &'a Prices,
    windows: &'a [[u16; 8]; WIDTH],
    start: usize,
    history: usize,
) -> impl Iterator<Item = (usize, usize, i64, u32)> + 'a {
    let kind = history >> 1;
    let active = 1 - kind;
    let mut prev = history;
    let mut mask = 0;
    let mut base = 0;

    (start..cal.days).map(move |day| {
        let pattern = prev | (active << 2);
        prev = pattern >> 1;
        base += i64::from(windows[day][pattern]) * SCALE;

        if active != 0 {
            mask |= 1 << day;
            base -= prices[day];
        }

        let end = day + 1;
        let index = (kind * WIDTH + start) * WIDTH + end;
        let cost = base + i64::from(cal.runs[index]) * SCALE;
        (end, prev, cost, mask)
    })
}

impl<'a> Suffix<'a> {
    pub(super) fn build(
        cal: &'a Calendar,
        prices: &'a Prices,
        work: &mut usize,
        stop: &dyn Fn() -> bool,
    ) -> Option<Self> {
        let n = cal.days;
        let mut windows = [[0u16; 8]; WIDTH];

        for &(d, table) in &cal.local {
            windows[d + 2] = table;
        }

        // Group penalties depend on earlier days. Omitting these
        // nonnegative charges bounds every completion of the prefix.
        let mut table = vec![[[(i64::MAX, 0); WIDTH]; 4]; n + 1];
        table[n] = [cal.count.map(|cost| (i64::from(cost) * SCALE, 0)); 4];

        for start in (0..n).rev() {
            if stop() {
                return None;
            }

            *work = work.checked_sub(4 * (start + 1))?;
            let (prefix, suffix) = table.split_at_mut(start + 1);

            for (history, states) in prefix[start].iter_mut().enumerate() {
                for (end, prev, cost, mask) in runs(cal, prices, &windows, start, history) {
                    let offset = mask.count_ones() as usize;
                    let next = &suffix[end - start - 1][prev][offset..];

                    for (dst, &(value, bits)) in states[..=start].iter_mut().zip(next) {
                        *dst = (*dst).min((value + cost, bits | mask));
                    }
                }
            }
        }

        Some(Self {
            cal,
            prices,
            windows,
            table,
        })
    }

    pub(super) fn relaxed(&self) -> Entry {
        // The two fictitious histories permit either initial run.
        // No window closes before day three.
        self.table[0][0][0].min(self.table[0][3][0])
    }

    // Visit every completion strictly cheaper than the cutoff. A callback
    // can tighten it when searching for a minimum, or keep it fixed to
    // collect ties. Only a complete search can certify a minimum.
    fn visit(
        &self,
        start: usize,
        history: usize,
        (cost, mask): Entry,
        search: &mut Search<'_>,
    ) -> Option<()> {
        let count = mask.count_ones() as usize;
        let bound = cost + self.table[start][history][count].0;

        if bound >= search.cutoff {
            return Some(());
        }

        *search.work = search.work.checked_sub(1)?;

        if search.work.is_multiple_of(1024) && (search.stop)() {
            return None;
        }

        if start == self.cal.days {
            let value = bound + self.cal.group_cost(mask) * SCALE;

            if value < search.cutoff {
                search.cutoff = (search.accept)((value, mask))?;
            }
            return Some(());
        }
        for (end, prev, extra, bits) in runs(self.cal, self.prices, &self.windows, start, history) {
            self.visit(end, prev, (cost + extra, mask | bits), search)?;
        }
        Some(())
    }

    fn search(&self, mut search: Search<'_>) -> Option<()> {
        for history in [0, 3] {
            self.visit(0, history, (0, 0), &mut search)?;
        }
        Some(())
    }

    pub(super) fn exact(&self, work: &mut usize, stop: &dyn Fn() -> bool) -> Option<Entry> {
        let (value, mask) = self.relaxed();
        let mut best = (value + self.cal.group_cost(mask) * SCALE, mask);

        if best.0 > value {
            self.search(Search {
                work,
                stop,
                cutoff: best.0,
                accept: &mut |entry| {
                    best = entry;
                    Some(entry.0)
                },
            })?;
        }
        Some(best)
    }

    pub(super) fn candidates(
        &self,
        limit: i64,
        work: &mut usize,
        stop: &dyn Fn() -> bool,
    ) -> Option<Vec<Entry>> {
        let minimum = self.relaxed().0;
        let cutoff = minimum + limit + 1;
        let mut pool = vec![];
        self.search(Search {
            work,
            stop,
            cutoff,
            accept: &mut |(value, mask)| {
                if pool.len() == 512 {
                    return None;
                }
                pool.push((value - minimum, mask));
                Some(cutoff)
            },
        })?;
        pool.sort_unstable();
        pool.truncate(64);
        Some(pool)
    }
}

struct Search<'a> {
    work: &'a mut usize,
    stop: &'a dyn Fn() -> bool,
    cutoff: i64,
    accept: &'a mut dyn FnMut(Entry) -> Option<i64>,
}
