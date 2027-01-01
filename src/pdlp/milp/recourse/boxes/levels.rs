//! Fix all branch choices on a paid support. Capacities and the
//! breakpoints of each tariff partition the possible flows into
//! polytopes. The continuous minorant is affine on each piece.
//! At a threshold use the cheaper side, so a minimum is attained
//! at a vertex. The unused-capacity term is already nonnegative
//! on feasible flows. Its clamp is needed only for interval bounds.
//!
//! Take a minimizing support with the fewest active primary routes.
//! Every route on it carries positive flow, since a zero route can
//! be dropped without increasing its fee or breaking a conflict.
//! Thus at a minimizing vertex the active planes below span all
//! split directions. Box endpoints added by propagation are not
//! needed. This is a joint argument across all paid supports, not
//! a bound for one support in isolation.
//!
//! Use integer elimination for independence and outward intervals for
//! evaluation. Floating-point coordinates only suggest incumbents.
//! An interrupted or unrepresentable enumeration yields no bound.

use super::super::prices::ONE;
use super::{Form, Kink, Region, SCALE, SPLITS, Workspace};

const MAX_LEVELS: usize = 1024;
const MAX_STEPS: usize = 100_000;

#[derive(Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct Level {
    a: [i128; SPLITS],
    rhs: i128,
}

fn gcd(mut a: i128, mut b: i128) -> i128 {
    a = a.abs();
    b = b.abs();

    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

impl Level {
    fn clean(&mut self, n: usize) -> Option<()> {
        if self.rhs == i128::MIN || self.a[..n].contains(&i128::MIN) {
            return None;
        }
        let mut h = self.rhs;

        for &v in &self.a[..n] {
            h = gcd(h, v);

            if h == 1 {
                break;
            }
        }

        if h > 1 {
            for c in &mut self.a[..n] {
                *c /= h;
            }
            self.rhs /= h;
        }
        Some(())
    }

    fn reduce(&mut self, pivot: usize, base: &Level, n: usize) -> Option<()> {
        let p = base.a[pivot];
        let q = self.a[pivot];

        if q != 0 {
            let h = gcd(p, q);
            let p = p / h;
            let q = q / h;
            let f = |x: i128, y: i128| x.checked_mul(p)?.checked_sub(y.checked_mul(q)?);

            for (x, &y) in self.a[..n].iter_mut().zip(&base.a) {
                *x = f(*x, y)?;
            }
            self.rhs = f(self.rhs, base.rhs)?;
            self.clean(n)?;
        }
        Some(())
    }

    fn outside(&self, d: &Region) -> Option<bool> {
        let mut lo = 0i128;
        let mut hi = 0i128;

        for i in 0..d.n {
            let a = self.a[i];

            if a == 0 {
                continue;
            }
            let x = a.checked_mul(d.lo[i] as i128)?;
            let y = a.checked_mul(d.hi[i] as i128)?;
            lo = lo.checked_add(x.min(y))?;
            hi = hi.checked_add(x.max(y))?;
        }

        let b = self.rhs.checked_mul(SCALE as i128)?;
        Some(lo > b || hi < b)
    }
}

struct Vertex {
    values: [f64; SPLITS],
    enclosure: Region,
}

#[derive(Default)]
struct Basis {
    lines: [Level; SPLITS],
    index: [usize; SPLITS],
}

impl Basis {
    // Drop dependent rows. Failure to evaluate an interval exactly
    // can only prevent a prune, never prove an intersection empty.
    fn push(&mut self, domain: &Region, mut row: Level, rank: usize) -> Option<bool> {
        for i in 0..rank {
            row.reduce(self.index[i], &self.lines[i], domain.n)?;
        }

        let Some(p) = (0..domain.n).max_by_key(|&j| row.a[j].abs()) else {
            return Some(false);
        };

        if row.a[p] == 0 || row.outside(domain) == Some(true) {
            return Some(false);
        }
        self.lines[rank] = row;
        self.index[rank] = p;
        Some(true)
    }

    // Round each scaled row outward to at most 64 significant bits.
    // The pivot has largest absolute coefficient. The reader bounds
    // every volume by 2^16 and GRID is 2^40, so the sum of at most
    // twelve products and the scaled RHS stay strictly inside i128.
    fn solve(&self, domain: &Region) -> Option<Option<Vertex>> {
        const PREC: i128 = 1 << 12;
        const GRID: i128 = SCALE as i128 * PREC;
        let mut lo = [0i128; SPLITS];
        let mut hi = [0i128; SPLITS];
        let mut pt = Region {
            n: domain.n,
            ..Region::default()
        };

        let mut sol = [0.; SPLITS];

        for i in (0..domain.n).rev() {
            let row = &self.lines[i];
            let j = self.index[i];
            let pivot = row.a[j];
            let sign = pivot.signum();
            let shift = 64u32.saturating_sub((pivot.abs() | row.rhs.abs()).leading_zeros());
            let mut l = ((row.rhs * sign) >> shift) * GRID;
            let mut h = -((row.rhs * (-sign)) >> shift) * GRID;
            let mut r = row.rhs as f64;

            for &k in &self.index[i + 1..domain.n] {
                let a = row.a[k] * sign;
                let small = a >> shift;
                let large = -((-a) >> shift);
                l -= large * if a > 0 { hi[k] } else { lo[k] };
                h -= small * if a > 0 { lo[k] } else { hi[k] };
                r -= row.a[k] as f64 * sol[k];
            }
            // A zero shift belongs to the smaller support.
            if h <= 0 {
                return Some(None);
            }

            // Divide by the opposite endpoint of the positive
            // denominator. Intersect with known limits before using
            // this coordinate to bound an earlier one.
            let dl = pivot.abs() >> shift;
            let dh = -((-pivot.abs()) >> shift);

            if dl == 0 {
                return None;
            }
            hi[j] = ((h + dl - 1) / dl).min(domain.hi[j] as i128 * PREC);
            lo[j] = (l.max(0) / dh).max(domain.lo[j] as i128 * PREC);

            if lo[j] > hi[j] {
                return Some(None);
            }
            pt.lo[j] = (lo[j] / PREC) as i64;
            pt.hi[j] = ((hi[j] + PREC - 1) / PREC) as i64;
            sol[j] =
                (r / pivot as f64).clamp(lo[j] as f64 / GRID as f64, hi[j] as f64 / GRID as f64);
        }
        Some(Some(Vertex {
            values: sol,
            enclosure: pt,
        }))
    }
}

impl Workspace {
    pub(in super::super) fn vertices(
        &mut self,
        kinks: &[Kink],
        domain: &Region,
        mut cut: i64,
        stop: &dyn Fn() -> bool,
        mut offer: impl FnMut([f64; SPLITS], &[usize]) -> i64,
    ) -> Option<i64> {
        if domain.n == 0 || stop() {
            return None;
        }

        let lines = &mut self.levels;
        lines.clear();
        let mut add = |line: &Form, factor: i64, level: i64, scale: i64| -> Option<()> {
            if factor == 0 || line.slope[..domain.n].iter().all(|&x| x == 0) {
                return Some(());
            }
            let (lo, hi) = line.range(domain);
            let f = i128::from(factor);
            let v = level as i128 * scale as i128;

            if v < lo as i128 * f || v > hi as i128 * f {
                return Some(());
            }

            if lines.len() >= MAX_LEVELS {
                return None;
            }

            let mut row = Level {
                a: line.slope.map(|v| v as i128 * f),
                rhs: v - line.base as i128 * f,
            };
            row.clean(domain.n)?;

            if row
                .a
                .iter()
                .copied()
                .find(|&x| x != 0)
                .is_some_and(|x| x < 0)
            {
                for t in &mut row.a {
                    *t = -*t;
                }

                row.rhs = -row.rhs;
            }
            lines.push(row);
            Some(())
        };

        for line in &self.limits {
            add(line, 1, 0, 1)?;
        }

        for t in &self.charges {
            let line = &t.line;
            let k = &kinks[usize::from(t.id)];
            add(line, 1, k.threshold, 1)?;

            // All competing planes pay the same affine price.
            // Their intersections are independent of its fraction.
            let extra = t.extra(&self.planes);

            for (i, h) in extra.iter().enumerate() {
                add(h, 1, 0, 1)?;
                add(&h.add(*line, -1), 1, -k.threshold, 1)?;

                for other in &extra[..i] {
                    add(&h.add(*other, -1), 1, 0, 1)?;
                }
            }

            for &(f, a) in &k.higher {
                add(line, f, a, ONE)?;

                for &(g, b) in &k.higher {
                    if g < f {
                        add(line, f - g, a - b, ONE)?;
                    }
                }
            }
        }

        lines.sort_unstable();
        lines.dedup();

        let count_levels = lines.len();
        // Enumerate independent subsets in index order. Backtrack
        // before descending whenever too few rows remain to span.
        let mut basis = Basis::default();
        let mut lowest = cut;
        let mut count = 0;
        let mut rank = 0;
        let mut start = [0; SPLITS];

        while rank > 0 || start[rank] + domain.n <= count_levels {
            let i = start[rank];

            if i + domain.n - rank > count_levels {
                rank -= 1;
                continue;
            }
            start[rank] += 1;
            count += 1;

            if count > MAX_STEPS || count & 255 == 0 && stop() {
                return None;
            }

            if !basis.push(domain, self.levels[i], rank)? {
                continue;
            }
            if rank + 1 < domain.n {
                rank += 1;
                start[rank] = i + 1;
                continue;
            }
            let Some(Vertex {
                values: sol,
                enclosure: pt,
            }) = basis.solve(domain)?
            else {
                continue;
            };
            let value = self.lower(kinks, &pt, cut);
            lowest = lowest.min(value);

            if value < cut {
                cut = cut.min(offer(sol, &self.selected));
            }
        }
        Some(lowest.min(cut))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn region(n: usize) -> Region {
        let mut d = Region {
            n,
            ..Region::default()
        };
        d.hi[..n].fill(8 * SCALE);
        d
    }

    #[test]
    fn enclose_non_dyadic_intersections_on_all_axes() {
        for n in 1..=SPLITS {
            let d = region(n);

            for reverse in [false, true] {
                // The exact coordinates are (1,2,...,n)/3.
                let mut basis = Basis::default();

                for i in 0..n {
                    let j = if reverse { n - i - 1 } else { i };
                    let mut row = Level::default();

                    for k in 0..n {
                        let a = if j == k {
                            17
                        } else {
                            ((k + 2 * j) % 3) as i128 - 1
                        };
                        row.a[k] = 3 * a;
                        row.rhs += a * (k + 1) as i128;
                    }
                    assert_eq!(basis.push(&d, row, i), Some(true));

                    if i == 0 {
                        assert_eq!(basis.push(&d, row, 1), Some(false));
                    }
                }

                let vertex = basis.solve(&d).unwrap().unwrap();

                for j in 0..n {
                    let numerator = (j + 1) as i64 * SCALE;
                    assert!(3 * vertex.enclosure.lo[j] <= numerator);
                    assert!(3 * vertex.enclosure.hi[j] >= numerator);
                    assert!((3. * vertex.values[j] - (j + 1) as f64).abs() < 1e-10);
                }
            }
        }
    }

    #[test]
    fn distinguish_unrepresentable_elimination_from_exclusion() {
        let d = region(2);
        let mut basis = Basis::default();
        let mut first = Level {
            rhs: 5,
            ..Level::default()
        };
        first.a[0] = i128::MAX;
        first.a[1] = -2;
        assert_eq!(basis.push(&d, first, 0), Some(true));
        let mut next = Level {
            rhs: 3,
            ..Level::default()
        };
        next.a[0] = 1;
        next.a[1] = 2;
        assert!(basis.push(&d, next, 1).is_none());
        next.a[0] = 0;
        next.rhs = 17;
        assert_eq!(basis.push(&d, next, 1), Some(false));
        next.rhs = 16;
        assert_eq!(basis.push(&d, next, 1), Some(true));
        let pt = basis.solve(&d).unwrap().unwrap().enclosure;
        assert_eq!(pt.lo[1], 8 * SCALE);
        assert!(pt.lo[0] == 0 && pt.hi[0] > 0);
    }

    #[test]
    fn a_subtick_price_still_has_a_breakpoint() {
        let k = Kink {
            threshold: 1,
            fraction: ONE - 1,
            higher: vec![],
        };
        assert_eq!(k.residual(2, 2), 0);
        assert!(k.active(1, 2));
    }

    #[test]
    fn interrupted_intersections_never_certify_a_bound() {
        let mut work = Workspace::default();

        for j in 0..3 {
            for t in 1..=16 {
                let mut f = Form {
                    base: -t,
                    ..Form::default()
                };
                f.slope[j] = 2;
                work.limits.push(f);
            }
        }

        let attempts = std::cell::Cell::new(0);
        let stop = || {
            attempts.set(attempts.get() + 1);
            attempts.get() > 1
        };
        let res = work.vertices(&[], &region(3), 1, &stop, |_, _| 1);
        assert!(res.is_none());
        assert_eq!(attempts.get(), 2);
    }
}
