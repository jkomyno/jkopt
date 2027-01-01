//! Continuous split volumes live in closed intervals. Bisecting retains
//! the shared endpoint and covers every real volume, including fractions
//! with no exact fixed-point representation.

mod contract;
mod levels;

use super::support::Plan;
use super::{Kink, Model, Prices, SPLITS};

pub(super) const SCALE: i64 = 1 << 28;

#[derive(Clone, Copy, Default, PartialEq, Eq)]
pub(super) struct Region {
    pub n: usize,
    pub lo: [i64; SPLITS],
    pub hi: [i64; SPLITS],
}

#[derive(Clone, Copy, Default)]
struct Form {
    base: i64,
    slope: [i64; SPLITS],
}

impl Form {
    fn new<T: Into<i64> + Copy>(model: &Model, plan: &Plan, end: usize, coef: &[T]) -> Self {
        let mut f = Self::default();

        for (d, j) in model.demands[..end].iter().zip(plan.anchors(0)) {
            f.base += d.amount * coef[j].into();
        }

        for (slot, s) in f.slope.iter_mut().zip(&plan.shifts[..plan.len]) {
            *slot = coef[s.route()].into() - coef[plan.anchor(s.group())].into();
        }
        f
    }

    fn add(mut self, other: Self, w: i64) -> Self {
        if w != 0 {
            self.base += other.base * w;

            for (a, b) in self.slope.iter_mut().zip(other.slope) {
                *a += b * w;
            }
        }

        self
    }

    fn raw_range(&self, domain: &Region) -> (i128, i128) {
        let mut lo = self.base as i128 * SCALE as i128;
        let mut hi = lo;

        for (i, &s) in self.slope[..domain.n].iter().enumerate() {
            if s == 0 {
                continue;
            }
            let (a, b) = if s > 0 {
                (domain.lo[i], domain.hi[i])
            } else {
                (domain.hi[i], domain.lo[i])
            };
            lo += s as i128 * a as i128;
            hi += s as i128 * b as i128;
        }
        (lo, hi)
    }

    #[inline]
    fn range(&self, domain: &Region) -> (i64, i64) {
        // Most supports move at most one volume. Leave the integral
        // base outside both outward roundings in these cases.
        const SHIFT: u32 = SCALE.trailing_zeros();
        if domain.n == 0 {
            return (self.base, self.base);
        }
        if domain.n == 1 {
            let s = i128::from(self.slope[0]);
            let (a, b) = if s > 0 {
                (domain.lo[0], domain.hi[0])
            } else {
                (domain.hi[0], domain.lo[0])
            };
            return (
                self.base + ((s * i128::from(a)) >> SHIFT) as i64,
                self.base - ((-s * i128::from(b)) >> SHIFT) as i64,
            );
        }
        let (lo, hi) = self.raw_range(domain);
        ((lo >> SHIFT) as i64, -((-hi) >> SHIFT) as i64)
    }
}

impl Kink {
    // Test the unrounded minorant. A charge smaller than one tick
    // can still define an edge of the continuous problem.
    fn active(&self, lo: i64, hi: i64) -> bool {
        use super::prices::ONE;
        (lo < self.threshold && self.fraction > 0)
            || (hi > self.threshold
                && (self.fraction < ONE
                    || self.higher.iter().any(|&(f, a)| {
                        i128::from(f) * i128::from(hi) > i128::from(a) * i128::from(ONE)
                    })))
    }
}

// Let g be the second plane minus the first, and h any later
// plane minus the first. After pricing fraction t of g the remaining
// cost is max(-t g, (1-t)g, h-t g, ...). It need not be a function
// of g alone. The extra planes occupy one contiguous workspace.
struct Term {
    line: Form,
    id: u16,
    len: u16,
    start: u32,
}

impl Term {
    fn extra<'a>(&self, forms: &'a [Form]) -> &'a [Form] {
        let start = self.start as usize;
        &forms[start..start + usize::from(self.len)]
    }

    fn cost(&self, kinks: &[Kink], forms: &[Form], d: &Region) -> i64 {
        let kink = &kinks[usize::from(self.id)];
        let (lo, hi) = self.line.range(d);
        let mut value = kink.residual(lo, hi);

        if self.len > 0 {
            let paid = super::prices::mix(kink.threshold - hi, kink.fraction);

            for plane in self.extra(forms) {
                value = value.max(plane.range(d).0 + paid);
            }
        }
        value
    }
}

struct Branch {
    j: usize,
    rate: Form,
    limits: usize,
    charges: usize,
}

#[derive(Default)]
pub(super) struct Workspace {
    linear: Form,
    common: Vec<Form>,
    limits: Vec<Form>,
    charges: Vec<Term>,
    planes: Vec<Form>,
    branches: Vec<Branch>,
    ends: Vec<usize>,
    pub selected: [usize; 32],
    // Last minimum per response, valid after a complete lower pass.
    minima: [i64; 32],
    levels: Vec<levels::Level>,
    pub calls: usize,
}

impl Workspace {
    // Precompute the small affine forms in the split volumes, without
    // constructing a new LP for any choice of supports or responses.
    pub fn prepare(
        &mut self,
        model: &Model,
        prices: &Prices,
        plan: &Plan,
        full: bool,
    ) -> Option<Region> {
        self.limits.clear();
        self.charges.clear();
        self.planes.clear();
        self.branches.clear();
        self.ends.clear();

        let mut domain = Region {
            n: plan.len,
            ..Region::default()
        };

        self.linear = Form {
            base: plan.excess,
            ..Form::default()
        };

        for (t, s) in plan.shifts[..plan.len].iter().enumerate() {
            domain.hi[t] = prices.volume[s.route()];
            self.linear.slope[t] = prices.unit[s.route()] - prices.unit[plan.anchor(s.group())];
        }

        // Each split must carry whatever the other routes cannot.
        // On a demand with multiple splits the remaining anchor flow
        // has to stay nonnegative. Put that row on the common branch.
        let shifts = &plan.shifts[..plan.len];
        let mut i = 0;

        while i < shifts.len() {
            let group = shifts[i].group();
            let mut j = i + 1;

            while j < shifts.len() && shifts[j].group() == group {
                j += 1;
            }
            let qty = model.demands[group].amount * SCALE;
            let cap = prices.volume[plan.anchor(group)] + domain.hi[i..j].iter().sum::<i64>();

            if cap < qty {
                return None;
            }
            for k in i..j {
                domain.lo[k] = (qty - (cap - domain.hi[k])).max(0);
            }
            if j > i + 1 {
                let mut line = Form {
                    base: -model.demands[group].amount,
                    ..Form::default()
                };
                line.slope[i..j].fill(1);
                self.limits.push(line);
            }
            i = j;
        }

        let end = if full {
            model.demands.len()
        } else {
            model.feeding
        };

        let form = |a: &[i64]| Form::new(model, plan, end, a);

        for (r, price) in model.responses.iter().zip(&prices.capacity) {
            let volume = form(&r.takes);
            // Restore only provably unused capacity. On a partial plan
            // first allow the largest load of every unassigned demand.
            let unused = price.as_ref().map(|p| {
                Form {
                    base: if full { p.ceiling } else { p.partial },
                    ..Form::default()
                }
                .add(form(&p.load), -1)
            });
            // Only the coefficient of the selected response changes
            // between branches. Form the primary part just once.
            self.common.clear();
            // The reader added the feeding demands first. A resource
            // that only overflowed later can be skipped until the tail
            // is assigned. Full plans always use every retained row.
            let resources = r.limits.iter().filter(|row| full || row.partial);
            self.common.reserve(r.limits.len());
            self.common.extend(resources.clone().map(|row| {
                let mut line = Form::new(model, plan, end, model.load(row));
                line.base -= i64::from(row.capacity);
                line
            }));

            let count = self.common.len();

            if full {
                self.common
                    .extend(r.charges.iter().map(|&z| form(prices.slope(z))));
            }

            let (limits, charges) = self.common.split_at(count);
            let start = self.branches.len();

            'branch: for &j in &r.branches {
                let initial = self.limits.len();

                for (line, row) in limits.iter().zip(resources.clone()) {
                    let line = line.add(volume, i64::from(model.load(row)[j]));
                    let (l, h) = line.raw_range(&domain);

                    if l > 0 {
                        self.limits.truncate(initial);
                        continue 'branch;
                    }
                    // A row that is tight only at the upper endpoint
                    // can still define a vertex of the optimal face.
                    if h >= 0 {
                        self.limits.push(line);
                    }
                }

                let weight = prices.unit[j] - price.as_ref().map_or(0, |p| p.load[j]);
                let mut rate = unused.unwrap_or_default().add(volume, weight);
                rate.base += prices.fee[j];

                for (line, &z) in charges.iter().zip(&r.charges) {
                    let kink = &prices.kinks[z];
                    let line = line.add(volume, prices.slope(z)[j]);
                    let (lo, hi) = line.range(&domain);

                    let start = self.planes.len();

                    if let Some(r) = prices.groups.get(z) {
                        for row in prices.planes[r.clone()].chunks_exact(prices.unit.len() + 1) {
                            let mut plane = form(&row[1..]).add(volume, row[j + 1]);
                            plane.base += row[0];

                            // If h never exceeds max(0,g) on this box,
                            // it cannot raise the lower envelope here.
                            if plane.range(&domain).1 > (lo - kink.threshold).max(0) {
                                self.planes.push(plane);
                            }
                        }
                    }
                    // At most MAX_CHARGES planes per branch and at most
                    // MAX_ROUTES switches plus the shared branch.
                    let len = self.planes.len() - start;

                    if len == 0 && lo == hi {
                        rate.base += kink.residual(lo, hi);
                    } else if len != 0 || kink.active(lo, hi) {
                        self.charges.push(Term {
                            line,
                            id: z as u16,
                            len: len as u16,
                            start: start as u32,
                        });
                    }
                }
                self.branches.push(Branch {
                    j,
                    rate,
                    limits: self.limits.len(),
                    charges: self.charges.len(),
                });
            }

            if self.branches.len() == start {
                return None;
            }
            self.ends.push(self.branches.len());
        }

        Some(domain)
    }

    pub fn cutpoints(&self, domain: Region, points: &mut Vec<i64>, kinks: &[Kink]) {
        points.clear();
        points.extend([domain.lo[0], domain.hi[0]]);
        // These rounded points are primal suggestions only. Check
        // both neighbors of a capacity boundary and every tariff kink.
        let mut add = |line: &Form, rhs: f64| {
            if line.slope[0] != 0 {
                let v =
                    ((rhs - line.base as f64) * SCALE as f64 / line.slope[0] as f64).floor() as i64;

                if v >= domain.lo[0] && v < domain.hi[0] {
                    points.extend([v, v + 1]);
                }
            }
        };

        for line in &self.limits {
            add(line, 0.);
        }
        for t in &self.charges {
            let line = &t.line;
            let kink = &kinks[usize::from(t.id)];
            add(line, kink.threshold as f64);

            for &(factor, offset) in &kink.higher {
                add(
                    line,
                    offset as f64 * super::prices::ONE as f64 / factor as f64,
                );
            }
        }

        points.sort_unstable();
        points.dedup();
    }

    pub fn lower(&mut self, kinks: &[Kink], domain: &Region, cut: i64) -> i64 {
        self.calls += 1;
        let mut cost = self.linear.range(domain).0;
        let (mut li, mut ci, mut first) = (0, 0, 0);

        for (k, &end) in self.ends.iter().enumerate() {
            if cost >= cut {
                return cut;
            }
            let mut best = cut - cost;

            for b in &self.branches[first..end] {
                let limits = &self.limits[li..b.limits];
                let charges = &self.charges[ci..b.charges];
                li = b.limits;
                ci = b.charges;
                let mut value = b.rate.range(domain).0.max(0);

                if value >= best || limits.iter().any(|line| line.raw_range(domain).0 > 0) {
                    continue;
                }
                for t in charges {
                    value += t.cost(kinks, &self.planes, domain);
                }
                if value < best {
                    best = value;
                    self.selected[k] = b.j;
                }
            }
            first = end;
            self.minima[k] = best;
            cost += best;
        }

        cost
    }

    pub fn point(&mut self, kinks: &[Kink], x: i64, cut: i64) -> i64 {
        let mut pt = Region {
            n: 1,
            ..Region::default()
        };
        pt.lo[0] = x;
        pt.hi[0] = x;
        self.lower(kinks, &pt, cut)
    }

    pub fn refine(&mut self, kinks: &[Kink], domain: Region, cut: i64, budget: usize) -> i64 {
        let bound = self.lower(kinks, &domain, cut);

        if bound >= cut || self.calls >= budget {
            return bound;
        }

        let i = (0..domain.n.max(1))
            .max_by_key(|&j| domain.hi[j] - domain.lo[j])
            .unwrap();

        let mid = (domain.lo[i] + domain.hi[i]) / 2;

        if mid == domain.lo[i] {
            return bound;
        }
        let mut left = domain;
        left.hi[i] = mid;
        let mut right = domain;
        right.lo[i] = mid;
        let a = self.refine(kinks, left, cut, budget);
        self.refine(kinks, right, a, budget).min(a)
    }
}

#[test]
fn round_a_single_signed_shift_outward() {
    for s in [-13, -1, 0, 1, 13] {
        let mut f = Form {
            base: -5,
            ..Form::default()
        };
        f.slope[0] = s;

        for n in 0..=1 {
            let mut d = Region {
                n,
                ..Region::default()
            };
            d.lo[0] = SCALE - 1;
            d.hi[0] = 2 * SCALE + 1;
            let (lo, hi) = f.raw_range(&d);
            let unit = i128::from(SCALE);
            let (l, h) = f.range(&d);
            assert_eq!(i128::from(l), lo.div_euclid(unit));
            assert_eq!(i128::from(h), -(-hi).div_euclid(unit));
        }
    }
}
