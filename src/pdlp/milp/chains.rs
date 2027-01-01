//! Merge two precedence chains with a binary ordering decision for each
//! cross-chain pair. Dropping inactive big-M rows gives a lower bound.
//! Only the reconstructed point has to satisfy those rows.

use super::{
    Incumbent, Problem, candidate,
    rounding::{product, sum},
};

#[derive(Clone, Copy)]
struct Arc {
    // At most 64 job variables and 64^2 / 4 order switches.
    from: u16,
    to: u16,
    // Directed addition yields either an exact lag or adjacent
    // endpoints. One bit recovers the upper endpoint.
    raised: bool,
    lag: f64,
}

// The order table is indexed by the position of each job in its
// own chain. The bit value at which the left job runs second also
// fixes the orientation when the right job runs second.
#[derive(Clone, Copy)]
struct Crossing {
    column: u16,
    left_second: bool,
    raised: [bool; 2],
    delay: [f64; 2],
}

struct Merge {
    chains: [Vec<usize>; 2],
    release: Vec<f64>,
    lag: Vec<f64>,
    pairs: Vec<Option<Crossing>>,
}

impl Merge {
    fn read(p: &Problem, ids: &[usize]) -> Option<Self> {
        let n = p.num_vars();
        let jobs = n.checked_sub(ids.len())?;

        if !(2..=64).contains(&jobs)
            || ids.len() < jobs - 1
            || ids.len() > jobs * jobs / 4
            || p.num_rows() > 4 * n
        {
            return None;
        }

        let vars = p.var_bounds();

        let mut index = vec![None; n];

        for (k, &j) in ids.iter().enumerate() {
            if index[j].replace(k).is_some()
                || vars.lower()[j] != 0.
                || vars.upper()[j] != 1.
                || p.objective()[j] != 0.
            {
                return None;
            }
        }

        let mut release = vars.lower().to_vec();

        let mut lag = vec![f64::NEG_INFINITY; n];

        let mut next = vec![None; n];

        let mut switches = vec![[None; 2]; ids.len()];

        for (i, &rhs) in p.row_bounds().lower().iter().enumerate() {
            let (cols, values) = p.constraints().row(i);

            // An upper inequality can encode the same precedence
            // in the opposite direction. Read each in lower form.
            let (sign, rhs) = if rhs.is_finite() {
                (1., rhs)
            } else {
                (-1., -p.row_bounds().upper()[i])
            };

            if let ([j], [a]) = (cols, values)
                && *a * sign > 0.
            {
                let j = *j as usize;

                if index[j].is_some() {
                    return None;
                }
                release[j] = release[j].max(super::units::quotient(rhs, a.abs())?);
                continue;
            }
            if !(2..=3).contains(&cols.len()) || !rhs.is_finite() {
                return None;
            }

            let (mut from, mut to, mut switch) = (None, None, None);
            let mut unit = None;

            for (&j, &a) in cols.iter().zip(values) {
                let j = j as usize;

                let a = sign * a;

                if let Some(k) = index[j] {
                    switch = Some((k, a));
                } else if a == 0. || unit.replace(a.abs()).is_some_and(|u| u != a.abs()) {
                    return None;
                } else if a < 0. {
                    from = Some(j);
                } else {
                    to = Some(j);
                }
            }

            let (from, to, unit) = (from?, to?, unit?);
            let rhs = super::units::quotient(rhs, unit)?;

            if let Some((k, a)) = switch {
                let a = super::units::quotient(a, unit)?;
                let mut record = |from: usize, to: usize, a: f64, rhs: f64| {
                    let bit = usize::from(a < 0.);
                    let delay = sum(rhs, -a.min(0.));

                    if !delay.0.is_finite()
                        || !delay.1.is_finite()
                        || switches[k][bit]
                            .replace(Arc {
                                from: from as u16,
                                to: to as u16,
                                lag: delay.0,
                                raised: delay.0 != delay.1,
                            })
                            .is_some()
                    {
                        return None;
                    }
                    Some(())
                };
                record(from, to, a, rhs)?;

                // Opposite rows with a common switch coefficient can
                // become the two ends of a range during normalization.
                let upper = p.row_bounds().upper()[i];

                if sign > 0. && upper.is_finite() {
                    record(to, from, -a, super::units::quotient(-upper, unit)?)?;
                }
            } else {
                if cols.len() != 2 || lag[to].is_finite() || next[from].replace(to).is_some() {
                    return None;
                }
                lag[to] = rhs;
            }
        }

        let mut chains = [Vec::new(), Vec::new()];

        let mut side = vec![None; n];
        let mut roots = (0..n).filter(|&j| index[j].is_none() && !lag[j].is_finite());

        for (s, chain) in chains.iter_mut().enumerate() {
            let mut job = Some(roots.next()?);
            while let Some(j) = job {
                if side[j].replace((s, chain.len())).is_some()
                    || !release[j].is_finite()
                    || p.sense().sign() * p.objective()[j] < 0.
                {
                    return None;
                }
                chain.push(j);
                job = next[j];
            }
        }

        if chains[0].len() + chains[1].len() != jobs
            || chains[0].len() * chains[1].len() != ids.len()
        {
            return None;
        }

        // The inverse index and next pointers have served their
        // purpose. Reclaim both before allocating the crossing table.
        drop(index);
        drop(next);
        let mut pairs = vec![None; ids.len()];

        for (&column, [a, b]) in ids.iter().zip(switches) {
            let (a, b) = (a?, b?);
            let ((u, i), (v, j)) = (side[a.from as usize]?, side[a.to as usize]?);

            if a.from != b.to || a.to != b.from || u == v {
                return None;
            }
            let (left, right) = if u == 0 { (i, j) } else { (j, i) };
            let mut delay = [0.; 2];
            delay[v] = a.lag;
            delay[u] = b.lag;
            let mut raised = [false; 2];
            raised[v] = a.raised;
            raised[u] = b.raised;
            let crossing = Crossing {
                column: column as u16,
                left_second: u == 0,
                raised,
                delay,
            };

            if pairs[left * chains[1].len() + right]
                .replace(crossing)
                .is_some()
            {
                return None;
            }
        }
        Some(Self {
            chains,
            release,
            lag,
            pairs,
        })
    }

    fn crossing(&self, side: usize, here: usize, other: usize) -> Option<Crossing> {
        let (left, right) = if side == 0 {
            (here, other)
        } else {
            (other, here)
        };
        self.pairs[left * self.chains[1].len() + right]
    }

    // Place j among consecutive jobs k and k+1 on the other chain.
    // The switches must form a prefix if j -> k -> k+1 -> j has
    // strictly positive length at every boundary. These triangles
    // rule out every non-merge orientation, even on shifted clocks.
    // When k -> k+1 -> j also implies k -> j, only the most recent
    // predecessor needs a place in the state.
    fn local(&self) -> Option<bool> {
        let mut local = true;

        for s in 0..2 {
            for j in 0..self.chains[s].len() {
                let mut prev = self.crossing(s, j, 0)?;

                for (k, &column) in self.chains[1 - s].iter().enumerate().skip(1) {
                    let next = self.crossing(s, j, k)?;
                    let through = sum(self.lag[column], next.delay[s]).0;

                    if !through.is_finite() || through <= -prev.delay[1 - s] {
                        return None;
                    }
                    local &= through >= prev.delay[s];
                    prev = next;
                }
            }
        }
        Some(local)
    }
}

#[derive(Clone, Copy)]
struct Label<const SLOTS: usize> {
    ready: [f64; SLOTS],
    last: [f64; 2],
    cost: f64,
    order: u64,
}

impl<const SLOTS: usize> Label<SLOTS> {
    fn dominates(&self, other: &Self) -> bool {
        self.cost <= other.cost
            && self.last[0] <= other.last[0]
            && self.last[1] <= other.last[1]
            && self.ready.iter().zip(&other.ready).all(|(a, b)| a <= b)
    }
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<(Incumbent, Option<f64>)> {
    let model = Merge::read(p, ids)?;
    let (order, lower) = if model.local()? {
        merge::<0>(p, &model, &stop)?
    } else if model.chains[0].len() + model.chains[1].len() <= 16 {
        merge::<16>(p, &model, &stop)?
    } else {
        merge::<64>(p, &model, &stop)?
    };
    reconstruct(p, ids, model, order, lower)
}

// A prefix determines all cross-sequence orders between an already
// placed job and a future one. Save the largest implied release for
// each future job if the latest predecessor alone does not suffice.
fn merge<const SLOTS: usize>(
    p: &Problem,
    model: &Merge,
    stop: &impl Fn() -> bool,
) -> Option<(u64, f64)> {
    let [a, b] = &model.chains;
    let sign = p.sense().sign();
    let base = [0, a.len()];

    let mut layer = vec![Vec::new(); a.len() + 1];
    let mut incoming = Vec::<Label<SLOTS>>::new();
    let mut ahead = Vec::<Label<SLOTS>>::new();
    layer[0] = vec![Label {
        ready: [f64::NEG_INFINITY; SLOTS],
        last: [f64::NEG_INFINITY; 2],
        cost: sign * p.offset(),
        order: 0,
    }];

    let mut work = 1_000_000usize;

    for depth in 0..a.len() + b.len() {
        let first = depth.saturating_sub(b.len());
        let end = depth.min(a.len());

        for (i, bucket) in layer.iter_mut().enumerate().take(end + 1).skip(first) {
            // A prefix with i left jobs can only reach i and i+1.
            // Keep the latter until the next bucket is consumed.
            std::mem::swap(bucket, &mut incoming);

            for label in incoming.drain(..) {
                if stop() {
                    return None;
                }

                for s in 0..2 {
                    let count = [i, depth - i];
                    let k = count[s];
                    let other = count[1 - s];
                    let Some(&j) = model.chains[s].get(k) else {
                        continue;
                    };

                    let mut value = label;
                    let mut t = model.release[j];

                    if k > 0 {
                        t = t.max(sum(label.last[s], model.lag[j]).0);
                    }

                    if SLOTS == 0 {
                        if other > 0 {
                            let lag = model.crossing(s, k, other - 1)?.delay[s];
                            t = t.max(sum(label.last[1 - s], lag).0);
                        }
                    } else {
                        let at = base[s] + k;
                        t = t.max(label.ready[at]);
                        value.ready[at] = f64::NEG_INFINITY;

                        for to in other..model.chains[1 - s].len() {
                            let lag = model.crossing(s, k, to)?.delay[1 - s];
                            let release = &mut value.ready[base[1 - s] + to];
                            *release = release.max(sum(t, lag).0);
                        }
                    }

                    value.last[s] = t;
                    value.order |= (s as u64) << depth;
                    value.cost = sum(label.cost, product(sign * p.objective()[j], t).0).0;

                    if !t.is_finite() || !value.cost.is_finite() {
                        return None;
                    }

                    let bucket = if s == 0 { &mut ahead } else { &mut *bucket };
                    work = work.checked_sub(bucket.len() + 1)?;

                    if !bucket.iter().any(|old| old.dominates(&value)) {
                        bucket.retain(|old| !value.dominates(old));

                        if bucket.capacity() == 0 {
                            bucket.reserve_exact(1);
                        }
                        bucket.push(value);
                    }
                }
            }
            std::mem::swap(&mut incoming, &mut ahead);
        }
        if end < a.len() {
            std::mem::swap(&mut incoming, &mut layer[end + 1]);
        }
        debug_assert!(incoming.is_empty());
    }

    let best = layer[a.len()]
        .iter()
        .min_by(|u, v| u.cost.total_cmp(&v.cost))?;

    Some((best.order, best.cost))
}

fn reconstruct(
    p: &Problem,
    ids: &[usize],
    model: Merge,
    order: u64,
    lower: f64,
) -> Option<(Incumbent, Option<f64>)> {
    let [a, b] = &model.chains;
    let mut x = model.release;
    let mut count = [0; 2];

    for depth in 0..a.len() + b.len() {
        let s = ((order >> depth) & 1) as usize;
        let chain = &model.chains[s];
        let j = chain[count[s]];

        if count[s] != 0 {
            x[j] = x[j].max(sum(x[chain[count[s] - 1]], model.lag[j]).1);
        }
        // Each switch is decided once, when its second job is placed.
        for other in 0..count[1 - s] {
            let (left, right) = if s == 0 {
                (count[0], other)
            } else {
                (other, count[1])
            };

            let pair = model.pairs[left * b.len() + right]?;
            let previous = model.chains[1 - s][other];
            x[pair.column as usize] = f64::from(pair.left_second == (s == 0));
            let delay = if pair.raised[s] {
                pair.delay[s].next_up()
            } else {
                pair.delay[s]
            };
            x[j] = x[j].max(sum(x[previous], delay).1);
        }
        count[s] += 1;
    }
    Some((candidate(p, x, ids, 0.)?, Some(lower)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr, MilpStatus, Settings, solve_milp};

    const IDS: [usize; 4] = [4, 5, 6, 7];

    fn instance(seed: usize, extra: bool, duplicate: bool) -> Problem {
        let mut entries = vec![(0, 0, -1.), (0, 1, 1.), (1, 2, -1.), (1, 3, 1.)];
        let mut rhs = vec![2., 3.];

        if extra {
            entries.push((0, 2, 10.));
        }
        for (k, &z) in IDS.iter().enumerate() {
            let i = if duplicate { 0 } else { k / 2 };
            let j = 2 + k % 2;
            let r = rhs.len();
            entries.extend([
                (r, i, -1.),
                (r, j, 1.),
                (r, z, -100.),
                (r + 1, i, 1.),
                (r + 1, j, -1.),
                (r + 1, z, 100.),
            ]);
            rhs.extend([4.25 - 100., 5.5]);
        }

        let mut lo = vec![0.; 8];

        for (i, t) in lo[..4].iter_mut().enumerate() {
            *t = ((seed >> (2 * i)) & 3) as f64 * 3.;
        }

        Problem::minimize(
            vec![2., 1., 1., 3., 0., 0., 0., 0.],
            Csr::from_triplets(rhs.len(), 8, entries).unwrap(),
            Bounds::new(rhs, vec![f64::INFINITY; 10]).unwrap(),
            Bounds::new(
                lo,
                vec![
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    f64::INFINITY,
                    1.,
                    1.,
                    1.,
                    1.,
                ],
            )
            .unwrap(),
        )
        .unwrap()
    }

    fn enumerate(p: &Problem) -> f64 {
        let rhs = p.row_bounds().lower();
        let mut optimum = f64::INFINITY;

        // Fix all four switches and relax the difference constraints.
        // A positive cycle still changes a time on the fourth pass.
        for mask in 0..16 {
            let mut x = p.var_bounds().lower().to_vec();

            for _ in 0..4 {
                let before = x.clone();
                x[1] = x[1].max(x[0] + 2.);
                x[3] = x[3].max(x[2] + 3.);

                for k in 0..4 {
                    let (i, j) = (k / 2, 2 + k % 2);

                    if mask & (1 << k) != 0 {
                        x[j] = x[j].max(x[i] + rhs[2 + 2 * k] + 100.);
                    } else {
                        x[i] = x[i].max(x[j] + rhs[3 + 2 * k]);
                    }
                }
                if before == x {
                    optimum = optimum.min(2. * x[0] + x[1] + x[2] + 3. * x[3]);
                    break;
                }
            }
        }

        optimum
    }

    #[test]
    fn merge_matches_every_binary_orientation_for_varied_releases() {
        for seed in 0..256 {
            let p = instance(seed, false, false);
            let optimum = enumerate(&p);
            let answer = solve_milp(&p, &IDS, Settings::default(), 1).unwrap();
            let point = answer.incumbent.unwrap();
            let lower = answer.best_bound.unwrap();
            assert_eq!(answer.status, MilpStatus::Optimal);
            assert_eq!(answer.nodes, 0);
            assert_eq!(point.violation, 0.);
            assert_eq!(lower, optimum);
            assert_eq!(point.objective, optimum);
        }
    }

    #[test]
    fn a_structural_retry_preserves_the_directed_rounding_interval() {
        use super::super::{Origin, search};
        // Three quarters of one ulp at the optimum of 78.5.
        let p = instance(47, false, false)
            .with_offset(3. / (1_u64 << 48) as f64)
            .unwrap();
        let (point, Some(lower)) = trial(&p, &IDS, || false).unwrap() else {
            panic!()
        };
        assert!(lower < point.objective);
        let answer = search(
            &p,
            &IDS,
            Settings {
                tolerance: 1e-18,
                ..Settings::default()
            },
            1,
            &|_| {},
            Origin::Recognition,
        )
        .unwrap();
        assert_eq!(answer.status, MilpStatus::NodeLimit);
        assert_eq!(answer.nodes, 0);
        let relaxed = search(
            &p,
            &IDS,
            Settings::default(),
            1,
            &|_| {},
            Origin::Recognition,
        )
        .unwrap();
        assert_eq!(relaxed.status, MilpStatus::Optimal);
        assert_eq!(relaxed.nodes, 0);
        assert_eq!(relaxed.best_bound, answer.best_bound);
        assert_eq!(relaxed.gap, answer.gap);
        assert!(relaxed.gap.unwrap() > 0.);
        assert_eq!(answer.incumbent.unwrap().objective, point.objective);
        assert_eq!(answer.best_bound, Some(lower));
        assert_eq!(
            answer.gap,
            Some((point.objective - lower) / point.objective)
        );
    }

    #[test]
    fn sign_of_each_release_and_precedence_is_independent() {
        let p = instance(47, false, false);
        let (point, lower) = trial(&p, &IDS, || false).unwrap();

        for mask in 0..1024 {
            let mut rows = Vec::new();
            let mut lo = Vec::new();
            let mut hi = Vec::new();

            for r in 0..p.num_rows() {
                let (js, vs) = p.constraints().row(r);
                let rhs = p.row_bounds().lower()[r];
                let scale = [0.25, 3., 5., 8., 1., 7.][(r + mask) % 6];
                let sign = if mask & (1 << r) == 0 { scale } else { -scale };
                lo.push(if sign > 0. {
                    rhs * scale
                } else {
                    f64::NEG_INFINITY
                });
                hi.push(if sign > 0. {
                    f64::INFINITY
                } else {
                    -rhs * scale
                });
                rows.extend(js.iter().zip(vs).map(|(&j, &a)| (r, j as usize, sign * a)));
            }
            // A redundant release gives both signs of a single-column row.
            if mask % 2 == 0 {
                rows.push((10, 0, -5.));
                lo.push(f64::NEG_INFINITY);
                hi.push(-5. * p.var_bounds().lower()[0]);
            } else {
                rows.push((10, 0, 0.25));
                lo.push(0.25 * p.var_bounds().lower()[0]);
                hi.push(f64::INFINITY);
            }
            let model = p
                .with_linear_rows(
                    Csr::from_triplets(11, 8, rows).unwrap(),
                    Bounds::new(lo, hi).unwrap(),
                )
                .unwrap();
            let (restored, bound) = trial(&model, &IDS, || false).unwrap();
            assert_eq!(restored.objective, point.objective);
            assert_eq!(bound, lower);
            assert_eq!(restored.violation, 0.);
        }
    }

    #[test]
    fn either_side_can_supply_the_upper_endpoint_of_a_switch_range() {
        for seed in 0..64 {
            let p = instance(seed, false, false);
            let mut rows = Vec::new();
            let mut lower = Vec::new();
            let mut upper = Vec::new();
            let side = p.row_bounds().lower();

            for r in 0..6 {
                let from = if r < 2 {
                    r
                } else {
                    2 * r - 2 + ((seed >> r) & 1)
                };
                let hi = if r < 2 {
                    f64::INFINITY
                } else {
                    -side[if from % 2 == 0 { from + 1 } else { from - 1 }]
                };

                let (js, vs) = p.constraints().row(from);
                lower.push(3. * side[from]);
                upper.push(3. * hi);
                rows.extend(js.iter().zip(vs).map(|(&j, &a)| (r, j as usize, 3. * a)));
            }

            let packed = p
                .with_linear_rows(
                    Csr::from_triplets(6, 8, rows).unwrap(),
                    Bounds::new(lower, upper).unwrap(),
                )
                .unwrap();

            let (expected, lower) = trial(&p, &IDS, || false).unwrap();
            let (pt, bound) = trial(&packed, &IDS, || false).unwrap();
            assert_eq!(bound, lower);
            assert_eq!(pt.objective, expected.objective);
            assert_eq!(pt.violation, 0.);
        }
    }

    #[test]
    fn an_early_crossing_can_constrain_a_much_later_start() {
        let mut rng = 45971u32;
        let mut lag = || {
            rng = rng.wrapping_mul(1664525).wrapping_add(1013904223);
            ((rng >> 24) % 63 + 1) as f64 / 4.
        };

        let mut modes = [0; 2];

        for seed in 0..256 {
            let p = instance(seed, false, false);
            let mut rhs = p.row_bounds().lower().to_vec();

            for pair in rhs[2..].as_chunks_mut::<2>().0 {
                pair[0] = lag() - 100.;
                pair[1] = lag();
            }
            if seed % 4 == 0 {
                // Later cross predecessors imply a delay at least as
                // large. Both state representations should suffice.
                for (early, late) in [(2, 6), (4, 8), (3, 5), (7, 9)] {
                    if rhs[early] > rhs[late] {
                        rhs.swap(early, late);
                    }
                }
            }

            let p = p
                .with_linear_rows(
                    p.constraints().clone(),
                    Bounds::new(rhs, vec![f64::INFINITY; 10]).unwrap(),
                )
                .unwrap();
            let m = Merge::read(&p, &IDS).unwrap();
            let local = m.local().unwrap();
            modes[usize::from(local)] += 1;

            let optimum = enumerate(&p);
            let (point, bound) = trial(&p, &IDS, || false).unwrap();
            assert!(bound.unwrap() <= optimum && point.objective >= optimum);
            assert!(point.objective - bound.unwrap() < 1e-10);
            assert_eq!(point.violation, 0.);
            let (_, full) = merge::<64>(&p, &m, &|| false).unwrap();
            assert!(full <= optimum && optimum - full < 1e-10);

            if local {
                let (_, lean) = merge::<0>(&p, &m, &|| false).unwrap();
                assert!(lean <= optimum && optimum - lean < 1e-10);
            }
        }
        assert!(modes.into_iter().all(|n| n > 40));
    }

    #[test]
    fn zero_or_negative_triangle_cannot_certify_a_merge() {
        let mut p = instance(0, false, false);

        for weight in [0., -1., 0.25] {
            let mut rhs = p.row_bounds().lower().to_vec();
            // Job 2 before 0, 0 before 1, 1 before 2.
            rhs[3] = weight - rhs[0] - (rhs[6] + 100.);
            p.set_row_bounds(Bounds::new(rhs, vec![f64::INFINITY; 10]).unwrap())
                .unwrap();
            assert_eq!(trial(&p, &IDS, || false).is_some(), weight > 0.);
        }
    }

    #[test]
    fn independent_clocks_allow_zero_precedence_and_negative_switch_delays() {
        let mut p = instance(0, false, false);
        let price = enumerate(&p);
        let lo = [2., 0., 0., 12., 0., 0., 0., 0.];
        let mut rhs = p.row_bounds().lower().to_vec();

        for (i, side) in rhs.iter_mut().enumerate() {
            let (cols, a) = p.constraints().row(i);

            for (&j, &v) in cols.iter().zip(a) {
                *side += lo[j as usize] * v;
            }
        }
        assert_eq!(rhs[0], 0.);
        p.set_row_bounds(Bounds::new(rhs, vec![f64::INFINITY; 10]).unwrap())
            .unwrap();
        p.set_var_bounds(Bounds::new(lo.to_vec(), p.var_bounds().upper().to_vec()).unwrap())
            .unwrap();
        let model = Merge::read(&p, &IDS).unwrap();
        assert_eq!(model.local(), Some(true));
        let (point, bound) = trial(&p, &IDS, || false).unwrap();
        assert_eq!(point.violation, 0.);
        assert_eq!(point.objective, price + 40.);
        assert_eq!(bound, Some(point.objective));
    }

    #[test]
    fn incomplete_order_or_non_difference_row_cannot_prove_a_bound() {
        for p in [instance(0, true, false), instance(0, false, true)] {
            assert!(trial(&p, &IDS, || false).is_none());
        }

        assert!(trial(&instance(0, false, false), &IDS, || true).is_none());
    }
}
