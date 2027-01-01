//! When primary switches cost nothing, a pricing LP can already
//! carry a feasible assignment in its row multipliers. Only split
//! when two routes used together are mutually exclusive. Bounds
//! are rebuilt from the remaining routes, independently of LP status.

use super::{Bounds, Incumbent, Model, Prices, Problem, Q, Target, candidate};
use crate::{Certificate, Solution};

const SUPPORT_WORK: usize = 512;
const CHILDREN: usize = 24;

struct Search<'a> {
    target: Target<'a>,
    solve: &'a mut dyn FnMut(&Problem) -> Option<Solution>,
    stop: &'a dyn Fn() -> bool,
    note: &'a mut dyn FnMut(),
    left: usize,
    best: Option<Incumbent>,
}

impl Search<'_> {
    fn improve(&mut self, point: Incumbent) {
        if self
            .best
            .as_ref()
            .is_none_or(|x| point.objective < x.objective)
        {
            (self.note)();
            self.best = Some(point);
        }
    }

    fn finished(&self, lower: f64) -> bool {
        (self.stop)()
            || self
                .best
                .as_ref()
                .is_some_and(|x| x.objective - lower <= self.target.tol * x.objective.abs().max(1.))
    }

    fn recover(&mut self, m: &Model, prices: &Prices, y: &[f64]) {
        let Target { p, ids, tol } = self.target;

        if let Some(x) = m.recover(p, prices, y)
            && let Some(point) = candidate(p, x, ids, tol)
        {
            self.improve(point);
        }
    }

    // Every feasible assignment omits at least one member of the
    // pair. Temporarily remove that route from its pricing minimum
    // and relax its dual row. The minimum over both children is a
    // lower bound. On interruption the parent bound always survives.
    fn split(&mut self, m: &mut Model, lp: &Problem, pair: [usize; 2], floor: f64) -> f64 {
        let mut bound = f64::INFINITY;

        for j in pair {
            if self.left == 0 || (self.stop)() {
                return floor;
            }

            let Some((group, pos)) = m.route_position(j) else {
                return floor;
            };
            let choices = m.choices(group);

            if choices.len() == 1 {
                continue;
            }
            choices.remove(pos);
            let result = self.child(m, lp, j, floor);
            m.choices(group).insert(pos, j);
            bound = bound.min(result.unwrap_or(floor));

            if bound <= floor {
                break;
            }
        }
        bound
    }

    fn child(&mut self, m: &mut Model, lp: &Problem, j: usize, floor: f64) -> Option<f64> {
        if !m.fits(None) {
            return Some(f64::INFINITY);
        }

        self.left -= 1;
        let mut child = lp.clone();
        let mut upper = lp.row_bounds().upper().to_vec();
        upper[j] = f64::INFINITY;
        let rows = Bounds::new(lp.row_bounds().lower().to_vec(), upper).ok()?;
        child.set_row_bounds(rows).ok()?;
        let answer = (self.solve)(&child)?;

        if answer.certificate.as_ref().is_some_and(|c| m.overloaded(c)) {
            return Some(f64::INFINITY);
        }

        let prices = m.prices(self.target.p, Some(&answer.x))?;
        let lower = floor.max((prices.lower as f64 / Q).next_down());

        if self.finished(lower) {
            return Some(lower);
        }
        self.recover(m, &prices, &answer.y);
        let pair = m.conflict(&answer.y);

        drop(prices);
        drop(answer);

        if !self.finished(lower)
            && let Some(pair) = pair
        {
            return Some(self.split(m, &child, pair, lower));
        }

        Some(lower)
    }
}

impl Model {
    pub(super) fn free_routes(
        &mut self,
        target: Target<'_>,
        prices: &Prices,
        y: &[f64],
        stop: &dyn Fn() -> bool,
        note: &mut dyn FnMut(),
        solve: &mut dyn FnMut(&Problem) -> Option<Solution>,
    ) -> Option<(Incumbent, f64)> {
        let mut search = Search {
            target,
            solve,
            stop,
            note,
            left: CHILDREN,
            best: None,
        };

        let mut lower = (prices.lower as f64 / Q).next_down();
        search.recover(self, prices, y);

        // A short pass over supports often proves the optimum
        // without solving another relaxation.
        if !search.finished(lower)
            && let Some((point, bound)) =
                self.search(target, prices, stop, &mut *search.note, SUPPORT_WORK)
        {
            search.improve(point);
            lower = lower.max(bound);
        }
        if !search.finished(lower)
            && let Some(pair) = self.conflict(y)
            && let Some(lp) = self.projection(target.p)
        {
            let proof = search.split(self, &lp, pair, lower);

            if proof.is_finite() {
                lower = proof;
            }
        }
        Some((search.best?, lower))
    }

    fn route_position(&self, j: usize) -> Option<(usize, usize)> {
        self.demands
            .iter()
            .map(|d| &d.routes)
            .chain(self.responses.iter().map(|r| &r.branches))
            .enumerate()
            .find_map(|(i, group)| group.iter().position(|&k| k == j).map(|p| (i, p)))
    }

    fn choices(&mut self, i: usize) -> &mut Vec<usize> {
        if i < self.demands.len() {
            &mut self.demands[i].routes
        } else {
            &mut self.responses[i - self.demands.len()].branches
        }
    }

    // Multipliers suggest a disjunction, never a proof. The pair is
    // checked against a switch quota or an exclusive response.
    fn conflict(&self, y: &[f64]) -> Option<[usize; 2]> {
        let used = |j: usize| y.get(j).is_some_and(|&v| v < -1e-8);

        for d in &self.demands {
            for &j in &d.routes {
                if used(j)
                    && let Some(group) = self.conflicts.get(j)
                    && let Some(&k) = group.iter().find(|&&k| used(usize::from(k)))
                {
                    return Some([j, usize::from(k)]);
                }
            }
        }

        for r in &self.responses[1..] {
            let mut active = r.branches.iter().copied().filter(|&j| used(j));

            if let (Some(a), Some(b)) = (active.next(), active.next()) {
                return Some([a, b]);
            }
        }
        None
    }

    // Use a proposed recession direction only to choose nonnegative
    // integer weights. Recheck the combined capacity inequality from
    // scratch. At most 4096 rows, 32 responses and 65536 units, with
    // 32-bit loads and weights, leave ample room in i128.
    fn overloaded(&self, certificate: &Certificate) -> bool {
        let coefficient = |i: usize| match certificate {
            Certificate::Unbounded { direction, .. } => direction.get(i).copied().unwrap_or(0.),
            Certificate::RationalUnbounded { direction, .. } => {
                direction.get(i).copied().unwrap_or(0) as f64
            }
            _ => 0.,
        };

        let first = self.charges.len() + self.demands.len() + self.responses.len() - 1;
        let rows = self.responses.iter().flat_map(|r| &r.limits);
        let max = (first..first + rows.clone().count())
            .map(coefficient)
            .fold(0., f64::max);

        if max <= 0. || !max.is_finite() {
            return false;
        }

        let mut budget = 0i128;
        let mut load = [0i128; super::MAX_ROUTES + 1];

        for (i, row) in rows.enumerate() {
            let w = i128::from((coefficient(first + i) / max * f64::from(u32::MAX)).round() as u32);

            if w == 0 {
                continue;
            }
            budget += w * i128::from(row.capacity);

            for (v, &a) in load.iter_mut().zip(self.load(row)) {
                *v += w * i128::from(a);
            }
        }

        // Every induced unit incurs at least the cheapest branch
        // load. Transfer that amount to its triggering primaries.
        for r in &self.responses[1..] {
            let cheap = r.branches.iter().map(|&j| load[j]).min().unwrap_or(0);

            for (v, &f) in load.iter_mut().zip(&r.takes) {
                *v += cheap * i128::from(f);
            }
        }

        self.demands
            .iter()
            .map(|d| i128::from(d.amount) * d.routes.iter().map(|&j| load[j]).min().unwrap_or(0))
            .sum::<i128>()
            > budget
    }
}

#[cfg(test)]
mod tests {
    use super::super::{Limit, read::entries, tests::instance, trial};
    use super::*;
    use crate::{Csr, Settings, Solver};

    const IDS: &[usize] = &[6, 7, 8, 9, 10, 11];

    fn free_model() -> Problem {
        let mut p = instance(2.5, 1., true);
        let mut cost = p.objective().to_vec();
        cost[6..10].fill(0.);
        p.set_objective(cost).unwrap();
        p
    }

    fn price(lp: &Problem) -> Option<Solution> {
        Some(
            Solver::new_simplex(
                lp,
                Settings {
                    tolerance: 1e-8,
                    ..Settings::default()
                },
            )
            .unwrap()
            .solve(),
        )
    }

    #[test]
    fn recover_the_optimum_from_one_projection() {
        let p = free_model();
        let mut calls = 0;
        let (point, bound) = trial(
            &p,
            IDS,
            1e-8,
            || false,
            || {},
            |lp| {
                calls += 1;
                price(lp)
            },
        )
        .unwrap();
        assert_eq!(calls, 1);
        assert_eq!(point.x[..4], [2.5, 3.5, 2., 0.]);
        assert_eq!(point.objective, 16.25);
        assert!(bound <= 16.25 && 16.25 - bound <= 16.25e-8);
    }

    #[test]
    fn a_direction_only_suggests_weights_for_the_integer_check() {
        let p = free_model();
        let mut model = Model::read(&p, IDS).unwrap();
        // x0 <= 2.5 and x1 <= 3.5 exactly cover six units. Neither
        // row alone can prove a contradiction, even after tightening.
        let offset = model.loads.len();
        model.loads.extend([0, 512, 0, 0, 0, 0, 0]);
        model.responses[0].limits.push(Limit {
            row: 0,
            offset,
            capacity: 1792,
            partial: true,
        });
        let mut ray = vec![0.; 6];
        ray[4..].fill(1.);
        let witness = Certificate::Unbounded {
            feasible: vec![],
            direction: ray,
        };
        assert!(model.fits(None));
        assert!(!model.overloaded(&witness));
        model.responses[0].limits[1].capacity -= 1;
        assert!(model.fits(None));
        assert!(model.overloaded(&witness));
        let mut direction = vec![0; 6];
        direction[4] = 1;
        let single = Certificate::RationalUnbounded {
            numerators: vec![],
            denominator: 1,
            direction,
        };
        assert!(!model.overloaded(&single));
    }

    #[test]
    fn a_missing_child_keeps_the_parent_bound_and_restores_routes() {
        let p = free_model();
        let mut terms = Vec::new();

        for i in 0..p.num_rows() {
            terms.extend(entries(&p, i).map(|(j, a)| (i, j, a)));
        }
        let row = p.num_rows();
        terms.extend([(row, 6, 1.), (row, 7, 1.)]);

        let mut lo = p.row_bounds().lower().to_vec();
        let mut hi = p.row_bounds().upper().to_vec();

        lo.push(f64::NEG_INFINITY);
        hi.push(1.);
        let p = Problem::minimize(
            p.objective().to_vec(),
            Csr::from_triplets(row + 1, p.num_vars(), terms).unwrap(),
            Bounds::new(lo, hi).unwrap(),
            p.var_bounds().clone(),
        )
        .unwrap()
        .with_offset(p.offset())
        .unwrap();
        let mut model = Model::read(&p, IDS).unwrap();
        model.split_tariffs(&p).unwrap();
        let lp = model.projection(&p).unwrap();
        let root = price(&lp).unwrap();
        let pair = model.conflict(&root.y).unwrap();
        assert_eq!(pair, [0, 1]);

        for left in [1, 2] {
            let mut s = Search {
                target: Target {
                    p: &p,
                    ids: IDS,
                    tol: 1e-8,
                },
                solve: &mut price,
                stop: &|| false,
                note: &mut || {},
                left,
                best: None,
            };
            let bound = s.split(&mut model, &lp, pair, 16.);
            // With the second route removed the first can carry
            // only 2.5 of the six units. No second solve is needed.
            assert_eq!(s.left, left - 1);
            assert_eq!(model.demands[0].routes, [0, 1]);
            assert_eq!(s.best.unwrap().objective, 23.5);

            if left == 1 {
                assert_eq!(bound, 16.);
            } else {
                assert!(bound <= 23.5 && 23.5 - bound <= 23.5e-8, "{bound}");
            }
        }
    }
}
