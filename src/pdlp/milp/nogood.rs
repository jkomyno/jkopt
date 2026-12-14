//! Short disjunctions learned from infeasible LP relaxations. A ray
//! nominates a conflict. Only a strict, outward-rounded contradiction
//! on a box with all other decisions undone can enter the pool.

use super::Problem;
use super::rounding::{product, sum};

const WIDTH: usize = 8;
const CAPACITY: usize = 64;

#[derive(Clone, Copy, Debug, PartialEq)]
enum Literal {
    AtLeast(usize, f64),
    AtMost(usize, f64),
}

impl Literal {
    fn column(self) -> usize {
        match self {
            Self::AtLeast(j, _) | Self::AtMost(j, _) => j,
        }
    }
}

#[derive(Default)]
struct Clause {
    terms: Vec<Literal>,
}

impl Clause {
    // Forbid the conjunction. One undecided literal must be false if
    // all others hold. More than one undecided leaves the box unchanged.
    fn propagate(&self, lo: &mut [f64], hi: &mut [f64]) -> bool {
        let mut last = None;

        for &term in &self.terms {
            let undecided = match term {
                Literal::AtLeast(j, l) => {
                    if hi[j] < l {
                        return true;
                    }
                    lo[j] < l
                }
                Literal::AtMost(j, u) => {
                    if lo[j] > u {
                        return true;
                    }
                    hi[j] > u
                }
            };

            if undecided && last.replace(term).is_some() {
                return true;
            }
        }

        match last {
            None => false,
            Some(Literal::AtLeast(j, l)) => {
                hi[j] = l - 1.;
                lo[j] <= hi[j]
            }
            Some(Literal::AtMost(j, u)) => {
                lo[j] = u + 1.;
                lo[j] <= hi[j]
            }
        }
    }
}

pub(super) struct Conflicts {
    root: Vec<(f64, f64)>,
    integer: Vec<bool>,
    clauses: Vec<Clause>,
    next: usize,
}

impl Conflicts {
    pub fn new(lo: &[f64], hi: &[f64], ids: &[usize]) -> Self {
        let mut integer = vec![false; lo.len()];

        for &j in ids {
            integer[j] = true;
        }
        Self {
            root: lo.iter().copied().zip(hi.iter().copied()).collect(),
            integer,
            clauses: Vec::new(),
            next: 0,
        }
    }

    pub fn propagate(&self, lo: &mut [f64], hi: &mut [f64]) -> bool {
        self.clauses.iter().all(|c| c.propagate(lo, hi))
    }

    pub fn learn(&mut self, p: &Problem, y: &[f64]) {
        let Some(clause) = self.derive(p, y) else {
            return;
        };

        if self.clauses.iter().any(|c| c.terms == clause.terms) {
            return;
        }

        if self.clauses.len() < CAPACITY {
            self.clauses.push(clause);
        } else {
            self.clauses[self.next] = clause;
            self.next = (self.next + 1) % CAPACITY;
        }
    }

    // At any feasible point, y'(z - Ax) = 0. Its independent box
    // minimum is positive if a subset of node bounds alone conflicts.
    fn derive(&self, p: &Problem, y: &[f64]) -> Option<Clause> {
        let mut reduced = vec![(0., 0.); p.num_vars()];
        let rows = p.row_bounds();
        let mut gap = 0.;

        for (i, &price) in y.iter().enumerate() {
            if price == 0. {
                continue;
            }
            let side = if price > 0. {
                rows.lower()[i]
            } else {
                rows.upper()[i]
            };
            gap = sum(gap, product(price, side).0).0;
            let (js, vs) = p.constraints().row(i);

            for (&j, &v) in js.iter().zip(vs) {
                let (l, u) = &mut reduced[j as usize];
                let (a, b) = product(-price, v);
                *l = sum(*l, a).0;
                *u = sum(*u, b).1;
            }
        }

        let node = p.var_bounds();
        let mut gains = Vec::new();

        for (j, (a, b)) in reduced.into_iter().enumerate() {
            if !a.is_finite() || !b.is_finite() {
                return None;
            }
            if a == 0. && b == 0. {
                continue;
            }

            let (l, u) = self.root[j];
            let at = |x| product(if x < 0. { b } else { a }, x).0;
            let (left, right) = (at(l), at(u));

            if !left.is_finite() || !right.is_finite() {
                return None;
            }
            let base = left.min(right);
            gap = sum(gap, base).0;

            if !self.integer[j] {
                continue;
            }

            let (lo, hi) = (node.lower()[j], node.upper()[j]);
            // Unit propagation must be able to represent the exact
            // predecessor or successor of the forbidden endpoint.
            let exact = |v: f64| v.fract() == 0. && v.abs() < (1_u64 << 53) as f64;
            let (term, value) = if a > 0. && lo > l && exact(lo) {
                (Literal::AtLeast(j, lo), at(lo))
            } else if b < 0. && hi < u && exact(hi) {
                (Literal::AtMost(j, hi), at(hi))
            } else {
                continue;
            };

            let gain = sum(value, -base).0;

            if gain > 0. && gain.is_finite() {
                gains.push((gain, term));
            }
        }

        gains.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
        let mut clause = Clause::default();

        for (gain, term) in gains.into_iter().take(WIDTH) {
            clause.terms.push(term);
            gap = sum(gap, gain).0;

            if gap > 0. && gap.is_finite() {
                clause.terms.sort_unstable_by_key(|term| term.column());
                return Some(clause);
            }
        }
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn a_two_row_ray_forgets_unrelated_branches_and_propagates_on_both_sides() {
        // 2x - z <= 0, z - 3y <= 1. The combination excludes x >= 1
        // together with y <= 0, independent of the third integer w.
        let mut p = Problem::minimize(
            vec![0.; 4],
            Csr::from_triplets(2, 4, [(0, 0, 2.), (0, 3, -1.), (1, 3, 1.), (1, 1, -3.)]).unwrap(),
            Bounds::at_most(vec![0., 1.]).unwrap(),
            Bounds::new(vec![1., -1., 0., -10.], vec![3., 0., 0., 10.]).unwrap(),
        )
        .unwrap();

        let mut pool = Conflicts::new(&[-2., -1., 0., -10.], &[3., 3., 1., 10.], &[0, 1, 2]);

        for scale in [2_f64.powi(-60), 1., 2_f64.powi(60)] {
            pool.learn(&p, &[-scale, -scale]);
        }
        assert_eq!(pool.clauses.len(), 1);
        assert_eq!(
            pool.clauses[0].terms,
            [Literal::AtLeast(0, 1.), Literal::AtMost(1, 0.)]
        );

        for x in -2..=3 {
            for y in -1..=3 {
                let mut l = [f64::from(x), -1., 1., -10.];
                let mut u = [3., f64::from(y), 1., 10.];
                let possible = pool.propagate(&mut l, &mut u);
                assert_eq!(possible, x < 1 || y > 0);

                if possible {
                    assert_eq!(l[1], if x >= 1 { 1. } else { -1. });
                    assert_eq!(u[0], if y <= 0 { 0. } else { 3. });
                }
            }
        }

        // At equality the same ray is no longer a proof.
        p.set_row_bounds(Bounds::at_most(vec![0., 2.]).unwrap())
            .unwrap();
        assert!(pool.derive(&p, &[-1., -1.]).is_none());
        assert!(pool.derive(&p, &[1., 1.]).is_none());
    }

    #[test]
    fn a_small_coefficient_cannot_be_rounded_out_of_a_conflict() {
        // x + eps*y <= 1 conflicts only when both bits are set. Adding
        // eps to one and rounding to nearest loses the difference.
        let eps = 2_f64.powi(-54);
        let p = Problem::minimize(
            vec![0.; 2],
            Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, eps)]).unwrap(),
            Bounds::at_most(vec![1.]).unwrap(),
            Bounds::equal_to(vec![1.; 2]).unwrap(),
        )
        .unwrap();

        let mut pool = Conflicts::new(&[0.; 2], &[1.; 2], &[0, 1]);
        pool.learn(&p, &[-1.]);

        let mut hi = [1., 1.];
        assert!(pool.propagate(&mut [1., 0.], &mut hi));
        assert_eq!(hi, [1., 0.]);
        let mixed = Conflicts::new(&[0.; 2], &[1.; 2], &[0]);
        assert!(mixed.derive(&p, &[-1.]).is_none());
    }
}
