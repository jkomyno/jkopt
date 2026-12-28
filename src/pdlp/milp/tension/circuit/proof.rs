//! Bounds in duration space. Every signed circuit has length divisible
//! by the period. Shortest paths propose inequalities for these residues.
//! All pruning bounds are checked using integer row combinations.

mod basis;
mod closure;

use super::{Edge, Graph, LIMIT, Problem};
use crate::pdlp::milp::MilpSolution;
use basis::Basis;

const MAX: usize = u8::MAX as usize + 1;
const TERMS: usize = 24;
type Point = [f64; MAX];

#[derive(Default, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Term {
    col: u8,
    coeff: i16,
}

#[derive(Clone, Copy)]
struct Row {
    terms: [Term; TERMS],
    len: u8,
    rhs: i32,
    norm: f64,
}

impl Row {
    fn new(rhs: i32) -> Self {
        Self {
            terms: [Term::default(); TERMS],
            len: 0,
            rhs,
            norm: 0.,
        }
    }
    fn push(&mut self, j: usize, a: i32) -> Option<()> {
        if a != 0 {
            *self.terms.get_mut(self.len as usize)? = Term {
                col: j.try_into().ok()?,
                coeff: a.try_into().ok()?,
            };
            self.len += 1;
        }
        Some(())
    }
    fn entries(&self) -> &[Term] {
        &self.terms[..self.len as usize]
    }
    fn finish(mut self) -> Option<Self> {
        if self.len == 0 {
            return None;
        }
        self.norm = 1.
            / self
                .entries()
                .iter()
                .map(|t| f64::from(t.coeff).powi(2))
                .sum::<f64>()
                .sqrt();
        Some(self)
    }
    #[inline]
    fn activity(&self, x: &Point) -> f64 {
        self.entries()
            .iter()
            .map(|t| x[t.col as usize] * f64::from(t.coeff))
            .sum()
    }
    #[inline]
    fn violation(&self, x: &Point) -> f64 {
        (f64::from(self.rhs) - self.activity(x)) * self.norm
    }
}

struct Budget<'a> {
    nodes: u64,
    steps: u64,
    stop: &'a dyn Fn() -> bool,
}

impl Budget<'_> {
    fn begin(&mut self) -> Option<()> {
        if (self.stop)() {
            return None;
        }
        self.nodes = self.nodes.checked_sub(1)?;
        Some(())
    }
    fn pivot(&mut self) -> Option<()> {
        if self.steps.is_multiple_of(64) && (self.stop)() {
            return None;
        }
        self.steps = self.steps.checked_sub(1)?;
        Some(())
    }
}

// For a common uniform shift t, floor(phase + t) preserves each
// difference in expectation. Rounding the RHS of one circuit changes
// just its closing duration by at most d. Its rounded value can miss
// the box on a set of shifts of measure at most d, by at most one.
// Thus with total perturbation e, expected integer cost is at least
// (1-e)*bound - e*sum(prices). Moving back to the original right hand
// sides costs at most another e*sum(prices).
struct Scale {
    divisor: i32,
    error: f64,
    mass: f64,
    prices: f64,
}

fn plus(a: f64, b: f64) -> f64 {
    if b == 0. { a } else { (a + b).next_up() }
}

impl Scale {
    fn choose(graph: &Graph, p: &Problem) -> Option<Self> {
        let mass = graph
            .chords
            .iter()
            .fold(0., |s, e| plus(s, e.correction.abs()));
        let mut best = None;
        let mut least = f64::INFINITY;

        for divisor in 1..=64 {
            let d = f64::from(divisor);
            let mut prices = 0.;
            let mut error = 0.;
            for e in &graph.edges {
                let c = p.objective()[e.column];
                let w = (c * d).round();
                if w > 1_000_000. {
                    return best;
                }
                prices += w;
                let diff = c.mul_add(d, -w).abs();
                if diff > 0. {
                    error = plus(error, (diff.next_up() * f64::from(e.width)).next_up());
                }
            }
            if error / d < least * (1. - 1e-8) {
                least = error / d;
                best = Some(Self {
                    divisor,
                    error,
                    mass,
                    prices,
                });
                if error == 0. {
                    break;
                }
            }
        }
        best
    }
    fn lower(&self, bound: i64) -> f64 {
        let d = f64::from(self.divisor);
        let b = bound as f64;
        if self.mass == 0. && self.error == 0. && bound % i64::from(self.divisor) == 0 {
            return b / d;
        }
        let loss = plus(self.error, (self.mass * (b + 2. * self.prices)).next_up());
        ((b - loss).next_down() / d).next_down().max(0.)
    }
}

struct Model {
    n: usize,
    period: i32,
    edges: Vec<Edge>,
}

impl Model {
    fn new(graph: &Graph, p: &Problem, scale: &Scale) -> Self {
        let mut edges = graph.edges.clone();
        for e in &mut edges {
            e.origin = e.origin.rem_euclid(graph.period);
            e.price = (p.objective()[e.column] * f64::from(scale.divisor)).round() as i32;
        }
        edges.sort_unstable_by_key(|e| (e.a, e.b, e.origin, e.width, e.price));
        Self {
            n: graph.n,
            period: graph.period,
            edges,
        }
    }

    fn bounds(&self) -> Vec<Row> {
        let mut rows = Vec::with_capacity(2 * self.edges.len());
        for (i, e) in self.edges.iter().enumerate() {
            for (s, rhs) in [(1, 0), (-1, -e.width)] {
                let mut row = Row::new(rhs);
                row.push(i, s).expect("one term in range");
                rows.push(row.finish().expect("nonempty box bound"));
            }
        }
        rows
    }
}

pub(super) fn strengthen(
    graph: &Graph,
    p: &Problem,
    result: &mut MilpSolution,
    nodes: u64,
    steps: u64,
    stop: &dyn Fn() -> bool,
) {
    if graph.edges.len() > MAX || p.offset() != 0. || stop() {
        return;
    }
    let Some(scale) = Scale::choose(graph, p) else {
        return;
    };
    let model = Model::new(graph, p, &scale);
    let mut budget = Budget {
        nodes: nodes - result.nodes,
        steps: steps - result.iterations,
        stop,
    };
    let mut lower = 0;
    closure::generate(&model, &mut budget, &mut lower);
    result.nodes = nodes - budget.nodes;
    result.iterations = steps - budget.steps;
    if let Some(point) = &result.incumbent {
        result.best_bound = Some(scale.lower(lower).min(point.objective));
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::random_index;

    fn sample(seed: u64) -> Model {
        let mut draw = random_index(seed);
        let n = 3 + draw(3);
        let period = 2 + draw(6) as i32;
        let mut edges = Vec::new();
        let phase: Vec<_> = (0..n).map(|_| draw(period as usize) as i32).collect();
        for j in 0..n + draw(6) + 1 {
            let a = if j < n { j } else { draw(n) };
            let b = if j < n {
                (j + 1) % n
            } else {
                (a + 1 + draw(n - 1)) % n
            };
            let width = draw(period as usize) as i32;
            let origin = (phase[b] - phase[a] - draw(width as usize + 1) as i32).rem_euclid(period);
            edges.push(Edge {
                a,
                b,
                origin,
                width,
                price: draw(12) as i32,
                column: j,
            });
        }
        Model { n, period, edges }
    }

    fn enumerate(model: &Model, mut visit: impl FnMut(&Point, i64)) {
        let mut time = [0; LIMIT];
        let mut x = [0.; MAX];
        'next: for mut value in 0..model.period.pow((model.n - 1) as u32) {
            for t in &mut time[1..model.n] {
                *t = value % model.period;
                value /= model.period;
            }
            let mut cost = 0;
            for (i, e) in model.edges.iter().enumerate() {
                let d = (time[e.b] - time[e.a] - e.origin).rem_euclid(model.period);
                if d > e.width {
                    continue 'next;
                }
                x[i] = f64::from(d);
                cost += i64::from(e.price * d);
            }
            visit(&x, cost);
        }
    }

    #[test]
    fn all_walk_cuts_hold_on_each_feasible_phase_assignment() {
        let mut cuts = 0;
        for seed in 1..=192 {
            let model = sample(seed * 157);
            let mut budget = Budget {
                nodes: 100,
                steps: 10000,
                stop: &|| false,
            };
            let mut lower = 0;
            let (rows, _) = closure::generate(&model, &mut budget, &mut lower).unwrap();
            cuts += rows.len() - 2 * model.edges.len();
            let mut feasible = false;
            enumerate(&model, |x, cost| {
                feasible = true;
                for row in &rows {
                    assert!(row.activity(x) >= f64::from(row.rhs));
                }
                assert!(lower <= cost);
            });
            assert!(feasible);
        }
        assert!(cuts > 300);
    }
}
