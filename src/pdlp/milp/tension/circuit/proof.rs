//! Bounds in duration space. Every signed circuit has length divisible
//! by the period. Shortest paths propose inequalities for these residues.
//! All pruning bounds are checked using integer row combinations.

mod basis;
mod closure;
mod project;
mod search;
mod split;

use crate::pdlp::milp::integral::gcd;

use super::{Edge, Graph, LIMIT, Phases, Problem};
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

// Keep the cached pivot slot, pricing data and the first few terms
// together. A tight row needs only the slot and most walks are short.
#[derive(Clone, Copy)]
#[repr(C)]
struct Row {
    norm: f64,
    rhs: i32,
    len: u8,
    // Last pivot position. May be stale after a rollback.
    slot: u8,
    stride: u8,
    terms: [Term; TERMS],
}

impl Row {
    fn new(rhs: i32) -> Self {
        Self {
            terms: [Term::default(); TERMS],
            len: 0,
            slot: 0,
            stride: 1,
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

    // A duration equals a difference of phases minus its origin
    // modulo P. Collect the coefficient of each phase. A common
    // divisor with the offset and period divides every possible slack.
    fn stride(&self, model: &Model) -> u8 {
        let mut net = [0_i64; LIMIT];
        let mut offset = i64::from(self.rhs);

        for term in self.entries() {
            let e = &model.edges[term.col as usize];
            let c = i64::from(term.coeff);
            net[e.a] -= c;
            net[e.b] += c;
            offset += c * i64::from(e.origin);
        }
        let mut g = gcd(i64::from(model.period), offset.abs());

        for v in &net[..model.n] {
            if g == 1 {
                break;
            }
            g = gcd(g, v.abs());
        }
        g as u8
    }

    #[inline]
    fn activity(&self, x: &Point) -> f64 {
        // Group four loads at a time. Preserve the left-to-right sum
        // because even a different tie can change the next pivot.
        let add = |t: &Term| x[t.col as usize] * f64::from(t.coeff);
        let mut value = -0.;
        let mut terms = self.entries();

        while let [a, b, c, d, tail @ ..] = terms {
            value += add(a);
            value += add(b);
            value += add(c);
            value += add(d);
            terms = tail;
        }
        for t in terms {
            value += add(t);
        }
        value
    }

    #[inline]
    fn violation(&self, x: &Point) -> f64 {
        (f64::from(self.rhs) - self.activity(x)) * self.norm
    }
}

// The first row wins ties. The two bounds for each duration
// precede all general cuts in the pricing order.
#[derive(Clone, Copy, Debug, PartialEq)]
struct Violation {
    distance: f64,
    row: Option<usize>,
}

impl Violation {
    const NONE: Self = Self {
        distance: 1e-6,
        row: None,
    };

    #[inline]
    fn consider(&mut self, row: usize, distance: f64) {
        if distance > self.distance {
            self.distance = distance;
            self.row = Some(row);
        }
    }

    #[inline]
    fn duration(&mut self, i: usize, value: f64, width: f64) {
        let distance = (-value).max(value - width);
        self.consider(2 * i + usize::from(value > 0.), distance);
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

    // Check cancellation and the step limit before pricing a row.
    // Charge the step only if we still need the pivot test.
    fn remaining_after_pivot(&self) -> Option<u64> {
        if self.steps.is_multiple_of(64) && (self.stop)() {
            return None;
        }
        self.steps.checked_sub(1)
    }

    fn pivot(&mut self) -> Option<()> {
        self.steps = self.remaining_after_pivot()?;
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

    fn bounds(&self, extra: usize) -> Vec<Row> {
        let mut rows = Vec::with_capacity(2 * self.edges.len() + extra);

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
    ids: &[usize],
    result: &mut MilpSolution,
    nodes: u64,
    settings: &crate::Settings,
    start: crate::pdlp::Instant,
) {
    let stop = || settings.expired(start);
    let steps = settings.iteration_limit;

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
        stop: &stop,
    };

    let mut lower = 0;

    if let Some(root) = closure::generate(&model, &mut budget, &mut lower)
        && let Some(point) = &result.incumbent
    {
        // The incumbent supplies only a proposed cutoff. The search
        // has to exclude every lower integer cost independently.
        let cost = |x: &[f64]| {
            model
                .edges
                .iter()
                .map(|e| i64::from(e.price) * x[e.column].round() as i64)
                .sum()
        };
        let target = cost(&point.x);
        search::prove(&model, root, target, &mut budget, &mut lower, |time| {
            let point = graph.point(p, ids, time, settings.tolerance)?;
            let value = cost(&point.x);

            if result.improves(&point, 1., 0.) {
                result.set_incumbent(point, start);
            }

            Some(value)
        });
    }
    result.nodes = nodes - budget.nodes;
    result.iterations = steps - budget.steps;

    if let Some(point) = &result.incumbent {
        result.best_bound = Some(scale.lower(lower).min(point.objective));
    }
}

#[cfg(test)]
mod tests;
