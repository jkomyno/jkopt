//! Optional groups of disjunctive difference constraints.
//!
//! An order or reservation can require one of several separations.
//! A positive cycle excludes only the decisions that explain it. Reuse
//! these exclusions in the search for the highest total reward.

use super::super::{
    Incumbent, Problem, candidate,
    integral::{Signs, gcd},
    units,
};

mod capacity;
mod cuts;
mod network;
mod search;

#[cfg(test)]
mod tests;

use network::Distances;
use search::Optimizer;

// The binary decisions in a conflict fit in a word. The difference
// graph may include extra variables absent from the disjunctions.
const MAX: usize = 384;
const PORTS: usize = 192;
const COLS: usize = 4096;
const GROUPS: usize = 768;
const OPTIONS: usize = 8;
const LIMIT: i32 = 1 << 20;
const UNREACHED: i32 = i32::MIN;
const SPAN: i32 = LIMIT * MAX as i32;

#[derive(Clone, Copy, Default)]
struct Arc {
    from: u16,
    to: u16,
    lag: i32,
}

#[derive(Clone, Copy, Default)]
enum Column {
    #[default]
    Free,
    Clock {
        vertex: u16,
        reversed: bool,
    },
    Reward {
        bit: u64,
        one: bool,
    },
    Switch {
        arc: Arc,
        one: bool,
        active: bool,
    },
}

#[derive(Clone, Copy, Default)]
struct OptionArc {
    edge: Arc,
    column: u16,
}

#[derive(Clone, Copy)]
struct Clause {
    requires: u64,
    start: u16,
    block: u8,
    len: u8,
}

struct Choices {
    clauses: Vec<Clause>,
    options: Vec<OptionArc>,
    weights: [u32; 64],
    all: u64,
}

impl Choices {
    fn arms(&self, clause: Clause) -> &[OptionArc] {
        let start = usize::from(clause.start);
        &self.options[start..start + usize::from(clause.len)]
    }

    fn add(&mut self, p: &Problem, row: usize, cols: &[Column], sign: f64, rhs: f64) -> Option<()> {
        let (indices, values) = p.constraints().row(row);

        if values.len() > 64 + OPTIONS {
            return None;
        }
        let unit = values.first()?.abs();
        let mut requires = 0;
        let mut threshold = 1;
        let mut arms = [OptionArc::default(); OPTIONS];
        let mut len = 0;

        // One true literal suffices. Each negative coefficient
        // represents 1 - x, so move its constant to the right.
        for (&j, &value) in indices.iter().zip(values) {
            if value.abs() != unit {
                return None;
            }
            let positive = sign * value > 0.;
            threshold -= i32::from(!positive);

            match cols[j as usize] {
                Column::Reward { bit, one } if one != positive => {
                    requires |= bit;
                }
                Column::Switch { arc, one, .. } if one == positive => {
                    *arms.get_mut(len)? = OptionArc {
                        edge: arc,
                        column: j as u16,
                    };

                    len += 1;
                }
                _ => return None,
            }
        }

        // All listed rewards together require at least one switch.
        // With any one absent, the inequality is automatic.
        if units::quotient(sign * rhs, unit)? != f64::from(threshold) {
            return None;
        }

        // Repeated rows in different units still describe one
        // exclusion. CSR column order and the switch polarities
        // checked above give a canonical list of alternatives.
        let arms = &arms[..len];

        if self.clauses.iter().any(|&old| {
            old.requires == requires
                && self
                    .arms(old)
                    .iter()
                    .map(|r| r.column)
                    .eq(arms.iter().map(|r| r.column))
        }) {
            return Some(());
        }
        if self.clauses.len() == GROUPS {
            return None;
        }

        self.clauses.push(Clause {
            requires,
            start: self.options.len() as u16,
            block: 0,
            len: len as u8,
        });
        self.options.extend_from_slice(arms);
        Some(())
    }
}

// Find a common power-of-two clock unit after stripping each row multiplier.
// If a/b is an exact dyadic, its exponent is the difference of the
// exponents of a and b. The actual division is checked separately.
fn clock_units(p: &Problem, binary: &[bool]) -> Option<(usize, f64, bool)> {
    let mut least = i32::MAX;
    let mut include = |v: f64, offset: i32| {
        if v != 0. && v.is_finite() {
            if !v.is_normal() {
                return None;
            }
            least = least.min(units::parts(v).1 - offset);
        }
        Some(())
    };

    let mut rows = 0;
    let mut signed = false;

    for i in 0..p.num_rows() {
        let (js, values) = p.constraints().row(i);
        let Some(k) = js.iter().position(|&j| !binary[j as usize]) else {
            rows += 1;
            continue;
        };
        let scale = values[k];

        if js.len() > 3 || !scale.is_normal() {
            return None;
        }
        let exponent = units::parts(scale).1;

        for (&j, &a) in js.iter().zip(values) {
            if binary[j as usize] {
                include(a, exponent)?;
            } else if j != js[k] && a == scale {
                signed = true;
            }
        }

        for (_, v) in sides(p, i) {
            include(v, exponent)?;
        }
    }

    if rows == 0 {
        return None;
    }

    let bounds = p.var_bounds();

    for (j, &bit) in binary[..p.num_vars()].iter().enumerate() {
        if !bit {
            include(bounds.lower()[j], 0)?;
            include(bounds.upper()[j], 0)?;
        }
    }

    let tick = if least == i32::MAX {
        1.
    } else if (f64::MIN_EXP - 1..f64::MAX_EXP).contains(&least) {
        2f64.powi(least)
    } else {
        return None;
    };
    Some((rows, tick, signed))
}

// A change of coordinates can reverse individual clocks. Find a
// consistent orientation in each connected component. Only models
// containing a same-sign pair need this pass or its temporary storage.
fn orient(p: &Problem, cols: &mut [Column], vertices: usize) -> Option<()> {
    let mut signs = Signs::new(vertices);

    for i in 0..p.num_rows() {
        let (js, values) = p.constraints().row(i);
        let mut first = None;

        for (&j, &a) in js.iter().zip(values) {
            if let Column::Clock { vertex, .. } = cols[j as usize] {
                let v = usize::from(vertex);

                if let Some((u, b)) = first {
                    if !signs.join(u, v, a == b) {
                        return None;
                    }
                } else {
                    first = Some((v, a));
                }
            }
        }
    }

    for col in cols {
        if let Column::Clock { vertex, reversed } = col {
            *reversed = signs.root(usize::from(*vertex)).1;
        }
    }
    Some(())
}

fn integer(value: f64, tick: f64) -> Option<i32> {
    let v = value / tick;

    if v * tick != value {
        return None;
    }
    (v.abs() <= f64::from(LIMIT) && v.fract() == 0.).then_some(v as i32)
}

// Normalize the objective exactly, including rational costs with a
// common binary64 factor. The cost of every priced clock must be fixed
// by the unconditional graph before any projection.
fn rewards(p: &Problem, ids: &[usize], cols: &mut [Column]) -> Option<Choices> {
    let sign = p.sense().sign();
    let mut common = 0;
    let mut least = i32::MAX;
    let mut count = 0;

    for &j in ids {
        let c = p.objective()[j];

        if c == 0. || matches!(cols[j], Column::Clock { .. }) {
            continue;
        }
        if !c.is_normal() || count == 64 {
            return None;
        }
        cols[j] = Column::Reward {
            bit: 1 << count,
            one: sign * c < 0.,
        };

        let (mantissa, exponent) = units::parts(c);
        common = gcd(common, mantissa);
        least = least.min(exponent);
        count += 1;
    }

    let mut weights = [0; 64];
    let mut all = 0;

    for &j in ids {
        if let Column::Reward { bit, .. } = cols[j] {
            let (mantissa, exponent) = units::parts(p.objective()[j]);
            let factor = 1i64.checked_shl((exponent - least) as u32)?;
            let w = (mantissa / common).checked_mul(factor)?;
            weights[bit.trailing_zeros() as usize] = w.try_into().ok()?;
            all |= bit;
        }
    }
    Some(Choices {
        clauses: Vec::new(),
        options: Vec::new(),
        all,
        weights,
    })
}

struct Model {
    tick: f64,
    columns: Vec<Column>,
    distances: Distances,
    choices: Choices,
}

/// Read a row with at most two clocks and one optional switch.
/// Vertex zero supplies an origin for unary bounds. The weaker lag
/// always applies, even when no clause needs the switch.
fn difference(
    p: &Problem,
    i: usize,
    scale: f64,
    tick: f64,
    columns: &mut [Column],
    graph: &mut Distances,
) -> Option<()> {
    let (indices, values) = p.constraints().row(i);

    for (sign, side) in sides(p, i) {
        let mut from = 0;
        let mut to = 0;
        let mut gate = None;

        for (&j, &value) in indices.iter().zip(values) {
            let j = j as usize;
            let a = sign * value;

            match columns[j] {
                Column::Clock { vertex, reversed } => {
                    let step = if reversed { -a } else { a };

                    if step == scale && to == 0 {
                        to = vertex;
                    } else if step == -scale && from == 0 {
                        from = vertex;
                    } else {
                        return None;
                    }
                }
                Column::Free | Column::Switch { .. } if gate.is_none() => {
                    gate = Some((j, integer(units::quotient(a, scale)?, tick)?));
                }
                _ => return None,
            }
        }

        let lag = integer(units::quotient(sign * side, scale)?, tick)?;
        let mut edge = Arc { from, to, lag };

        if let Some((j, coef)) = gate {
            let shifted = lag - coef;

            if shifted.abs() > LIMIT {
                return None;
            }

            let one = coef < 0;
            edge.lag = lag.max(shifted);

            if let Column::Switch {
                arc, one: previous, ..
            } = columns[j]
            {
                if arc.from != from || arc.to != to || previous != one {
                    return None;
                }

                edge.lag = edge.lag.max(arc.lag);
            }
            columns[j] = Column::Switch {
                arc: edge,
                one,
                active: false,
            };

            edge.lag = lag.min(shifted);
        }
        graph.insert(edge);
    }
    Some(())
}

impl Model {
    fn read(p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Self> {
        let n = p.num_vars();

        if n > COLS
            || ids.len() < 2
            || n.checked_sub(ids.len())? >= MAX
            || p.num_rows() > 8192
            || p.constraints().nnz() > 65_536
            || stop()
        {
            return None;
        }

        let mut binary = [false; COLS];
        let bounds = p.var_bounds();
        let mut priced = 0;
        let mut bits = 0;

        for &j in ids {
            if j >= n {
                return None;
            }
            if bounds.lower()[j] == 0. && bounds.upper()[j] == 1. {
                if std::mem::replace(&mut binary[j], true) {
                    return None;
                }
                priced += usize::from(p.objective()[j] != 0.);
                bits += 1;
            }
        }
        if !(1..=64).contains(&priced) || priced == bits || n - bits >= MAX {
            return None;
        }

        let mut logic = [false; COLS];
        let mut marks = priced;

        for &j in ids {
            logic[j] = binary[j] && p.objective()[j] != 0.;
        }

        for i in 0..p.num_rows() {
            let js = p.constraints().row(i).0;

            if js
                .iter()
                .any(|&j| logic[j as usize] && p.objective()[j as usize] != 0.)
            {
                if js.len() > 64 + OPTIONS {
                    return None;
                }
                for &j in js {
                    if !binary[j as usize] {
                        return None;
                    }
                    if !std::mem::replace(&mut logic[j as usize], true) {
                        marks += 1;
                    }
                }
            }
        }

        // A two-value integer clock can look binary after an origin
        // change. The bits occurring together with a priced bit must
        // be logical variables. Try that interpretation first, then
        // accommodate switches used only in mandatory groups.
        if marks > priced
            && marks < bits
            && n - marks < MAX
            && let Some(model) = Self::parse(p, ids, stop, &logic, marks, priced)
        {
            return Some(model);
        }

        Self::parse(p, ids, stop, &binary, bits, priced)
    }

    fn parse(
        p: &Problem,
        ids: &[usize],
        stop: &impl Fn() -> bool,
        binary: &[bool],
        bits: usize,
        priced: usize,
    ) -> Option<Self> {
        let n = p.num_vars();
        let bounds = p.var_bounds();
        let clocks = n - bits;

        if !(1..MAX).contains(&clocks) || stop() {
            return None;
        }

        let (rows, tick, signed) = clock_units(p, binary)?;

        let mut columns = vec![Column::Free; n];
        let mut index = 0;

        for (j, col) in columns.iter_mut().enumerate() {
            if !binary[j] {
                index += 1;
                *col = Column::Clock {
                    vertex: index,
                    reversed: false,
                };
            }
        }

        if signed {
            orient(p, &mut columns, clocks + 1)?;
        }

        let mut graph = Distances::new(clocks + 1);

        for (j, &col) in columns.iter().enumerate() {
            let Column::Clock {
                vertex: index,
                reversed,
            } = col
            else {
                continue;
            };
            let (lo, hi) = if reversed {
                (-bounds.upper()[j], -bounds.lower()[j])
            } else {
                (bounds.lower()[j], bounds.upper()[j])
            };

            if lo.is_finite() {
                graph.insert(Arc {
                    from: 0,
                    to: index,
                    lag: integer(lo, tick)?,
                });
            }
            if hi.is_finite() {
                graph.insert(Arc {
                    from: index,
                    to: 0,
                    lag: integer(-hi, tick)?,
                });
            }
        }

        let mut choices = rewards(p, ids, &mut columns)?;

        for i in 0..p.num_rows() {
            let (js, vs) = p.constraints().row(i);

            if let Some(k) = js.iter().position(|&j| !binary[j as usize]) {
                difference(p, i, vs[k].abs(), tick, &mut columns, &mut graph)?;
            }
        }

        choices.clauses.reserve(rows.min(GROUPS));
        choices.options.reserve(bits - priced);

        // Count distinct implications only after checking all
        // physical switches, including repeated or rescaled rows.
        for i in 0..p.num_rows() {
            if p.constraints()
                .row(i)
                .0
                .iter()
                .any(|&j| !binary[j as usize])
            {
                continue;
            }

            for (sign, side) in sides(p, i) {
                choices.add(p, i, &columns, sign, side)?;
            }
        }

        if choices.options.is_empty() {
            return None;
        }

        graph.close(stop)?;

        for (j, col) in columns.iter().enumerate() {
            if let Column::Clock { vertex: v, .. } = *col
                && p.objective()[j] != 0.
                && !graph.fixed(0, v)
            {
                return None;
            }
        }

        Some(Self {
            columns,
            distances: graph,
            tick,
            choices,
        })
    }

    fn solve(mut self, p: &Problem, ids: &[usize], stop: &impl Fn() -> bool) -> Option<Incumbent> {
        let graph = self.distances.project(&mut self.choices, stop)?;
        let mut optimizer = Optimizer::new(&self.choices, graph, stop);
        let mask = optimizer.maximum()?;

        // Every selected switch is supported by the same solution
        // of the projected graph. Mark the original switches before
        // freeing the search buffers and allocating the final point.
        for &group in &self.choices.clauses {
            if group.requires & mask != group.requires {
                continue;
            }

            let j = usize::from(
                self.choices
                    .arms(group)
                    .iter()
                    .find(|r| optimizer.supports(r.edge))?
                    .column,
            );

            let Column::Switch { active, .. } = &mut self.columns[j] else {
                return None;
            };
            *active = true;
        }

        drop(optimizer);

        let point = self.distances.lift(&self.columns, stop)?;

        let x = self
            .columns
            .iter()
            .map(|&col| match col {
                Column::Clock { vertex, reversed } => {
                    let time = point[usize::from(vertex)] - point[0];
                    self.tick * f64::from(if reversed { -time } else { time })
                }
                Column::Reward { bit, one } => f64::from((mask & bit != 0) == one),
                Column::Switch { one, active, .. } => f64::from(active == one),
                Column::Free => 0.,
            })
            .collect();

        candidate(p, x, ids, 0.)
    }
}

fn sides(p: &Problem, i: usize) -> impl Iterator<Item = (f64, f64)> {
    let bounds = p.row_bounds();
    [(1., bounds.lower()[i]), (-1., bounds.upper()[i])]
        .into_iter()
        .filter(|v| v.1.is_finite())
}

pub(in crate::pdlp::milp) fn solve(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    let model = Model::read(p, ids, &stop)?;
    model.solve(p, ids, &stop)
}
