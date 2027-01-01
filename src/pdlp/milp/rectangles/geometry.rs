//! Interpret disjunctions between two rectangles without relying on
//! variable order. Membership in several pairs identifies a rectangle.
//! Comparisons along an axis must connect columns of that axis.

use super::{MAX_COLUMNS, N, Problem};

#[derive(Clone, Copy, PartialEq, Eq)]
enum Form {
    Difference,
    Sum,
    NegativeSum,
}

#[derive(Clone, Copy)]
pub(super) struct Separation {
    from: u16,
    to: u16,
    pub(super) distance: i32,
    zero: bool,
    form: Form,
}

impl Separation {
    pub(super) fn endpoints(self) -> (usize, usize) {
        (self.from.into(), self.to.into())
    }

    pub(super) fn is_difference(self) -> bool {
        self.form == Form::Difference
    }

    fn holds(self, x: &[f64]) -> bool {
        let (i, j) = self.endpoints();
        let (a, b) = (x[i], x[j]);
        let value = match self.form {
            Form::Difference => b - a,
            Form::Sum => a + b,
            Form::NegativeSum => -a - b,
        };
        value >= f64::from(self.distance)
    }
}

pub(super) fn integer(v: f64) -> Option<i32> {
    (v.fract() == 0. && v.abs() <= 1_000_000.).then_some(v as i32)
}

pub(super) fn agree<T: Eq + Copy>(slot: &mut Option<T>, value: T) -> Option<()> {
    (*slot.get_or_insert(value) == value).then_some(())
}

pub(super) fn difference(p: &Problem, row: usize, switch: Option<usize>) -> Option<Separation> {
    comparison(p, row, switch).filter(|e| e.is_difference())
}

// Reversing one spatial coordinate turns a difference into a signed sum.
// A switch with positive coefficient tightens the row at zero.
// Its activating endpoint must agree with the covering literal.
pub(super) fn comparison(p: &Problem, row: usize, switch: Option<usize>) -> Option<Separation> {
    let (cols, values) = p.constraints().row(row);
    let bounds = p.row_bounds();
    let (sign, rhs) = if bounds.lower()[row].is_finite() {
        (1., bounds.lower()[row])
    } else {
        (-1., -bounds.upper()[row])
    };

    let mut distance = integer(rhs)?;
    let mut zero = false;
    let mut pair = [(0, 0.); 2];
    let mut terms = pair.iter_mut();

    for (&j, &a) in cols.iter().zip(values) {
        let j = j as usize;
        let v = sign * a;

        if Some(j) == switch {
            if v == 0. {
                return None;
            }
            zero = v > 0.;

            if !zero {
                distance -= integer(v)?;
            }
        } else if v.abs() == 1. {
            *terms.next()? = (j, v);
        } else {
            return None;
        }
    }

    let [(i, u), (j, v)] = pair;
    let (from, to, form) = match (u, v) {
        (-1., 1.) => (i, j, Form::Difference),
        (1., -1.) => (j, i, Form::Difference),
        (1., 1.) => (i, j, Form::Sum),
        (-1., -1.) => (i, j, Form::NegativeSum),
        _ => return None,
    };
    Some(Separation {
        from: from as u16,
        to: to as u16,
        distance,
        zero,
        form,
    })
}

#[derive(Clone, Copy)]
pub(super) struct Literal {
    column: u16,
    zero: bool,
}

impl Literal {
    pub(super) fn column(self) -> usize {
        usize::from(self.column)
    }

    pub(super) fn edge(self, edges: &[Option<Separation>]) -> Option<Separation> {
        edges[self.column()].filter(|e| self.zero == e.zero)
    }
}

// Read sum of literals >= 1 in either row orientation. Both
// rectangle readers bound the number of columns below 2^16.
pub(super) fn choice<const M: usize>(p: &Problem, i: usize) -> Option<[Literal; M]> {
    let (cols, a) = p.constraints().row(i);

    if cols.len() != M || a.iter().any(|v| v.abs() != 1.) {
        return None;
    }

    let b = p.row_bounds();
    let negative = a.iter().filter(|&&v| v < 0.).count();
    let upper = b.lower()[i] != 1. - negative as f64;

    if upper && b.upper()[i] != (M - negative) as f64 - 1. {
        return None;
    }

    Some(std::array::from_fn(|k| Literal {
        column: cols[k] as u16,
        zero: (a[k] < 0.) != upper,
    }))
}

#[derive(Clone, Copy)]
struct Coordinate {
    owners: u32,
    component: u8,
    room: u8,
    reversed: bool,
}

pub(super) struct Spatial {
    // Zero denotes a column outside the spatial graph. Only two
    // coordinates per rectangle can ever be part of a valid graph.
    slot: [u8; MAX_COLUMNS],
    columns: [Coordinate; 2 * N + 1],
    used: usize,
    end: usize,
}

impl Spatial {
    pub(super) fn new(n: usize) -> Option<Self> {
        if n > MAX_COLUMNS {
            return None;
        }
        Some(Self {
            slot: [0; MAX_COLUMNS],
            columns: [Coordinate {
                owners: u32::MAX,
                component: 0,
                room: 0,
                reversed: false,
            }; 2 * N + 1],
            used: 0,
            end: n,
        })
    }

    fn column(&self, j: usize) -> &Coordinate {
        &self.columns[self.slot[j] as usize]
    }

    pub(super) fn owners(&self, j: usize) -> u32 {
        self.column(j).owners
    }

    pub(super) fn reversed(&self, j: usize) -> bool {
        self.column(j).reversed
    }

    pub(super) fn width(&self, p: &Problem, j: usize) -> Option<u8> {
        let b = p.var_bounds();
        let travel = integer(b.upper()[j])? - integer(b.lower()[j])?;
        u8::try_from(i32::from(self.column(j).room) - travel)
            .ok()
            .filter(|&v| v > 0)
    }

    pub(super) fn record(&mut self, p: &Problem, e: Separation, pair: u32) -> Option<()> {
        let (i, j) = e.endpoints();
        // The largest shortfall of a separation over the two independent
        // coordinate domains is the full length of this axis. It equals
        // the first rectangle's width plus all its available travel.
        let bounds = p.var_bounds();
        let lo = bounds.lower();
        let hi = bounds.upper();
        let minimum = match e.form {
            Form::Difference => integer(lo[j])? - integer(hi[i])?,
            Form::Sum => integer(lo[i])? + integer(lo[j])?,
            Form::NegativeSum => -integer(hi[i])? - integer(hi[j])?,
        };

        let room = u8::try_from(e.distance - minimum).ok().filter(|&v| v > 0)?;

        for k in [i, j] {
            if self.slot[k] == 0 {
                self.used += 1;
                let c = self.columns.get_mut(self.used)?;
                c.component = self.used as u8;
                self.slot[k] = c.component;
            }
            let c = &mut self.columns[self.slot[k] as usize];
            c.owners &= pair;

            if c.room != 0 && c.room != room {
                return None;
            }
            c.room = room;
        }

        // A sum needs opposite orientations. The absolute direction
        // of a whole component is arbitrary, so flip it on union.
        let (a, b) = (self.column(i).component, self.column(j).component);
        let flip = self.reversed(i) ^ self.reversed(j) ^ !e.is_difference();

        if a == b {
            return (!flip).then_some(());
        }
        for c in &mut self.columns[1..=self.used] {
            if c.component == b {
                c.component = a;
                c.reversed ^= flip;
            }
        }
        Some(())
    }

    pub(super) fn assign(
        &self,
        mut claim: impl FnMut(usize, usize, usize) -> Option<()>,
    ) -> Option<[u8; 2]> {
        let mut axes = [None; 2];
        let mut sizes = [None; 2];

        for (j, &slot) in self.slot[..self.end].iter().enumerate() {
            if slot == 0 {
                continue;
            }
            let c = &self.columns[slot as usize];
            let owner = c.owners;

            if !owner.is_power_of_two() {
                return None;
            }
            let job = owner.trailing_zeros() as usize;
            let side = axes
                .iter()
                .position(|v| v.is_none_or(|x| x == c.component))?;
            axes[side] = Some(c.component);
            claim(job, side, j)?;
            agree(&mut sizes[side], c.room)?;
        }

        Some([sizes[0]?, sizes[1]?])
    }
}

pub(super) fn select<const M: usize>(
    x: &mut [f64],
    choices: &[[Literal; M]],
    edges: &[Option<Separation>],
) -> Option<()> {
    for (v, e) in x.iter_mut().zip(edges) {
        if let Some(e) = e {
            *v = f64::from(e.zero);
        }
    }

    for group in choices {
        let z = group
            .iter()
            .find(|z| z.edge(edges).is_some_and(|e| e.holds(x)))?;
        x[z.column()] = f64::from(!z.zero);
    }
    Some(())
}
