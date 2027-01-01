//! Interpret disjunctions between two rectangles without relying on
//! variable order. Membership in several pairs identifies a rectangle.
//! Comparisons along an axis must connect columns of that axis.

use super::Problem;

#[derive(Clone, Copy)]
pub(super) struct Separation {
    pub(super) from: usize,
    pub(super) to: usize,
    pub(super) distance: i32,
    zero: bool,
}

pub(super) fn integer(v: f64) -> Option<i32> {
    (v.fract() == 0. && v.abs() <= 1_000_000.).then_some(v as i32)
}

pub(super) fn agree<T: Eq + Copy>(slot: &mut Option<T>, value: T) -> Option<()> {
    (*slot.get_or_insert(value) == value).then_some(())
}

// Normalize the side of a row that gives "to - from >= minimum".
// A switch with positive coefficient tightens the row at zero.
// Its activating endpoint must agree with the covering literal.
pub(super) fn difference(p: &Problem, row: usize, switch: Option<usize>) -> Option<Separation> {
    let (cols, values) = p.constraints().row(row);
    let bounds = p.row_bounds();
    let (sign, rhs) = if bounds.lower()[row].is_finite() {
        (1., bounds.lower()[row])
    } else {
        (-1., -bounds.upper()[row])
    };

    let mut distance = integer(rhs)?;
    let mut zero = false;
    let (mut from, mut to) = (None, None);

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
        } else if v == 1. {
            to = Some(j);
        } else if v == -1. {
            from = Some(j);
        } else {
            return None;
        }
    }
    Some(Separation {
        from: from?,
        to: to?,
        distance,
        zero,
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

struct Coordinate {
    owners: u32,
    component: u16,
    width: Option<u8>,
}

pub(super) struct Spatial {
    columns: Vec<Coordinate>,
}

impl Spatial {
    pub(super) fn new(n: usize) -> Self {
        Self {
            columns: (0..n)
                .map(|j| Coordinate {
                    owners: u32::MAX,
                    component: j as u16,
                    width: None,
                })
                .collect(),
        }
    }

    pub(super) fn owners(&self, j: usize) -> u32 {
        self.columns[j].owners
    }

    pub(super) fn width(&self, j: usize) -> Option<u8> {
        self.columns[j].width
    }

    pub(super) fn record(&mut self, p: &Problem, e: Separation, pair: u32) -> Option<()> {
        let (i, j) = (e.from, e.to);
        self.columns[i].owners &= pair;
        self.columns[j].owners &= pair;
        // Measure each position from its own lower bound. On a
        // narrow axis only some columns may be translated to [0,1].
        // Retain the original edge for testing the lifted positions.
        let lower = p.var_bounds().lower();
        let width = e.distance + integer(lower[i])? - integer(lower[j])?;
        let width = u8::try_from(width).ok().filter(|&v| v > 0)?;
        agree(&mut self.columns[i].width, width)?;
        let (a, b) = (self.columns[i].component, self.columns[j].component);

        if a != b {
            for c in &mut self.columns {
                if c.component == b {
                    c.component = a;
                }
            }
        }
        Some(())
    }

    pub(super) fn assign(
        &self,
        p: &Problem,
        mut claim: impl FnMut(usize, usize, usize) -> Option<()>,
    ) -> Option<[u8; 2]> {
        let mut axes = [None; 2];
        let mut sizes = [None; 2];
        let b = p.var_bounds();

        for (j, c) in self.columns.iter().enumerate() {
            let owner = c.owners;

            if owner == u32::MAX {
                continue;
            }
            if !owner.is_power_of_two() {
                return None;
            }
            let job = owner.trailing_zeros() as usize;
            let side = axes
                .iter()
                .position(|v| v.is_none_or(|x| x == c.component))?;
            axes[side] = Some(c.component);
            claim(job, side, j)?;
            let low = integer(b.lower()[j])?;
            let high = integer(b.upper()[j])?;

            let width = i32::from(c.width?);
            agree(&mut sizes[side], u8::try_from(high - low + width).ok()?)?;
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
        let z = group.iter().find(|z| {
            z.edge(edges)
                .is_some_and(|e| x[e.to] - x[e.from] >= f64::from(e.distance))
        })?;
        x[z.column()] = f64::from(!z.zero);
    }
    Some(())
}
