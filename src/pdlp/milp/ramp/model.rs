//! Recover a path of priced inequalities between nonnegative output
//! totals. Each total must have its own set of binary input columns.

use super::super::reduce::{consecutive, shifted};
use super::{Problem, rounding, units};

const MAX_STAGES: usize = 16;
const MAX_COLUMNS: usize = 8192;

#[derive(Clone, Copy)]
pub(super) struct Link {
    pub before: f64,
    pub now: f64,
    pub rhs: f64,
    pub price: f64,
}

pub(super) struct Stage {
    pub total: usize,
    pub choices: Vec<usize>,
    pub limit: Option<Link>,
}

pub(super) struct Packing {
    pub row: usize,
    pub scale: f64,
    pub residual: Option<usize>,
}

pub(super) struct Model {
    pub stages: Vec<Stage>,
    pub packs: Vec<Packing>,
    pub degree: Vec<u16>,
    pub targets: Vec<f64>,
    pub upper: Vec<f64>,
    pub sides: Vec<usize>,
    pub origin: Vec<f64>,
    pub sign: Vec<f64>,
}

// A nonzero price on the upper side of a*u - b*v <= r pays
// for the shortfall in u. Read lower sides in the opposite sign.
// Reject forks and cycles. Parallel limits may use either price.
fn chain(p: &Problem, binary: &[bool], dual: Option<&[f64]>, count: usize) -> Option<Vec<Stage>> {
    let mut links = [None; MAX_STAGES];
    let mut length = 0;

    for i in 0..p.num_rows() {
        if dual.is_some_and(|ys| ys[i] == 0.) {
            continue;
        }

        let ([a, b], [u, v]) = p.constraints().row(i) else {
            continue;
        };
        let (a, b) = (*a as usize, *b as usize);

        if binary[a] || binary[b] || u.signum() == v.signum() {
            continue;
        }

        // Before the LP, the orientation alone is enough for exact
        // profiles. Only priced search spends a loss on unused output.
        let y = match dual {
            Some(ys) => ys[i],
            None if p.row_bounds().upper()[i].is_finite() => -1.,
            None => 1.,
        };

        let (s, rhs) = if y < 0. {
            (1., p.row_bounds().upper()[i])
        } else {
            (-1., -p.row_bounds().lower()[i])
        };
        let (from, to, before, now) = if u * s > 0. {
            (b, a, v * s, u * s)
        } else {
            (a, b, u * s, v * s)
        };

        if !rhs.is_finite() || !(now > 0. && before < 0.) {
            return None;
        }

        if links[..length]
            .iter()
            .flatten()
            .any(|&(j, k, _)| j == from && k == to)
        {
            continue;
        }
        if length >= count - 1 {
            return None;
        }
        links[length] = Some((
            from,
            to,
            Link {
                before,
                now,
                rhs,
                price: y.abs(),
            },
        ));

        length += 1;
    }

    if length + 1 != count {
        return None;
    }
    let links = &links[..length];
    let &(first, _, _) = links
        .iter()
        .flatten()
        .find(|&&(j, _, _)| !links.iter().flatten().any(|&(_, k, _)| j == k))?;

    let mut stages = Vec::with_capacity(count);
    let mut current = first;
    let mut limit = None;

    for t in 0..count {
        if (dual.is_some() && p.objective()[current] != 0.)
            || stages.iter().any(|s: &Stage| s.total == current)
        {
            return None;
        }
        stages.push(Stage {
            total: current,
            choices: Vec::new(),
            limit,
        });

        if t + 1 < count {
            let &(_, next, link) = links.iter().flatten().find(|&&(j, _, _)| j == current)?;
            current = next;
            limit = Some(link);
        }
    }

    Some(stages)
}

// A production equation may be written as several scaled upper and
// lower limits. Accept the intersection only if both sides describe
// exactly the same sum in the same integer coordinates.
#[derive(Clone, Copy)]
struct Definition {
    row: usize,
    scale: f64,
    base: f64,
    upper: bool,
    lower: bool,
}

fn anchor(p: &Problem, j: usize, reverse: bool) -> f64 {
    if reverse {
        p.var_bounds().upper()[j]
    } else {
        p.var_bounds().lower()[j]
    }
}

impl Definition {
    fn read(p: &Problem, row: usize, total: usize, scale: f64) -> Option<Self> {
        let (cols, a) = p.constraints().row(row);
        let terms = cols.iter().zip(a).filter_map(|(&k, &v)| {
            let j = k as usize;

            if j == total {
                return None;
            }
            let b = anchor(p, j, v.signum() == scale.signum());
            (b != 0.).then_some([b, v])
        });

        let sides = p.row_bounds();
        let (l, u) = (sides.lower()[row], sides.upper()[row]);
        let (lower, upper) = (l.is_finite(), u.is_finite());

        if lower && upper && l != u {
            return None;
        }
        let rhs = shifted(if lower { l } else { u }, terms)?;
        let base = units::quotient(rhs, scale)?;

        if base.abs() > super::LIMIT {
            return None;
        }

        let (lower, upper) = if scale > 0. {
            (lower, upper)
        } else {
            (upper, lower)
        };
        Some(Self {
            base,
            row,
            scale,
            lower,
            upper,
        })
    }

    fn matches(self, p: &Problem, next: Self) -> bool {
        let (js, a) = p.constraints().row(self.row);
        let (ks, b) = p.constraints().row(next.row);
        self.base == next.base
            && js == ks
            && a.iter().zip(b).all(|(&x, &y)| {
                units::quotient(x, self.scale)
                    .is_some_and(|v| Some(v) == units::quotient(y, next.scale))
            })
    }
}

fn packing(p: &Problem, i: usize, sign: &mut [f64]) -> Option<f64> {
    let (cols, a) = p.constraints().row(i);
    let unit = a.first()?.abs();

    if unit == 0. || !a.iter().all(|v| v.abs() == unit) {
        return None;
    }

    let rows = p.row_bounds();
    let (lo, hi) = (rows.lower()[i], rows.upper()[i]);

    for (scale, b, other) in [(unit, hi, lo), (-unit, lo, hi)] {
        if !b.is_finite()
            || cols
                .iter()
                .zip(a)
                .any(|(&j, &v)| sign[j as usize] != 0. && v * sign[j as usize] != scale)
        {
            continue;
        }

        let terms = cols.iter().zip(a).filter_map(|(&k, &v)| {
            let b = anchor(p, k as usize, v != scale);
            (b != 0.).then_some([b, v])
        });

        if shifted(b, terms.clone())? == scale && shifted(other, terms)? * scale.signum() <= 0. {
            for (&j, &v) in cols.iter().zip(a) {
                sign[j as usize] = if v == scale { 1. } else { -1. };
            }

            return Some(scale);
        }
    }
    None
}

impl Model {
    pub fn lower(&self, p: &Problem, j: usize) -> f64 {
        let l = p.var_bounds().lower()[j];

        if self.sign[j] == 0. && l > self.origin[j] {
            rounding::sum(l, -self.origin[j]).0
        } else {
            0.
        }
    }

    pub fn slope(&self, j: usize) -> f64 {
        if self.sign[j] < 0. { -1. } else { 1. }
    }

    pub fn read(
        p: &Problem,
        ids: &[usize],
        dual: Option<&[f64]>,
    ) -> Option<(Self, Vec<f64>, Vec<u8>)> {
        let n = p.num_vars();
        let count = n.checked_sub(ids.len())?;

        if !(2..=MAX_STAGES).contains(&count)
            || ids.len() < 4
            || n > MAX_COLUMNS
            || p.num_rows() > 4096
            || dual.is_some_and(|ys| ys.len() != p.num_rows())
            || (dual.is_none() && ids.len() > count * 64)
            || p.constraints().nnz() > 200_000
        {
            return None;
        }
        let vars = p.var_bounds();
        let mut bin = [false; MAX_COLUMNS];

        for &j in ids {
            if !consecutive(vars.lower()[j], vars.upper()[j]) {
                return None;
            }
            bin[j] = true;
        }
        let mut stages = chain(p, &bin, dual, count)?;
        let mut defs: [Option<Definition>; MAX_STAGES] = [None; MAX_STAGES];
        let mut bits = Vec::new();
        let mut sides = Vec::new();

        for i in 0..p.num_rows() {
            let (cols, vs) = p.constraints().row(i);
            let mut aux = cols.iter().zip(vs).filter(|(j, _)| !bin[**j as usize]);
            let Some((&raw, &scale)) = aux.next() else {
                bits.push(i);
                continue;
            };
            let j = raw as usize;

            if aux.next().is_none()
                && cols.len() > 1
                && let Some(d) = Definition::read(p, i, j, scale)
            {
                let s = stages.iter().position(|v| v.total == j)?;

                if let Some(old) = &mut defs[s] {
                    if old.matches(p, d) {
                        old.lower |= d.lower;
                        old.upper |= d.upper;
                        continue;
                    }
                } else {
                    defs[s] = Some(d);
                    continue;
                }
            }
            sides.push(i);
        }

        let mut targets = vec![0.; n];
        let mut upper = vars.upper().to_vec();

        let mut sign = vec![0.; n];

        let mut origin = vec![0.; n];
        let mut previous = 0.;

        for (stage, def) in stages.iter_mut().zip(defs) {
            let def = def?;

            if !def.upper || !def.lower {
                return None;
            }

            let (cols, a) = p.constraints().row(def.row);
            let mut total = 0.;

            for (&raw, &v) in cols.iter().zip(a) {
                let j = raw as usize;

                if j == stage.total {
                    continue;
                }

                let w = units::quotient(-v, def.scale)?;

                if targets[j] != 0. || w == 0. || w.abs() > super::LIMIT {
                    return None;
                }
                sign[j] = w.signum();
                targets[j] = w.abs();
                total = rounding::sum(total, w.abs()).1;
                stage.choices.push(j);
            }

            // The output coordinate may be shifted independently of
            // the switches. Keep its nonnegative increment in the
            // search and translate both ends of each ramp together.
            let j = stage.total;
            origin[j] = def.base;
            upper[j] = if upper[j].is_finite() {
                rounding::sum(upper[j], -def.base).1.min(total)
            } else {
                total
            };

            if !upper[j].is_finite() || upper[j] < 0. {
                return None;
            }

            if let Some(q) = &mut stage.limit {
                q.rhs = shifted(q.rhs, [[q.before, previous], [q.now, def.base]].into_iter())?;

                if q.rhs.abs() > super::LIMIT {
                    return None;
                }
            }

            previous = def.base;
        }

        let mut packs = Vec::new();

        for row in bits {
            if let Some(scale) = packing(p, row, &mut sign) {
                packs.push(Packing {
                    row,
                    scale,
                    residual: None,
                });
            } else {
                sides.push(row)
            }
        }
        if packs.is_empty() {
            return None;
        }

        // Combine prices on duplicate packing rows before counting
        // occurrences. The bound will be recomputed for the new prices.
        let mut raw = dual.unwrap_or_default().to_vec();
        let support = |g: &Packing| p.constraints().row(g.row).0;
        packs.sort_unstable_by(|a, b| support(a).cmp(support(b)));
        packs.dedup_by(|g, h| {
            if support(g) != support(h) {
                return false;
            }
            if !raw.is_empty() {
                raw[h.row] += raw[g.row] * g.scale / h.scale;
                raw[g.row] = 0.;
            }
            true
        });

        let mut domain = vec![super::FREE; n];

        let mut degree = vec![0_u16; n];

        for g in &packs {
            for &j in support(g) {
                degree[j as usize] += 1;
            }
        }

        for &j in ids {
            if sign[j] == 0. {
                sign[j] = 1.;
            }
            origin[j] = anchor(p, j, sign[j] < 0.);
            upper[j] = 1.;

            // An unprofitable zero-output option used only in upper
            // packings can always be removed without hurting a plan.
            if targets[j] == 0. && p.sense().sign() * p.objective()[j] * sign[j] >= 0. {
                domain[j] = 0;
            }
        }
        for &i in &sides {
            for &j in p.constraints().row(i).0 {
                domain[j as usize] = super::FREE;
            }
        }

        for g in &mut packs {
            g.residual = support(g)
                .iter()
                .map(|&v| v as usize)
                .find(|&j| targets[j] == 0. && degree[j] == 1 && domain[j] != 0);
        }

        stages.last_mut()?.choices.extend(
            ids.iter()
                .copied()
                .filter(|&j| targets[j] == 0. && domain[j] != 0),
        );

        Some((
            Self {
                stages,
                packs,
                degree,
                targets,
                upper,
                sides,
                origin,
                sign,
            },
            raw,
            domain,
        ))
    }
}
