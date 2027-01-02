//! Recover a path of priced inequalities between nonnegative output
//! totals. Each total must have its own set of binary input columns.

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
    pub targets: Vec<f64>,
    pub upper: Vec<f64>,
    pub sides: Vec<usize>,
}

// A nonzero price on the upper side of a*u - b*v <= r pays
// for the shortfall in u. Read lower sides in the opposite sign.
// Reject forks and cycles. Parallel limits may use either price.
fn chain(p: &Problem, binary: &[bool], dual: &[f64], count: usize) -> Option<Vec<Stage>> {
    let mut links = [None; MAX_STAGES];
    let mut length = 0;

    for (i, &y) in dual.iter().enumerate() {
        if y == 0. {
            continue;
        }

        let ([a, b], [u, v]) = p.constraints().row(i) else {
            continue;
        };
        let (a, b) = (*a as usize, *b as usize);

        if binary[a] || binary[b] || u.signum() == v.signum() {
            continue;
        }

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
        if p.var_bounds().lower()[current] < 0.
            || p.objective()[current] != 0.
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

impl Model {
    pub fn read(p: &Problem, ids: &[usize], dual: &[f64]) -> Option<Self> {
        let n = p.num_vars();
        let count = n.checked_sub(ids.len())?;

        if !(2..=MAX_STAGES).contains(&count)
            || ids.len() < 4
            || n > MAX_COLUMNS
            || p.num_rows() > 4096
            || dual.len() != p.num_rows()
            || p.constraints().nnz() > 200_000
        {
            return None;
        }
        let vars = p.var_bounds();
        let mut bin = [false; MAX_COLUMNS];

        for &j in ids {
            if vars.lower()[j] != 0. || vars.upper()[j] != 1. {
                return None;
            }
            bin[j] = true;
        }
        let mut stages = chain(p, &bin, dual, count)?;

        let mut targets = vec![0.; n];
        let mut upper = vars.upper().to_vec();
        let rows = p.row_bounds();
        let mut packs = Vec::new();
        let mut sides = Vec::new();

        let mut degree = vec![0_u16; n];

        for i in 0..p.num_rows() {
            let (cols, vs) = p.constraints().row(i);
            let mut aux = cols.iter().zip(vs).filter(|(j, _)| !bin[**j as usize]);
            let (lo, hi) = (rows.lower()[i], rows.upper()[i]);

            if let Some((&raw, &scale)) = aux.next() {
                if aux.next().is_none() && lo == 0. && hi == 0. && cols.len() > 1 {
                    let j = raw as usize;
                    let stage = stages.iter_mut().find(|s| s.total == j)?;

                    if !stage.choices.is_empty() {
                        return None;
                    }

                    let mut total = 0.;

                    for (&col, &a) in cols.iter().zip(vs) {
                        let k = col as usize;

                        if k == j {
                            continue;
                        }

                        let w = units::quotient(-a, scale)?;

                        if targets[k] != 0. || w <= 0. || w > super::LIMIT {
                            return None;
                        }
                        targets[k] = w;
                        total = rounding::sum(total, w).1;
                        stage.choices.push(k);
                    }
                    if !total.is_finite() {
                        return None;
                    }
                    upper[j] = upper[j].min(total);
                    continue;
                }
            } else if let Some(&v) = vs.first()
                && vs.iter().all(|&q| q == v)
                && ((v > 0. && hi == v && lo <= 0.) || (v < 0. && lo == v && hi >= 0.))
            {
                packs.push(Packing {
                    row: i,
                    scale: v,
                    residual: None,
                });

                for &j in cols {
                    degree[j as usize] += 1;
                }

                continue;
            }

            sides.push(i);
        }

        if stages.iter().any(|s| s.choices.is_empty()) || packs.is_empty() {
            return None;
        }

        // A private zero-output alternative in a required packing
        // is determined by the other choices. Delay all zero-output
        // decisions until the last stage, including any with side rows.
        for group in &mut packs {
            let (js, _) = p.constraints().row(group.row);
            group.residual = js
                .iter()
                .map(|&v| v as usize)
                .find(|&j| targets[j] == 0. && degree[j] == 1);
        }

        stages
            .last_mut()?
            .choices
            .extend(ids.iter().copied().filter(|&j| targets[j] == 0.));

        Some(Self {
            stages,
            packs,
            targets,
            upper,
            sides,
        })
    }
}
