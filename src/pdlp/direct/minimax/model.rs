//! Recognize a common epigraph and restore its original variables and prices.

use super::{Axis, Cone, DIM, Equality, Form, Model, Point, Problem};

impl Model {
    pub(super) fn read(p: &Problem) -> Option<Self> {
        let m = p.cones().first()?.rows().start;

        if p.num_vars() < 2
            || p.cones().len() < 2
            || p.num_vars() > 250_000
            || p.num_rows() > 400_000
            || p.constraints().nnz() > 1_000_000
            || p.var_bounds()
                .lower()
                .iter()
                .chain(p.var_bounds().upper())
                .any(|x| x.is_finite())
            || p.row_bounds().lower()[..m] != p.row_bounds().upper()[..m]
        {
            return None;
        }
        let mut row = m;

        for cone in p.cones() {
            if cone.rows().start != row || cone.rows().len() > DIM {
                return None;
            }
            row = cone.rows().end;
        }
        if row != p.num_rows() {
            return None;
        }
        let cost = p.objective();
        let mut cones: Vec<_> = p.cones().iter().map(|_| Cone::default()).collect();
        let (n, form, equalities) =
            if cost[0] * p.sense().sign() == 1. && cost[1..].iter().all(|&v| v == 0.) {
                Self::primal(p, m, &mut cones)?
            } else {
                Self::dual(p, m, &mut cones)?
            };

        if equalities.len() >= n
            || cones.iter().any(|b| {
                b.offset[0] != 0.
                    || b.columns
                        .first()
                        .is_none_or(|a| a.index != 0 || a.values != [1., 0., 0., 0., 0.])
                    || b.columns[1..].iter().any(|a| a.values[0] != 0.)
            })
        {
            return None;
        }

        Some(Self {
            n,
            form,
            cones,
            equalities,
        })
    }

    // Either Ax+b is represented directly, or every coordinate except
    // the first head has a copy defined by a unit pivot in a separate row.
    fn primal(p: &Problem, m: usize, cones: &mut [Cone]) -> Option<(usize, Form, Vec<Equality>)> {
        let a = p.constraints();
        let bounds = p.row_bounds().lower();
        let q = p.num_rows() - m;
        let lifted = a.row(p.cones()[1].rows().start).0 != [0];
        let n = if lifted {
            p.num_vars().checked_sub(q - 1)?
        } else {
            p.num_vars()
        };

        if n < 2 {
            return None;
        }

        let mut eq = Vec::new();

        let mut definition = vec![usize::MAX; p.num_vars() - n];

        for (i, &rhs) in bounds[..m].iter().enumerate() {
            let (js, vs) = a.row(i);
            let j = *js.last()? as usize;

            if j >= n {
                if vs.last() != Some(&1.)
                    || js[..js.len() - 1].iter().any(|&v| v as usize >= n)
                    || definition[j - n] != usize::MAX
                {
                    return None;
                }
                definition[j - n] = i;
            } else {
                if rhs != 0. || js[0] == 0 {
                    return None;
                }

                eq.push((
                    i,
                    js.iter().zip(vs).map(|(&j, &v)| (j as usize, v)).collect(),
                ));
            }
        }

        if definition.contains(&usize::MAX) {
            return None;
        }
        for (out, cone) in cones.iter_mut().zip(p.cones()) {
            for (k, i) in cone.rows().enumerate() {
                let (js, vs) = a.row(i);
                out.offset[k] = cone.offset()[k];

                if lifted {
                    let (&[j], &[1.]) = (js, vs) else {
                        return None;
                    };

                    if out.offset[k] != 0. {
                        return None;
                    }
                    if j == 0 {
                        out.insert(k, 0, 1.)?;
                        continue;
                    }
                    let r = definition[(j as usize).checked_sub(n)?];
                    let (cols, vals) = a.row(r);
                    out.offset[k] = bounds[r];

                    for (&col, &v) in cols[..cols.len() - 1].iter().zip(vals) {
                        out.insert(k, col as usize, -v)?;
                    }
                } else {
                    for (&j, &v) in js.iter().zip(vs) {
                        out.insert(k, j as usize, v)?;
                    }
                }
            }
        }

        let form = if lifted {
            Form::Lifted(definition)
        } else {
            Form::Affine
        };
        Some((n, form, eq))
    }

    fn dual(p: &Problem, m: usize, cones: &mut [Cone]) -> Option<(usize, Form, Vec<Equality>)> {
        let a = p.constraints();
        let bounds = p.row_bounds().lower();
        let q = p.num_rows() - m;
        let cost = p.objective();
        let sign = p.sense().sign();
        // min bᵀs, -Aᵀs - Eᵀy = -c, s in the cone. The last
        // q equations identify a free copy of s with the cone.
        let n = m.checked_sub(q)?;
        let free = p.num_vars().checked_sub(q)?;

        if n < 2
            || free < q
            || bounds[0] != -1.
            || bounds[1..m].iter().any(|&x| x != 0.)
            || cost[free..].iter().any(|&x| x != 0.)
        {
            return None;
        }
        let mut copies = vec![0; q];

        let mut used = vec![false; free];

        for cone in p.cones() {
            for (k, i) in cone.rows().enumerate() {
                let l = i - m;
                let (&[j, t], &[-1., 1.]) = a.row(n + l) else {
                    return None;
                };

                if j as usize >= free
                    || t as usize != free + l
                    || a.row(i) != (&[t][..], &[1.][..])
                    || cone.offset()[k] != 0.
                    || used[j as usize]
                {
                    return None;
                }
                copies[l] = j as usize;
                used[j as usize] = true;
            }
        }
        let at = a.transpose();
        let mut eq = Vec::new();

        for (j, &taken) in used.iter().enumerate() {
            if taken {
                continue;
            }

            let (is, vs) = at.row(j);

            if is.is_empty() || is[0] == 0 || cost[j] != 0. {
                return None;
            }

            eq.push((
                j,
                is.iter().zip(vs).map(|(&i, &v)| (i as usize, -v)).collect(),
            ));
        }

        for (out, cone) in cones.iter_mut().zip(p.cones()) {
            for (k, i) in cone.rows().enumerate() {
                let j = copies[i - m];
                let (is, vs) = at.row(j);
                out.offset[k] = sign * cost[j];

                for (&r, &v) in is[..is.len() - 1].iter().zip(vs) {
                    out.insert(k, r as usize, -v)?;
                }

                if at.row(free + i - m).0.len() != 2 {
                    return None;
                }
            }
        }

        Some((n, Form::Dual(copies), eq))
    }

    pub(super) fn recover(&self, p: &Problem, x: &[f64], y: &[f64], s: &[Axis]) -> Point {
        let mut point = Point::zero(p);
        let m = p.cones()[0].rows().start;
        let a = p.constraints();

        match &self.form {
            Form::Affine | Form::Lifted(_) => {
                point.x[..self.n].copy_from_slice(x);

                for ((i, _), &v) in self.equalities.iter().zip(y) {
                    point.y[*i] = v;
                }
                for (cone, dual) in p.cones().iter().zip(s) {
                    for (i, &v) in cone.rows().zip(dual) {
                        point.y[i] = v;

                        if let Form::Lifted(def) = &self.form {
                            let j = a.row(i).0[0] as usize;

                            if j != 0 {
                                let r = def[j - self.n];
                                point.y[r] -= v;
                            }
                        }
                    }
                }
                if let Form::Lifted(def) = &self.form {
                    for (k, &i) in def.iter().enumerate() {
                        point.x[self.n + k] = p.row_bounds().lower()[i] - a.row_dot(i, &point.x);
                    }
                }
            }
            Form::Dual(copies) => {
                point.y[..self.n].copy_from_slice(x);

                for ((j, _), &v) in self.equalities.iter().zip(y) {
                    point.x[*j] = v;
                }
                for ((cone, block), dual) in p.cones().iter().zip(&self.cones).zip(s) {
                    let z = block.evaluate(x);

                    for (k, i) in cone.rows().enumerate() {
                        point.x[copies[i - m]] = dual[k];
                        point.x[a.row(i).0[0] as usize] = dual[k];
                        point.y[self.n + i - m] = -z[k];
                        point.y[i] = z[k];
                    }
                }
            }
        }
        point
    }
}
