//! Checked row-local rational replay. Input conversion is outside the timed kernels.

use super::{Problem, exact, integer};
use jkopt::Bounds;
use std::hint::black_box;
use std::time::Instant;

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b);
    }
    a
}

#[derive(Clone, Copy, Debug, PartialEq)]
struct Q(i64, i64);

impl Q {
    fn add_term(self, a: i64, x: Self) -> Option<Self> {
        if a == 0 || x.0 == 0 {
            return Some(self);
        }
        if x.1 == 1 {
            let n = a.checked_mul(x.0)?.checked_mul(self.1)?;
            return Some(Self(self.0.checked_add(n)?, self.1));
        }
        let g = gcd(a.unsigned_abs(), x.1 as u64) as i64;
        let n = (a / g).checked_mul(x.0)?;
        let d = x.1 / g;

        if d == self.1 {
            return Some(Self(self.0.checked_add(n)?, d));
        }
        let h = gcd(self.1 as u64, d as u64) as i64;
        let w = d / h;
        let s = self
            .0
            .checked_mul(w)?
            .checked_add(n.checked_mul(self.1 / h)?)?;
        Some(Self(s, self.1.checked_mul(w)?))
    }

    fn supported(self, b: &Bounds, i: usize, price: i64) -> Option<()> {
        let l = b.lower()[i];
        let u = b.upper()[i];

        if l != f64::NEG_INFINITY {
            let v = small(l)?.checked_mul(self.1)?;

            if self.0 < v || (price > 0 && self.0 != v) {
                return None;
            }
        } else if price > 0 {
            return None;
        }

        if u != f64::INFINITY {
            let v = small(u)?.checked_mul(self.1)?;

            if self.0 > v || (price < 0 && self.0 != v) {
                return None;
            }
        } else if price < 0 {
            return None;
        }
        Some(())
    }
}

fn small(v: f64) -> Option<i64> {
    i64::try_from(integer(v)?).ok()
}

// Complementarity on every row and box implies equality of the two objectives.
// No common primal denominator, objective sum or primal-dual cross product.
fn replay(p: &Problem, x: &[Q], y: &[i64], e: i64) -> Option<()> {
    if x.len() != p.num_vars()
        || y.len() != p.num_rows()
        || e <= 0
        || x.iter().any(|q| q.1 <= 0)
        || p.sense() != jkopt::Sense::Minimize
        || p.quadratic().is_some()
        || !p.cones().is_empty()
    {
        return None;
    }
    let mut red = vec![0_i64; x.len()];

    for (i, &v) in y.iter().enumerate() {
        let mut sum = Q(0, 1);
        let (cols, vals) = p.constraints().row(i);

        for (&j, &a) in cols.iter().zip(vals) {
            let j = j as usize;
            let t = small(a)?;
            sum = sum.add_term(t, x[j])?;
            red[j] = red[j].checked_sub(t.checked_mul(v)?)?;
        }
        sum.supported(p.row_bounds(), i, v)?;
    }
    for (j, &q) in x.iter().enumerate() {
        let r = small(p.objective()[j])?
            .checked_mul(e)?
            .checked_add(red[j])?;
        q.supported(p.var_bounds(), j, r)?;
    }
    Some(())
}

fn measure(mut f: impl FnMut() -> bool) -> (bool, u128) {
    let valid = f();
    let mut times = [0; 11];

    for t in &mut times {
        let start = Instant::now();
        assert_eq!(black_box(f()), valid);
        *t = start.elapsed().as_nanos();
    }
    times.sort_unstable();
    (valid, times[5])
}

pub(super) fn run(name: &str, p: &Problem) -> Result<(), Box<dyn std::error::Error>> {
    let dir = std::env::var("JKOPT_PAIR_DIR")?;
    let data = std::fs::read_to_string(std::path::Path::new(&dir).join(format!("{name}.pair")))?;
    let v = data
        .split_whitespace()
        .map(str::parse::<i128>)
        .collect::<Result<Vec<_>, _>>()?;

    if v.len() != 2 + p.num_rows() + 3 * p.num_vars() {
        return Err("invalid length".into());
    }
    let (d, e) = (v[0], v[1]);
    let (x, rest) = v[2..].split_at(p.num_vars());
    let (y, parts) = rest.split_at(p.num_rows());
    let prices = y
        .iter()
        .copied()
        .map(i64::try_from)
        .collect::<Result<Vec<_>, _>>()?;

    let mut q = Vec::new();

    for (&t, pair) in x.iter().zip(parts.as_chunks::<2>().0) {
        let (n, b) = (pair[0], pair[1]);

        if b <= 0 || d < 0 || (d > 0 && (d % b != 0 || n.checked_mul(d / b) != Some(t))) {
            return Err("bad conversion".into());
        }
        q.push(Q(n.try_into()?, b.try_into()?));
    }

    let scale = i64::try_from(e)?;
    let global = || measure(|| exact::replay(black_box(p), x, d, y, e).is_some());
    let local = || measure(|| replay(black_box(p), &q, &prices, scale).is_some());
    let ((old, a), (new, b)) = if d == 0 {
        ((false, 0), local())
    } else if std::env::var_os("JKOPT_LOCAL_FIRST").is_some() {
        let first = local();
        (global(), first)
    } else {
        (global(), local())
    };

    println!("{name}\t{old}\t{new}\t{a}\t{b}");
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn cancellation_and_overflow() {
        assert_eq!(Q(0, 1).add_term(19427, Q(1472, 19427)), Some(Q(1472, 1)));
        assert_eq!(Q(i64::MAX, 1).add_term(1, Q(1, 1)), None);
        for a in -12..=12 {
            for b in 1..=15 {
                for d in 1..=15 {
                    let Q(n, m) = Q(-3, b).add_term(a, Q(7, d)).unwrap();
                    assert_eq!(n * b * d, m * (-3 * d + 7 * a * b));
                }
            }
        }
    }

    #[test]
    fn rejects_wrong_price_and_denominator() {
        let p = Problem::minimize(
            vec![3.],
            jkopt::Csr::from_triplets(1, 1, [(0, 0, 3.)]).unwrap(),
            Bounds::at_least(vec![1.]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();
        assert!(replay(&p, &[Q(1, 3)], &[1], 1).is_some());
        assert!(replay(&p, &[Q(1, 3)], &[0], 1).is_none());
        assert!(replay(&p, &[Q(2, 3)], &[1], 1).is_none());
        assert!(replay(&p, &[Q(1, 0)], &[1], 1).is_none());
    }
}
