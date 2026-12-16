//! Face construction and an independent primal-dual replay on the parsed LP.

use super::{Problem, Row, integer};
use jkopt::Bounds;

fn side(v: f64, infinity: f64, scale: i128) -> Option<Option<i128>> {
    if v == infinity {
        Some(None)
    } else {
        Some(Some(integer(v)?.checked_mul(scale)?))
    }
}

fn target(b: &Bounds, i: usize, price: i128, scale: i128) -> Option<Row> {
    let lo = side(b.lower()[i], f64::NEG_INFINITY, scale)?;
    let hi = side(b.upper()[i], f64::INFINITY, scale)?;
    let (lo, hi) = match price.cmp(&0) {
        std::cmp::Ordering::Greater => (lo, Some(lo?)),
        std::cmp::Ordering::Less => (Some(hi?), hi),
        _ => (lo, hi),
    };
    Some(Row {
        terms: Vec::new(),
        lo,
        hi,
    })
}

pub(super) fn face(p: &Problem, y: &[i128], dy: i128, dx: i128) -> Option<Vec<Row>> {
    if dy <= 0 || dx <= 0 || y.len() != p.num_rows() {
        return None;
    }

    let mut red: Vec<_> = p
        .objective()
        .iter()
        .map(|&v| integer(v)?.checked_mul(dy))
        .collect::<Option<_>>()?;

    let mut rows = Vec::new();

    for (i, &price) in y.iter().enumerate() {
        let mut row = target(p.row_bounds(), i, price, dx)?;
        let (cols, a) = p.constraints().row(i);

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;
            let v = integer(v)?;
            red[j] = red[j].checked_sub(price.checked_mul(v)?)?;

            if v != 0 {
                row.terms.push((j, v));
            }
        }
        rows.push(row);
    }
    for (j, &price) in red.iter().enumerate() {
        let mut row = target(p.var_bounds(), j, price, dx)?;
        row.terms.push((j, 1));
        rows.push(row);
    }
    Some(rows)
}

// Check original endpoints independently of the search's tightened rows.
// A nonzero price must have an attained, finite supporting endpoint.
fn check(b: &Bounds, i: usize, v: i128, d: i128, price: i128) -> Option<i128> {
    let l = b.lower()[i];
    let h = b.upper()[i];

    if l != f64::NEG_INFINITY && v < integer(l)?.checked_mul(d)? {
        return None;
    }
    if h != f64::INFINITY && v > integer(h)?.checked_mul(d)? {
        return None;
    }

    if price == 0 {
        return Some(0);
    }
    let end = integer(if price > 0 { l } else { h })?;

    if end.checked_mul(d)? != v {
        return None;
    }

    price.checked_mul(end)
}

pub(super) fn replay(p: &Problem, x: &[i128], dx: i128, y: &[i128], dy: i128) -> Option<i128> {
    if x.len() != p.num_vars()
        || y.len() != p.num_rows()
        || dx <= 0
        || dy <= 0
        || p.sense() != jkopt::Sense::Minimize
        || p.quadratic().is_some()
        || !p.cones().is_empty()
    {
        return None;
    }
    let offset = integer(p.offset())?;
    let mut primal = offset.checked_mul(dx)?;
    let mut dual = offset.checked_mul(dy)?;

    let mut aty = vec![0_i128; x.len()];
    let a = p.constraints();

    for (i, &price) in y.iter().enumerate() {
        let mut ax = 0_i128;

        for k in a.row_ptr()[i] as usize..a.row_ptr()[i + 1] as usize {
            let j = a.col_idx()[k] as usize;
            let v = integer(a.values()[k])?;
            ax = ax.checked_add(v.checked_mul(x[j])?)?;
            aty[j] = aty[j].checked_add(v.checked_mul(price)?)?;
        }
        dual = dual.checked_add(check(p.row_bounds(), i, ax, dx, price)?)?;
    }
    for (j, &v) in x.iter().enumerate() {
        let c = integer(p.objective()[j])?;
        primal = primal.checked_add(c.checked_mul(v)?)?;
        let r = c.checked_mul(dy)?.checked_sub(aty[j])?;
        dual = dual.checked_add(check(p.var_bounds(), j, v, dx, r)?)?;
    }
    (primal.checked_mul(dy)? == dual.checked_mul(dx)?).then_some(primal)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn missing_endpoint_empty_face_and_overflow_abstain() {
        let p = Problem::minimize(
            vec![2.],
            jkopt::Csr::from_triplets(1, 1, [(0, 0, 2.)]).unwrap(),
            Bounds::at_least(vec![2.]).unwrap(),
            Bounds::free(1),
        )
        .unwrap();
        assert!(face(&p, &[0], 1, 30).is_none());
        assert!(face(&p, &[-1], 1, 30).is_none());
        assert!(face(&p, &[i128::MAX], 1, 30).is_none());
        assert_eq!(replay(&p, &[30], 30, &[1], 1), Some(60));
        assert_eq!(replay(&p, &[i128::MAX], 30, &[1], 1), None);
        assert_eq!(replay(&p, &[30], 30, &[0], 1), None);
        let mut q = p.clone();
        q.set_var_bounds(Bounds::nonnegative(1)).unwrap();
        assert!(face(&q, &[0], 1, 30).is_some());
        assert_eq!(replay(&q, &[30], 30, &[0], 1), None);
        assert_eq!(replay(&q, &[30], 30, &[1], 1), Some(60));
    }
}
