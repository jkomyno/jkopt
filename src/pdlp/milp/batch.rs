//! Sparse direct sums for node relaxation experiments.

use crate::{Bounds, Csr, Problem, ProblemError, Sense, SparseError};
use core::fmt;

/// Why node relaxations could not be combined.
#[derive(Debug, Clone, PartialEq)]
#[non_exhaustive]
pub enum BatchError {
    /// The input contains a quadratic term or a cone.
    Nonlinear,
    /// No node bounds were supplied.
    Empty,
    /// This zero-based lane has the wrong dimension or relaxes a parent bound.
    InvalidNode(usize),
    /// The packed sparse matrix cannot be represented.
    Sparse(SparseError),
    /// The packed problem has invalid data, for example an overflowing offset.
    Problem(ProblemError),
}

impl fmt::Display for BatchError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Nonlinear => f.write_str("node batching requires a linear problem"),
            Self::Empty => f.write_str("node batching needs at least one node"),
            Self::InvalidNode(i) => {
                write!(f, "node {i} must restrict the original variable bounds")
            }
            Self::Sparse(e) => e.fmt(f),
            Self::Problem(e) => e.fmt(f),
        }
    }
}

impl std::error::Error for BatchError {}

/// Packs independent LP relaxations into one sparse problem for [`crate::Solver`].
///
/// For `k` nodes, variable `j` and row `i` of lane `l` are at `j*k+l` and
/// `i*k+l`. Storage scales linearly with `k`. The objective is the sum of the
/// lane objectives. The solve has one stopping test and one status. A single
/// infeasible lane makes the batch infeasible. Check individual points and
/// bounds separately before using them to prune any nodes.
///
/// # Errors
///
/// Returns [`BatchError`] for a nonlinear problem, an empty batch, a box that
/// fails to restrict the parent, a sparse index overflow or an invalid offset.
///
/// # Examples
///
/// ```
/// use jkopt::{Bounds, Csr, Problem, Settings, Solver, Status, relaxation_batch};
/// let lp = Problem::minimize(vec![1., 2.],
///     Csr::from_triplets(1, 2, [(0, 0, 1.), (0, 1, 1.)])?,
///     Bounds::equal_to(vec![1.])?, Bounds::nonnegative(2))?;
/// let left = Bounds::new(vec![0., 0.], vec![0., 1.])?;
/// let right = Bounds::new(vec![1., 0.], vec![1., 1.])?;
/// let problem = relaxation_batch(&lp, &[left, right])?;
/// let result = Solver::new(&problem, Settings::default())?.solve();
/// assert_eq!(result.status, Status::Optimal);
/// assert!((result.objective - 3.).abs() < 1e-4);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
pub fn relaxation_batch(p: &Problem, nodes: &[Bounds]) -> Result<Problem, BatchError> {
    lanes(p, nodes.iter())
}

pub(super) fn lanes<'a>(
    p: &Problem,
    nodes: impl ExactSizeIterator<Item = &'a Bounds> + Clone,
) -> Result<Problem, BatchError> {
    if p.quadratic().is_some() || !p.cones().is_empty() {
        return Err(BatchError::Nonlinear);
    }

    let k = nodes.len();

    if k == 0 {
        return Err(BatchError::Empty);
    }

    let a = p.constraints();
    let size = |n: usize| {
        n.checked_mul(k)
            .filter(|&s| s <= u32::MAX as usize)
            .ok_or(BatchError::Sparse(SparseError::TooLarge))
    };
    let (m, n, nnz) = (size(a.nrows())?, size(a.ncols())?, size(a.nnz())?);
    let parent = p.var_bounds();

    for (lane, b) in nodes.clone().enumerate() {
        if b.len() != parent.len()
            || (0..b.len())
                .any(|j| b.lower()[j] < parent.lower()[j] || b.upper()[j] > parent.upper()[j])
        {
            return Err(BatchError::InvalidNode(lane));
        }
    }

    let mut ptr = Vec::with_capacity(
        m.checked_add(1)
            .ok_or(BatchError::Sparse(SparseError::TooLarge))?,
    );

    let mut idx = Vec::with_capacity(nnz);
    let mut val = Vec::with_capacity(nnz);

    ptr.push(0);

    for i in 0..a.nrows() {
        let (cols, values) = a.row(i);

        for lane in 0..k {
            idx.extend(cols.iter().map(|&j| (j as usize * k + lane) as u32));
            val.extend_from_slice(values);
            ptr.push(val.len() as u32);
        }
    }

    let matrix = Csr::from_raw_parts(m, n, ptr, idx, val).map_err(BatchError::Sparse)?;
    let repeat = |v: &[f64]| v.iter().flat_map(|&x| std::iter::repeat_n(x, k)).collect();
    let rows = Bounds::new(
        repeat(p.row_bounds().lower()),
        repeat(p.row_bounds().upper()),
    )
    .map_err(BatchError::Problem)?;

    let mut lo = Vec::with_capacity(n);
    let mut hi = Vec::with_capacity(n);

    for j in 0..a.ncols() {
        for b in nodes.clone() {
            lo.push(b.lower()[j]);
            hi.push(b.upper()[j]);
        }
    }
    let vars = Bounds::new(lo, hi).map_err(BatchError::Problem)?;
    let build = match p.sense() {
        Sense::Minimize => Problem::minimize,
        Sense::Maximize => Problem::maximize,
    };

    build(repeat(p.objective()), matrix, rows, vars)
        .and_then(|lp| lp.with_offset(p.offset() * k as f64))
        .map_err(BatchError::Problem)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Device, Precision, Settings, Solver, Status};

    fn model() -> Problem {
        Problem::maximize(
            vec![2., 3.],
            Csr::from_triplets(2, 2, [(0, 0, 1.), (0, 1, 1.), (1, 0, 1.), (1, 1, 3.)]).unwrap(),
            Bounds::at_most(vec![4., 6.]).unwrap(),
            Bounds::nonnegative(2),
        )
        .unwrap()
        .with_offset(-3.)
        .unwrap()
    }

    #[test]
    fn rejects_invalid_boxes() {
        let lp = model();
        assert_eq!(relaxation_batch(&lp, &[]).unwrap_err(), BatchError::Empty);

        for bad in [Bounds::nonnegative(1), Bounds::free(2)] {
            assert_eq!(
                relaxation_batch(&lp, &[lp.var_bounds().clone(), bad]).unwrap_err(),
                BatchError::InvalidNode(1)
            );
        }
    }

    fn check(device: Device, precision: Precision) {
        let lp = model();
        let boxes: Vec<_> = (0..17)
            .map(|i| Bounds::new(vec![0.; 2], vec![i as f64 / 4., 4.]).unwrap())
            .collect();
        let batch = relaxation_batch(&lp, &boxes).unwrap();
        let result = Solver::new(
            &batch,
            Settings {
                device,
                precision,
                tolerance: 1e-6,
                ..Settings::default()
            },
        )
        .unwrap()
        .solve();
        assert_eq!(result.status, Status::Optimal);
        let mut total = 0.;

        for (l, b) in boxes.iter().enumerate() {
            let mut single = lp.clone();
            single.set_var_bounds(b.clone()).unwrap();
            let cpu = Solver::new(
                &single,
                Settings {
                    tolerance: 1e-8,
                    ..Settings::default()
                },
            )
            .unwrap()
            .solve();
            assert_eq!(cpu.status, Status::Optimal);
            total += cpu.objective;

            for (j, &x) in cpu.x.iter().enumerate() {
                assert!((result.x[j * boxes.len() + l] - x).abs() < 1e-3);
            }
        }
        assert!((total - result.objective).abs() < 1e-3);
    }

    #[test]
    fn independent_cpu_nodes() {
        check(Device::Cpu, Precision::F64);
    }

    #[cfg(feature = "wgpu")]
    #[test]
    fn independent_gpu_nodes() {
        check(Device::Wgpu, Precision::F32);
    }
}
