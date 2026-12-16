//! Exact repair of rounded dual prices on equality rows.

use jkopt::{Problem, Sense};

use super::integer;

/// Largest price or reduced-cost numerator the repair accepts.
const LIMIT: i128 = 1 << 90;
/// Sweeps over the priority columns before the best prices are kept.
const SWEEPS: usize = 4;
/// Relative distance from a finite bound for a hint to count as interior.
const INTERIOR: f64 = 1e-6;

/// Moves equality-row price numerators over `den` so that the reduced costs
/// `c·den − Aᵀprices` of free and plausibly interior columns become zero.
///
/// Each priority column is projected in turn onto its zero reduced-cost
/// hyperplane. The correction is split over the column's equality rows by
/// least squares, in proportion `a_ij / Σa²`, rounded to the nearest integer,
/// and the last row absorbs the remainder. Interior columns are swept before
/// free ones, which admit no other reduced cost, so free columns settle last.
/// The best prices seen are returned, ranked by unresolved free columns, then
/// unresolved interior columns, then the total priority residual.
///
/// Returns `None` for mismatched lengths, a nonpositive `den`, a problem that
/// is not a minimization LP, non-integral data, or a value beyond `±LIMIT`.
pub(super) fn correct(
    p: &Problem,
    prices: &[i128],
    den: i128,
    x: &[f64],
    deadline: std::time::Instant,
) -> Option<Vec<i128>> {
    if den <= 0
        || prices.len() != p.num_rows()
        || x.len() != p.num_vars()
        || p.sense() != Sense::Minimize
        || p.quadratic().is_some()
        || !p.cones().is_empty()
    {
        return None;
    }
    let a = p.constraints();
    let mut state = State {
        row_ptr: a.row_ptr(),
        col_idx: a.col_idx(),
        values: a
            .values()
            .iter()
            .map(|&v| integer(v))
            .collect::<Option<_>>()?,
        prices: vec![0; prices.len()],
        reduced: p
            .objective()
            .iter()
            .map(|&c| integer(c)?.checked_mul(den).and_then(bounded))
            .collect::<Option<_>>()?,
    };

    for (row, &price) in prices.iter().enumerate() {
        state.shift(row, price)?;
    }

    let vars = p.var_bounds();
    let (mut free, mut interior) = (Vec::new(), Vec::new());

    for (j, ((&lower, &upper), &hint)) in vars.lower().iter().zip(vars.upper()).zip(x).enumerate() {
        let clear = |bound: f64| (hint - bound).abs() > INTERIOR * (1.0 + bound.abs());

        if lower == f64::NEG_INFINITY && upper == f64::INFINITY {
            free.push(j);
        } else if (lower == f64::NEG_INFINITY || (hint > lower && clear(lower)))
            && (upper == f64::INFINITY || (hint < upper && clear(upper)))
        {
            interior.push(j);
        }
    }

    let mut entries = vec![Vec::new(); p.num_vars()];
    let rows = p.row_bounds();

    for (row, (lower, upper)) in rows.lower().iter().zip(rows.upper()).enumerate() {
        if lower != upper {
            continue;
        }

        let range = state.range(row);

        for (&col, &value) in state.col_idx[range.clone()]
            .iter()
            .zip(&state.values[range])
        {
            entries[col as usize].push((row, value));
        }
    }
    let mut best = (state.score(&free, &interior)?, state.prices.clone());

    for _ in 0..SWEEPS {
        let mut moved = false;

        for &j in interior.iter().chain(&free) {
            if std::time::Instant::now() >= deadline {
                return None;
            }

            if state.reduced[j] != 0 {
                moved |= state.project(j, &entries[j])?;
            }
        }
        let score = state.score(&free, &interior)?;

        if score < best.0 {
            best = (score, state.prices.clone());
        }

        if !moved {
            break;
        }
    }
    Some(best.1)
}

/// Price numerators and the reduced costs they leave, kept in step.
struct State<'a> {
    row_ptr: &'a [u32],
    col_idx: &'a [u32],
    values: Vec<i128>,
    prices: Vec<i128>,
    reduced: Vec<i128>,
}

impl State<'_> {
    fn range(&self, row: usize) -> core::ops::Range<usize> {
        self.row_ptr[row] as usize..self.row_ptr[row + 1] as usize
    }

    /// Adds `step` to a price and subtracts `a·step` from its row's reduced costs.
    fn shift(&mut self, row: usize, step: i128) -> Option<()> {
        self.prices[row] = self.prices[row].checked_add(step).and_then(bounded)?;
        let range = self.range(row);

        for (&col, &a) in self.col_idx[range.clone()].iter().zip(&self.values[range]) {
            let reduced = &mut self.reduced[col as usize];
            *reduced = reduced
                .checked_sub(a.checked_mul(step)?)
                .and_then(bounded)?;
        }
        Some(())
    }

    /// Spreads column `j`'s reduced cost over its equality rows; reports a move.
    fn project(&mut self, j: usize, entries: &[(usize, i128)]) -> Option<bool> {
        let mut left = entries
            .iter()
            .try_fold(0_i128, |sum, &(_, a)| sum.checked_add(a.checked_mul(a)?))?;

        let mut moved = false;

        for &(row, a) in entries {
            let step = nearest(a.checked_mul(self.reduced[j])?, left)?;
            left = left.checked_sub(a.checked_mul(a)?)?;

            if step != 0 {
                self.shift(row, step)?;
                moved = true;
            }
        }
        Some(moved)
    }

    fn score(&self, free: &[usize], interior: &[usize]) -> Option<(usize, usize, u128)> {
        let open = |cols: &[usize]| cols.iter().filter(|&&j| self.reduced[j] != 0).count();
        let total = free.iter().chain(interior).try_fold(0_u128, |sum, &j| {
            sum.checked_add(self.reduced[j].unsigned_abs())
        })?;
        Some((open(free), open(interior), total))
    }
}

fn bounded(value: i128) -> Option<i128> {
    (-LIMIT..=LIMIT).contains(&value).then_some(value)
}

/// `num / den` rounded to the nearest integer for `den > 0`, ties toward zero,
/// so a step that would only flip a residual's sign is not taken.
fn nearest(num: i128, den: i128) -> Option<i128> {
    let quotient = num.checked_div(den)?;
    let rest = num.checked_rem(den)?;

    if rest.unsigned_abs().checked_mul(2)? > den.unsigned_abs() {
        quotient.checked_add(rest.signum())
    } else {
        Some(quotient)
    }
}

#[cfg(test)]
mod tests {
    use jkopt::{Bounds, Csr, Problem};

    use super::correct;

    #[test]
    fn recovers_thirds_for_a_free_column() -> Result<(), Box<dyn std::error::Error>> {
        // x0 + 3 x1 = 4 and x0 + x2 = 1 with x0 free and x1, x2 ≥ 0 have the
        // unique dual (1/3, 2/3). Rounded to (1/3, 1/3), the free column keeps
        // reduced cost 1/3 and could only balance it at an infinite endpoint.
        let a = Csr::from_triplets(2, 3, [(0, 0, 1.0), (0, 1, 3.0), (1, 0, 1.0), (1, 2, 1.0)])?;
        let vars = Bounds::new(vec![f64::NEG_INFINITY, 0.0, 0.0], vec![f64::INFINITY; 3])?;
        let p = Problem::minimize(vec![1.0; 3], a, Bounds::equal_to(vec![4.0, 1.0])?, vars)?;

        assert_eq!(
            correct(
                &p,
                &[1, 1],
                3,
                &[0.98, 1.01, 1e-9],
                std::time::Instant::now() + std::time::Duration::from_secs(1)
            ),
            Some(vec![1, 2])
        );
        Ok(())
    }
}
