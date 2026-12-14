//! A complete pricing pass bounds every choice of the binary switches.
//! Keep the signed loss of choosing one instead of zero, in the original
//! switch convention. All costs here are in minimization form.

use super::{Block, SCALE};

pub(in crate::pdlp::milp) struct GateCut {
    pub(super) lower: i128,
    pub(super) costs: Vec<(usize, i64)>,
}

impl GateCut {
    pub(super) fn capture(upper: i128, blocks: &[Block]) -> Self {
        let costs = blocks
            .iter()
            .map(|b| {
                let cost = if b.slack.is_some() { b.score } else { -b.score };
                (b.gate, cost)
            })
            .collect();
        Self {
            lower: -upper,
            costs,
        }
    }

    // The zero-price pass bounds the magnitude of any feasible
    // objective by 8192 * 65535. Cap larger positive lower bounds
    // before conversion so the scaled integer is represented exactly.
    pub(super) fn unscale(lower: i128) -> f64 {
        lower.min(1 << 53) as f64 / SCALE as f64
    }

    // Recompute from the current domain. A sibling can undo many
    // switches fixed by probing. Each disagreement is charged once.
    pub(in crate::pdlp::milp) fn children(&self, lo: &[f64], hi: &[f64], split: usize) -> [f64; 2] {
        let mut lower = self.lower;
        let mut delta = [0; 2];

        for &(j, cost) in &self.costs {
            let preferred = usize::from(cost < 0);

            if j == split {
                delta[1 - preferred] = i128::from(cost.abs());
            } else if lo[j] > preferred as f64 || hi[j] < preferred as f64 {
                lower += i128::from(cost.abs());
            }
        }

        delta.map(|loss| Self::unscale(lower + loss))
    }

    pub(in crate::pdlp::milp) fn fix(
        &self,
        lo: &mut [f64],
        hi: &mut [f64],
        best: f64,
        point: &[f64],
    ) {
        for &(j, cost) in &self.costs {
            let preferred = f64::from(cost < 0);

            if point[j] == preferred && Self::unscale(self.lower + i128::from(cost.abs())) > best {
                lo[j] = preferred;
                hi[j] = preferred;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::pdlp::milp::pricing::Model;

    #[test]
    fn branch_losses_follow_the_domain_across_siblings() {
        let cut = GateCut {
            lower: -100 * SCALE as i128,
            costs: vec![(0, -9 * SCALE), (2, 4 * SCALE), (3, -5 * SCALE)],
        };

        let mut lo = [0.; 4];
        let mut hi = [1.; 4];
        assert_eq!(cut.children(&lo, &hi, 0), [-91., -100.]);
        hi[0] = 0.;
        lo[2] = 1.;
        assert_eq!(cut.children(&lo, &hi, 3), [-82., -87.]);
        hi[0] = 1.;
        lo[0] = 1.;
        lo[2] = 0.;
        assert_eq!(cut.children(&lo, &hi, 3), [-95., -100.]);
    }

    #[test]
    fn fixing_respects_complemented_gates_ties_and_the_incumbent() {
        let p = super::super::tests::instance([10., 1., 4., 2.], 8., true, 3.);
        let mut model = Model::read(&p, &[0, 2], || false).unwrap();
        let mut upper = model.base * SCALE;

        for block in &mut model.blocks {
            upper += block.price(&[0], &mut [0], false);
        }
        let cut = GateCut::capture(upper.into(), &model.blocks);
        let mut lo = [0.; 5];
        let mut hi = [1.; 5];
        let point = [1., 1., 0., 1., 0.];
        cut.fix(&mut lo, &mut hi, -7., &point);
        assert_eq!((lo[0], hi[2]), (1., 1.));
        cut.fix(&mut lo, &mut hi, -13., &point);
        assert_eq!((lo[0], hi[2]), (1., 0.));
        assert_eq!(GateCut::unscale((1 << 60) + 1), (1u64 << 33) as f64);
    }
}
