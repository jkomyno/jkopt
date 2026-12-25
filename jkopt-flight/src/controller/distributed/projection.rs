use jkopt::{SqpStatus, Status};

use super::{Budget, Error};

pub(super) struct Row {
    pub terms: Vec<(usize, f64)>,
    pub upper: f64,
}

impl Row {
    fn residual(&self, z: &[f64]) -> f64 {
        self.terms.iter().map(|&(j, a)| a * z[j]).sum::<f64>() - self.upper
    }
}

pub(super) struct Loss {
    pub linear: Vec<f64>,
    pub offset: f64,
}

struct Halfspace {
    row: Row,
    squared_norm: f64,
    multiplier: f64,
}

struct Scenario {
    loss: Loss,
    value: f64,
    weight: f64,
}

/// Proximal step for all shared halfspaces and one maximum over joint losses.
pub(super) struct Projection {
    rows: Vec<Halfspace>,
    scenarios: Vec<Scenario>,
}

impl Projection {
    pub(super) fn new(width: usize, rows: Vec<Row>, losses: Vec<Loss>) -> Result<Self, Error> {
        let mut constraints = Vec::with_capacity(rows.len());

        for row in rows {
            let squared_norm = row.terms.iter().map(|(_, a)| a * a).sum::<f64>();

            if !row.upper.is_finite() || !squared_norm.is_finite() {
                return Err(Error::Unsafe);
            }

            if squared_norm == 0. {
                if row.upper < 0. || row.terms.iter().any(|&(_, a)| a != 0.) {
                    return Err(Error::Unsafe);
                }

                continue;
            }

            constraints.push(Halfspace {
                row,
                squared_norm,
                multiplier: 0.,
            });
        }

        if losses.iter().any(|s| {
            s.linear.len() != width
                || !s.offset.is_finite()
                || s.linear.iter().any(|x| !x.is_finite())
        }) {
            return Err(Error::Unsafe);
        }

        let scenarios = losses
            .into_iter()
            .map(|loss| Scenario {
                loss,
                value: 0.,
                weight: 0.,
            })
            .collect();

        Ok(Self {
            rows: constraints,
            scenarios,
        })
    }

    // The epigraph dual is a simplex. Moving mass between two scenarios
    // preserves its sum and changes z along their gradient difference.
    fn shift_weight(&mut self, z: &mut [f64], rho: f64, tolerance: f64) -> Result<bool, Error> {
        if self.scenarios.is_empty() {
            return Ok(false);
        }

        let mut high = (0, f64::NEG_INFINITY);
        let mut low = (0, f64::INFINITY);

        for (i, s) in self.scenarios.iter_mut().enumerate() {
            s.value = s.loss.offset
                + s.loss
                    .linear
                    .iter()
                    .zip(z.iter())
                    .map(|(a, x)| a * x)
                    .sum::<f64>();

            if !s.value.is_finite() {
                return Err(Error::Unsafe);
            }
            if s.value > high.1 {
                high = (i, s.value);
            }
            if s.weight > 0. && s.value < low.1 {
                low = (i, s.value);
            }
        }

        let gap = self
            .scenarios
            .iter()
            .map(|s| s.weight * (high.1 - s.value))
            .sum::<f64>();

        if !gap.is_finite() {
            return Err(Error::Unsafe);
        }
        if gap <= tolerance {
            return Ok(false);
        }

        let from = &self.scenarios[low.0];
        let to = &self.scenarios[high.0];
        let direction = to
            .loss
            .linear
            .iter()
            .zip(&from.loss.linear)
            .map(|(a, b)| a - b);
        let norm = direction.clone().map(|d| d * d).sum::<f64>();
        let gain = rho * (high.1 - low.1);

        if !norm.is_finite() || !gain.is_finite() {
            return Err(Error::Unsafe);
        }

        let step = if norm == 0. {
            from.weight
        } else {
            from.weight.min(gain / norm)
        };

        for (x, d) in z.iter_mut().zip(direction) {
            *x -= step * d / rho;
        }

        self.scenarios[low.0].weight -= step;
        self.scenarios[high.0].weight += step;
        Ok(true)
    }

    pub(super) fn has_rows(&self) -> bool {
        !self.rows.is_empty()
    }

    pub(super) fn project(
        &mut self,
        z: &mut [f64],
        rho: f64,
        tolerance: f64,
        budget: &Budget<'_>,
    ) -> Result<u64, Error> {
        for s in &mut self.scenarios {
            s.weight = 0.;
        }

        if let Some(first) = self.scenarios.first_mut() {
            first.weight = 1.;

            for (x, g) in z.iter_mut().zip(&first.loss.linear) {
                *x -= g / rho;
            }
        }

        // Hildreth updates preserve stationarity with multipliers scaled by rho.
        // Nearly parallel constraints can need arbitrarily many sweeps.
        for sweep in 1..=512 {
            budget.remaining()?;

            let mut active = false;

            for r in &mut self.rows {
                if sweep == 1 {
                    r.multiplier = 0.;
                }

                let residual = r.row.residual(z);

                if !residual.is_finite() {
                    return Err(Error::Unsafe);
                }
                if r.multiplier == 0. && residual <= 0. {
                    continue;
                }

                active = true;
                let change = (residual / r.squared_norm).max(-r.multiplier);
                r.multiplier += change;

                if !r.multiplier.is_finite() {
                    return Err(Error::Unsafe);
                }

                for &(j, a) in &r.row.terms {
                    z[j] -= change * a;
                }
            }

            if self.shift_weight(z, rho, tolerance)? {
                continue;
            }

            if !z.iter().all(|v| v.is_finite()) {
                return Err(Error::Unsafe);
            }

            if !active
                || self.rows.iter().all(|r| {
                    let residual = r.row.residual(z);
                    residual <= tolerance && (rho * r.multiplier * residual).abs() <= tolerance
                })
            {
                budget.remaining()?;
                return Ok(sweep);
            }
        }

        Err(Error::Stopped(SqpStatus::SubproblemFailed(
            Status::IterationLimit,
        )))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use jkopt::SqpSettings;

    #[test]
    fn maximum_and_halfspace_can_both_bind_on_the_same_projection() {
        let row = Row {
            terms: vec![(0, -1.), (1, 1.)],
            upper: 1.,
        };

        let losses = vec![
            Loss {
                linear: vec![0., 0.],
                offset: 0.,
            },
            Loss {
                linear: vec![6., 0.],
                offset: -3.,
            },
        ];
        let mut prox = Projection::new(2, vec![row], losses).unwrap();
        let settings = SqpSettings::default();
        let budget = Budget::new(&settings);

        // On y = 1 + x the derivative jumps from -2 to 4 at x = 1/2.
        for (mut point, expected) in [
            ([0., 3.], [0.5, 1.5]),
            ([-1., -2.], [-1., -2.]),
            ([2., 0.], [0.5, 0.]),
        ] {
            prox.project(&mut point, 2., 1e-10, &budget).unwrap();

            for (x, y) in point.into_iter().zip(expected) {
                assert!((x - y).abs() < 1e-8, "{point:?} vs {expected:?}");
            }
        }
    }

    #[test]
    fn a_slack_row_releases_its_price_before_acceptance() {
        let rows = vec![
            Row {
                terms: vec![(0, 1.)],
                upper: 1.,
            },
            Row {
                terms: vec![(0, 1.), (1, 1.)],
                upper: 0.,
            },
        ];
        let mut prox = Projection::new(2, rows, vec![]).unwrap();
        let settings = SqpSettings::default();
        let mut point = [2., 4.];
        prox.project(&mut point, 1., 1e-10, &Budget::new(&settings))
            .unwrap();
        assert!((point[0] + 1.).abs() < 1e-8 && (point[1] - 1.).abs() < 1e-8);
    }

    #[test]
    fn incompatible_halfspaces_cannot_publish_the_last_row_projection() {
        let rows = [-1., 1.].map(|a| Row {
            terms: vec![(0, a)],
            upper: -1.,
        });
        let mut prox = Projection::new(1, rows.into(), vec![]).unwrap();
        let settings = SqpSettings::default();
        let result = prox.project(&mut [0.], 1., 1e-8, &Budget::new(&settings));
        assert_eq!(
            result,
            Err(Error::Stopped(SqpStatus::SubproblemFailed(
                Status::IterationLimit
            )))
        );
    }
}
