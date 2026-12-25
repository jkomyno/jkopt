use super::{Grid, Value};
use crate::Error;
use std::f64::consts::{PI, TAU};

#[derive(Clone, Copy)]
struct Corner {
    index: usize,
    weight: f64,
    gap: f64,
}

fn bracket(index: usize, upper: usize, fraction: f64, spacing: f64) -> [Corner; 2] {
    [
        Corner {
            index,
            weight: 1. - fraction,
            gap: spacing * fraction,
        },
        Corner {
            index: upper,
            weight: fraction,
            gap: spacing * (1. - fraction),
        },
    ]
}

fn periodic(angle: f64, count: usize) -> [Corner; 2] {
    if count == 1 {
        return bracket(0, 0, 0., 0.);
    }
    let spacing = TAU / count as f64;
    let location = angle.rem_euclid(TAU) / spacing;
    let index = location.floor() as usize % count;
    bracket(index, (index + 1) % count, location.fract(), spacing)
}

impl Grid {
    pub(super) fn interpolate(&self, r: f64, alpha: f64, beta: f64, t: usize) -> Value {
        let clearance = r - self.game.radius;

        if t == 0 {
            return Value::exact(clearance);
        }

        let floor = clearance - self.game.travel(t);

        if r > self.mesh.spacing * self.mesh.cells as f64 {
            return Value {
                estimate: floor,
                lower: floor,
                upper: clearance,
            };
        }

        let [a, b] = self.width;
        let location = r / self.mesh.spacing;
        let index = (location.floor() as usize).min(self.mesh.cells - 1);
        let fraction = (location - index as f64).clamp(0., 1.);
        let time = self.game.dt * t as f64;
        let mut result = Value {
            estimate: 0.,
            lower: floor,
            upper: clearance,
        };

        for i in bracket(index, index + 1, fraction, self.mesh.spacing) {
            for j in periodic(alpha, a) {
                for k in periodic(beta, b) {
                    let weight = i.weight * j.weight * k.weight;

                    if weight == 0. {
                        continue;
                    }

                    let node = self.layers[t][(i.index * a + j.index) * b + k.index];

                    // Applying the same heading increments keeps the angular
                    // differences fixed in world coordinates throughout a play.
                    let error = i.gap
                        + time * (self.game.evader.speed * j.gap + self.game.pursuer.speed * k.gap);

                    result.estimate += weight * node.estimate;
                    result.lower = result.lower.max(node.lower - error);
                    result.upper = result.upper.min(node.upper + error);
                }
            }
        }
        result
    }

    /// Midpoint of the outermost radial grid interval with an estimated
    /// capture at its inner edge. Both angles are relative to the line from
    /// pursuer to evader. This slice does not assume a connected capture set.
    ///
    /// # Errors
    ///
    /// Returns an error for nonfinite angles or an unavailable time layer.
    pub fn boundary(&self, bearings: [f64; 2], remaining: usize) -> Result<f64, Error> {
        if remaining > self.mesh.steps || !bearings.iter().all(|v| v.is_finite()) {
            return Err(Error::Invalid("capture boundary"));
        }
        if remaining == 0 {
            return Ok(self.game.radius);
        }

        let [alpha, beta] = bearings.map(super::wrap);

        for i in (0..self.mesh.cells).rev() {
            let r = i as f64 * self.mesh.spacing;

            if self.interpolate(r, alpha, beta, remaining).estimate <= self.guard(remaining) {
                return Ok(r + 0.5 * self.mesh.spacing);
            }
        }

        Err(Error::Invalid("empty capture grid"))
    }

    /// An outer disc for all headings at the given remaining horizon.
    /// Include every uncertain cell up to the maximum closing distance.
    /// The bound assumes the sampled-time kinematics and real arithmetic.
    /// See the crate guide for the one-sided guarantee.
    ///
    /// # Errors
    ///
    /// Returns an error for a time layer past the computed horizon.
    pub fn cover_radius(&self, remaining: usize) -> Result<f64, Error> {
        if remaining > self.mesh.steps {
            return Err(Error::Invalid("capture layer"));
        }
        if remaining == 0 {
            return Ok(self.game.radius);
        }

        let angular = |width: usize, speed: f64| {
            if width == 1 {
                0.
            } else {
                speed * (PI / width as f64)
            }
        };

        let [a, b] = self.width;
        let half = 0.5 * self.mesh.spacing;
        let margin = half
            + self.game.dt
                * remaining as f64
                * (angular(a, self.game.evader.speed) + angular(b, self.game.pursuer.speed))
            + self.guard(remaining);

        let cells = self.layers[remaining].chunks_exact(a * b);

        for (i, layer) in cells.enumerate().rev() {
            if layer.iter().any(|v| v.lower <= margin) {
                // Outside the maximum closing distance the direct speed bound applies.
                let reach = self.game.radius + self.game.travel(remaining);
                return Ok((i as f64 * self.mesh.spacing + half).min(reach));
            }
        }

        Err(Error::Invalid("empty capture grid"))
    }
}
