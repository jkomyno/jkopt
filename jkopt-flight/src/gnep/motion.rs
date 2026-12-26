use super::{Error, FEASIBILITY, Game, Rollout, State};

impl<const D: usize> Game<D> {
    /// Advance all players by one interval under constant commands.
    ///
    /// Checks separation along this arc. The returned state need not satisfy
    /// the terminal conditions or admit a further step.
    ///
    /// # Errors
    ///
    /// Rejects invalid data, commands outside the box, insufficient separation
    /// and nonfinite arithmetic.
    pub fn advance(
        &self,
        initial: &[State<D>],
        controls: &[[f64; D]],
    ) -> Result<Vec<State<D>>, Error> {
        self.observation_margin(initial)?;
        let (next, _) = self.replay_interval(initial, controls)?;
        Ok(next)
    }

    /// Charge each player for its current position error, velocity and command.
    ///
    /// This excludes the terminal cost. Use [`Self::advance`] to check the
    /// resulting state.
    ///
    /// # Errors
    ///
    /// Rejects invalid data, commands outside the box, insufficient initial
    /// separation and nonfinite arithmetic.
    pub fn stage_costs(
        &self,
        initial: &[State<D>],
        controls: &[[f64; D]],
    ) -> Result<Vec<f64>, Error> {
        self.check_initial(initial)?;
        self.check_controls(controls)?;

        let mut costs = vec![0.; initial.len()];
        self.add_costs(initial, Some(controls), &mut costs)?;
        Ok(costs)
    }

    /// Replay one joint command per interval and check arrival at rest.
    ///
    /// `controls[k][i]` is player `i`'s command at step `k`. Costs include the
    /// final position error and velocity. Each interval's separation bound
    /// covers the whole quadratic arc by the convex hull property of Bézier curves.
    ///
    /// # Errors
    ///
    /// Rejects invalid data, commands outside the box, separation or terminal
    /// violations and nonfinite arithmetic.
    pub fn evaluate(
        &self,
        initial: &[State<D>],
        controls: &[Vec<[f64; D]>],
    ) -> Result<Rollout<D>, Error> {
        let mut separation_margin = self.observation_margin(initial)?;

        if controls.len() != self.horizon {
            return Err(Error::Invalid("control horizon"));
        }

        let mut states = Vec::with_capacity(self.horizon + 1);

        let mut costs = vec![0.; initial.len()];
        states.push(initial.to_vec());

        for (k, commands) in controls.iter().enumerate() {
            let (next, margin) = self.replay_interval(&states[k], commands)?;
            self.add_costs(&states[k], Some(commands), &mut costs)?;
            separation_margin = separation_margin.min(margin);
            states.push(next);
        }

        let terminal = &states[self.horizon];
        self.add_costs(terminal, None, &mut costs)?;

        let mut terminal_error = 0_f64;

        for (state, goal) in terminal.iter().zip(&self.goals) {
            for (d, &target) in goal.iter().enumerate() {
                terminal_error = terminal_error
                    .max((state.position[d] - target).abs())
                    .max(state.velocity[d].abs());
            }
        }

        if terminal_error > FEASIBILITY {
            return Err(Error::Infeasible);
        }

        Ok(Rollout {
            states,
            costs,
            terminal_error,
            separation_margin,
        })
    }

    pub(super) fn check_initial(&self, initial: &[State<D>]) -> Result<(), Error> {
        self.observation_margin(initial)?;
        self.margin(initial, self.dt * 0.5)?;
        Ok(())
    }

    fn observation_margin(&self, initial: &[State<D>]) -> Result<f64, Error> {
        self.validate()?;

        if initial.len() != self.goals.len() || !finite(initial) {
            return Err(Error::Invalid("initial states"));
        }

        self.margin(initial, 0.)
    }

    fn check_controls(&self, controls: &[[f64; D]]) -> Result<(), Error> {
        if controls.len() != self.goals.len() || controls.iter().flatten().any(|u| !u.is_finite()) {
            return Err(Error::Invalid("controls"));
        }

        if controls
            .iter()
            .flatten()
            .any(|u| u.abs() > self.max_control)
        {
            return Err(Error::Infeasible);
        }

        Ok(())
    }

    fn margin(&self, states: &[State<D>], offset: f64) -> Result<f64, Error> {
        let mut minimum = f64::INFINITY;

        for [left, right] in states.array_windows() {
            let gap = difference_lower(right.position[0], left.position[0]);
            let start = difference_lower(gap, self.separation);
            let margin = if offset == 0. {
                start
            } else {
                let speed = difference_lower(right.velocity[0], left.velocity[0]);
                offset.mul_add(speed, start).next_down()
            };

            if !margin.is_finite() {
                return Err(Error::Numerical);
            }

            if margin < -FEASIBILITY {
                return Err(Error::Infeasible);
            }

            minimum = minimum.min(margin);
        }

        Ok(minimum)
    }

    fn replay_interval(
        &self,
        states: &[State<D>],
        controls: &[[f64; D]],
    ) -> Result<(Vec<State<D>>, f64), Error> {
        self.check_controls(controls)?;
        let middle = self.margin(states, self.dt * 0.5)?;
        let others = (controls.len() - 1) as f64;
        let total: [f64; D] = std::array::from_fn(|d| controls.iter().map(|u| u[d]).sum());
        let mut next = states.to_vec();
        let tolerance = FEASIBILITY / (self.horizon as f64);
        let velocity_tolerance = tolerance / (self.dt * self.horizon as f64).max(1.);

        for (state, control) in next.iter_mut().zip(controls) {
            for (d, &u) in control.iter().enumerate() {
                let acceleration = u + self.coupling * ((total[d] - u) / others);
                let dv = self.dt * acceleration;
                let displacement = self.dt * (state.velocity[d] + 0.5 * dv);
                state.position[d] = add(state.position[d], displacement, tolerance)?;
                state.velocity[d] = add(state.velocity[d], dv, velocity_tolerance)?;
            }
        }

        let end = self.margin(&next, 0.)?;
        Ok((next, middle.min(end)))
    }

    fn add_costs(
        &self,
        states: &[State<D>],
        controls: Option<&[[f64; D]]>,
        costs: &mut [f64],
    ) -> Result<(), Error> {
        for (i, cost) in costs.iter_mut().enumerate() {
            let state = &states[i];

            for d in 0..D {
                let error = state.position[d] - self.goals[i][d];
                let effort = controls.map_or(0., |u| self.effort * u[i][d].powi(2));
                *cost += 0.5 * (error.powi(2) + state.velocity[d].powi(2) + effort);
            }

            if !cost.is_finite() {
                return Err(Error::Numerical);
            }
        }

        Ok(())
    }
}

// TwoSum recovers the low term lost to rounding.
fn two_sum(value: f64, change: f64) -> (f64, f64) {
    let sum = value + change;
    let high = sum - value;
    let low = (value - (sum - high)) + (change - high);
    (sum, low)
}

fn difference_lower(a: f64, b: f64) -> f64 {
    let (difference, low) = two_sum(a, -b);

    if low < 0. {
        difference.next_down()
    } else {
        difference
    }
}

fn add(value: f64, change: f64, tolerance: f64) -> Result<f64, Error> {
    let (sum, low) = two_sum(value, change);

    if !low.is_finite() || low.abs() > tolerance {
        return Err(Error::Numerical);
    }

    Ok(sum)
}

fn finite<const D: usize>(states: &[State<D>]) -> bool {
    states.iter().all(|state| {
        state
            .position
            .iter()
            .chain(&state.velocity)
            .all(|v| v.is_finite())
    })
}
