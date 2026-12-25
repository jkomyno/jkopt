//! Two carts tracking moving references along a shared track.

use jkopt::trajectory::{Dual, Method, Model, Shooting, Terms, Trajectory};
use jkopt::{Bounds, SqpSettings, SqpStatus};
use std::num::NonZeroUsize;

struct Carts;

impl Model for Carts {
    fn dynamics(&self, _: usize, x: &[Dual], u: &[Dual], next: &mut [Dual]) {
        // Unit sample time, constant acceleration. State order is p0, v0, p1, v1.
        for (i, &a) in u.iter().enumerate() {
            let j = 2 * i;
            next[j] = x[j] + x[j + 1] + 0.5 * a;
            next[j + 1] = x[j + 1] + a;
        }
    }

    fn stage(&self, k: usize, _: &[Dual], u: &[Dual], next: &[Dual], terms: &mut Terms) {
        let t = (k + 1) as f64;

        for (i, target) in [0.8 * t, 2. + 0.5 * t].into_iter().enumerate() {
            terms.cost((next[2 * i] - target).square() + 0.1 * u[i].square());
        }
        terms.bound("spacing", next[2] - next[0], 1., f64::INFINITY);
    }

    fn terminal(&self, x: &[Dual], terms: &mut Terms) {
        terms.capture("front arrival", &[x[2] - 5.], 0.15, 1e-6);
        terms.cost((x[1] - 0.5).square() + (x[3] - 0.5).square());
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let bounds = Bounds::new(vec![-0.6; 2], vec![0.6; 2])?;
    let problem = Trajectory {
        model: &Carts,
        initial: &[0., 0., 2., 0.],
        controls: &bounds,
        scenarios: 0,
        shooting: Shooting::Multiple(NonZeroUsize::new(2).unwrap()),
    };

    let settings = SqpSettings::default();
    let result = problem.solve(&[0.; 12], Method::Sqp, settings.clone())?;

    if result.report.status != SqpStatus::Converged || result.report.violation > settings.tolerance
    {
        return Err(format!("Plan rejected with {:?}", result.report).into());
    }

    println!("step    rear   front     gap   a_rear  a_front");
    for (k, (x, u)) in result
        .states
        .iter()
        .zip(result.controls.as_chunks::<2>().0)
        .enumerate()
    {
        println!(
            "{:4} {:7.3} {:7.3} {:7.3} {:8.3} {:8.3}",
            k + 1,
            x[0],
            x[2],
            x[2] - x[0],
            u[0],
            u[1]
        );
    }
    Ok(())
}
