//! Express the costs of making and carrying units relative to the
//! cheapest unit delivered so far. The inventory algorithm still sees
//! nonnegative integers, even after prices move across balance rows.

use super::{Problem, Stage, small};
use crate::pdlp::milp::units::price_tick;

#[derive(Clone, Copy)]
pub(super) struct Currency {
    pub(super) tick: f64,
    base: f64,
    plain: bool,
}

impl Currency {
    pub(super) fn direct(base: f64) -> Self {
        Self {
            tick: 1.,
            base,
            plain: true,
        }
    }

    pub(super) fn new(p: &Problem) -> Option<Self> {
        if p.objective().iter().all(|&v| small(v).is_some()) {
            return Some(Self::direct(p.offset()));
        }
        let tick = price_tick(p)?;
        let base = p.offset() / tick;

        // The largest direct model has 4096 periods and three
        // prices per period. With quantities below 2^16,
        // even the sum of absolute contributions fits 53 bits.
        if base.abs() > (1u64 << 48) as f64
            || p.objective()
                .iter()
                .any(|v| v.abs() / tick > (1u64 << 23) as f64)
        {
            return None;
        }

        Some(Self {
            tick,
            base,
            plain: false,
        })
    }

    // Shared capacities may price many fractional candidate columns.
    // Recover a complete integer plan cost from the original objective
    // only when the entire sum, including the offset, is exact.
    pub(super) fn shared(p: &Problem) -> Option<Self> {
        let prices = Self::new(p)?;

        if prices.plain && (p.offset().fract() != 0. || p.offset().abs() > (1u64 << 40) as f64) {
            return None;
        }
        Some(prices)
    }

    pub(super) fn relative(self, value: f64) -> i64 {
        (value / self.tick - self.base) as i64
    }

    pub(super) fn value(self, price: i64) -> f64 {
        (self.base + price as f64) * self.tick
    }

    pub(super) fn costs<'a>(
        &mut self,
        stages: impl IntoIterator<Item = &'a mut Stage>,
        p: &Problem,
    ) -> Option<()> {
        let tick = self.tick;
        self.path(stages, |j| (p.objective()[j] / tick) as i64)
    }

    pub(super) fn path<'a>(
        &mut self,
        stages: impl IntoIterator<Item = &'a mut Stage>,
        cost: impl Fn(usize) -> i64,
    ) -> Option<()> {
        let get = |j| cost(usize::from(j));
        let small_price = |v| u16::try_from(v).ok().map(u32::from);
        // A setup is paid at most once per stage. Unlike a marginal
        // price it is never multiplied by a quantity, so it can use
        // the full input price range even on a finer currency grid.
        let fixed = |v| u32::try_from(v).ok().filter(|&x| x <= 1 << 23);

        if self.plain {
            for stage in stages {
                stage.data[2] = fixed(get(stage.switch))?;
                stage.data[3] = small_price(get(stage.produce))?;
                stage.data[4] = small_price(stage.stock.map_or(0, get))?;
            }
            return Some(());
        }

        // d[t] is the minimum of today's unit price and the cost
        // of carrying the cheapest previous unit into today. Subtract
        // d[t] times (production + prior stock - stock = demand).
        // Both reduced prices are nonnegative, and at least one is
        // zero. The charge left on terminal stock must be checked too.
        let mut carry: Option<(&mut Stage, i64)> = None;

        for stage in stages {
            let unit = get(stage.produce);
            let d = if let Some((prev, delivered)) = carry.take() {
                let d = unit.min(delivered);
                prev.data[4] = small_price(delivered - d)?;
                d
            } else {
                unit
            };

            stage.data[2] = fixed(get(stage.switch))?;
            stage.data[3] = small_price(unit - d)?;
            let shift = d.checked_mul(i64::from(stage.data[0]))?;

            if shift.unsigned_abs() > 1 << 49 {
                return None;
            }
            self.base += shift as f64;

            if self.base.abs() > (1u64 << 49) as f64 {
                return None;
            }

            if let Some(stock) = stage.stock {
                carry = Some((stage, d + get(stock)));
            }
        }
        if let Some((last, delivered)) = carry {
            last.data[4] = small_price(delivered)?;
        }
        Some(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    fn model(cost: [f64; 5], base: f64) -> Problem {
        let mut p = Problem::minimize(
            cost.to_vec(),
            Csr::from_triplets(
                4,
                5,
                [
                    (0, 0, 1.),
                    (0, 4, -1.),
                    (1, 1, 1.),
                    (1, 4, 1.),
                    (2, 0, 1.),
                    (2, 2, -3.),
                    (3, 1, 1.),
                    (3, 3, -4.),
                ],
            )
            .unwrap(),
            Bounds::new(
                vec![1., 2., f64::NEG_INFINITY, f64::NEG_INFINITY],
                vec![1., 2., 0., 0.],
            )
            .unwrap(),
            Bounds::new(vec![0.; 5], vec![3., 4., 1., 1., 3.]).unwrap(),
        )
        .unwrap();
        p.set_offset(base).unwrap();
        p
    }

    #[test]
    fn cheapest_arrival_preserves_every_integer_stock_level() {
        use crate::Device;
        for first in [-2.5, 0., 1.5, 4.] {
            for second in [-3.25, 1., 2.25] {
                for storage in [-1.25, 0., 3.75] {
                    let p = model([first, second, 3., 0.5, storage], -1.125);
                    let flow =
                        super::super::Flow::recognize(&p, &[2, 3], Device::Cpu, || false).unwrap();

                    let a = flow.stages[0].data;
                    let b = flow.stages[1].data;
                    assert_eq!(a[3], 0);
                    assert_eq!(a[4].min(b[3]), 0);
                    let mut minimum = f64::INFINITY;

                    for stock in 0..=2 {
                        let x = [
                            f64::from(1 + stock),
                            f64::from(2 - stock),
                            1.,
                            f64::from(stock != 2),
                            f64::from(stock),
                        ];

                        let cost =
                            a[2] + a[4] * stock + b[2] * u32::from(stock != 2) + b[3] * (2 - stock);
                        assert_eq!(flow.prices.value(i64::from(cost)), p.objective_value(&x));
                        minimum = minimum.min(p.objective_value(&x));
                    }

                    let table = flow.cpu(|| false).unwrap();
                    let mut x = [0.; 5];
                    let cost = flow.point(&p, &table, &mut x, || false).unwrap();
                    assert_eq!(flow.prices.value(i64::from(cost)), minimum);
                    assert_eq!(p.objective_value(&x), minimum);
                }
            }
        }
    }

    #[test]
    fn reject_negative_setup_and_unrepresentable_price_units() {
        use crate::Device;
        for (price, base) in [
            ([1., 1., -0.5, 1., 0.], 0.),
            ([0.25, 1., 1., 1., 65536.], 0.),
            ([0.125, 1., 1., 1., 0.], (1u64 << 50) as f64),
            ([1., 1., 1., 1., f64::from_bits(1)], 0.),
            ([1., 1., 1., 1., 1.0_f64.next_up()], 0.),
        ] {
            let p = model(price, base);
            assert!(super::super::Flow::recognize(&p, &[2, 3], Device::Cpu, || false).is_none());
        }
    }
}
