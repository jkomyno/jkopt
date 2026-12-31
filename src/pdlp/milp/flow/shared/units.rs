//! Recover common units after tightening production and stock limits.
//!
//! With the switches fixed, dividing every quantity (including setup
//! time) by a common divisor leaves a network with integral supplies
//! and capacities. Some optimum therefore has integral flows in the
//! smaller units, even if the input allows fractional quantities.
//! A price per unit of flow is multiplied by the divisor. A fixed
//! charge is unchanged. Only then factor a common monetary unit.

use super::{LIMIT, Model};
use crate::pdlp::milp::integral::gcd;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(super) struct Units {
    pub(super) quantity: u32,
    pub(super) price: u32,
}

impl Units {
    const ID: Self = Self {
        quantity: 1,
        price: 1,
    };

    pub(super) fn reduce(model: &mut Model) -> Self {
        let mut common = 0;
        let inputs = model.lots.iter().flat_map(|lot| {
            let [d, limit, _, _, _, stock] = lot.stage.data;
            [d, limit, stock, lot.time]
        });

        for q in model.capacity.iter().copied().chain(inputs) {
            common = gcd(common, i64::from(q));

            if common == 1 {
                return Self::ID;
            }
        }
        if common == 0 {
            return Self::ID;
        }
        let quantity = common as u32;
        let mut price = common;
        let mut largest = 0;

        for lot in &model.lots {
            let [_, _, fee, unit, hold, _] = lot.stage.data;
            price = gcd(price, i64::from(fee));
            largest = largest.max(unit).max(hold);
        }
        let price = price as u32;
        let multiplier = quantity / price;

        if largest > LIMIT / multiplier {
            return Self::ID;
        }

        for capacity in &mut model.capacity {
            *capacity /= quantity;
        }

        for lot in &mut model.lots {
            let [d, limit, fee, unit, hold, stock] = &mut lot.stage.data;
            *d /= quantity;
            *limit /= quantity;
            *fee /= price;
            *unit *= multiplier;
            *hold *= multiplier;
            *stock /= quantity;
            lot.time /= quantity;
        }

        Self { quantity, price }
    }

    pub(super) fn restore(self, model: &Model, x: &mut [f64]) {
        if self.quantity != 1 {
            for lot in &model.lots {
                x[usize::from(lot.stage.produce)] *= f64::from(self.quantity);

                if let Some(stock) = lot.stage.stock {
                    x[usize::from(stock)] *= f64::from(self.quantity);
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::{
        stock,
        tests::{line, value},
    };
    use super::*;

    fn multiple(k: u32, extra: u32) -> Model {
        line(vec![8 * k, 4 * k], 2, |j, t| {
            let d = if t == 1 { 2 * k } else { k };
            (
                [
                    d,
                    3 * k,
                    3 * k + extra,
                    1,
                    1 + j as u32,
                    if t == 0 { 2 * k } else { 0 },
                ],
                k,
            )
        })
    }

    #[test]
    fn money_and_quantity_use_independent_scales() {
        for (k, extra, price) in [(7, 0, 7), (119, 1, 1), (1024, 64, 64)] {
            let source = multiple(k, extra);
            let mut m = multiple(k, extra);
            let units = Units::reduce(&mut m);
            assert_eq!(units, Units { quantity: k, price });
            assert_eq!(m.capacity, [8, 4]);
            let mut x = [0.; 12];
            let v = stock::solve(&m, &mut x, &|| false).unwrap();
            units.restore(&m, &mut x);
            assert_eq!(value(&source, &x), v as i64 * i64::from(price));
        }
    }

    #[test]
    fn a_single_mismatched_quantity_must_prevent_division() {
        for field in 0..5 {
            let mut m = multiple(512, 0);
            let lot = &mut m.lots[0];

            match field {
                0 => lot.stage.data[0] -= 1,
                1 => lot.stage.data[1] -= 1,
                2 => lot.stage.data[5] -= 1,
                3 => lot.time -= 1,
                _ => m.capacity[0] -= 1,
            }
            assert_eq!(Units::reduce(&mut m), Units::ID);
        }
    }

    #[test]
    fn an_excessive_unit_price_leaves_all_data_unchanged() {
        let mut m = multiple(128, 1);
        m.lots[2].stage.data[3] = LIMIT;
        let data = m.lots[0].stage.data;
        assert_eq!(Units::reduce(&mut m), Units::ID);
        assert_eq!(m.capacity, [8 * 128, 4 * 128]);
        assert_eq!(data, m.lots[0].stage.data);
    }
}
