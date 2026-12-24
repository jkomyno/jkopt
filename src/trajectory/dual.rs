//! Forward differentiation in one direction.

use std::ops::{Add, Div, Mul, Neg, Sub};

/// A scalar value and its directional derivative. Use ordinary arithmetic in model callbacks.
#[derive(Clone, Copy, Default, Debug, PartialEq)]
#[cfg_attr(
    feature = "python",
    pyo3::pyclass(frozen, from_py_object, get_all, module = "jkopt._native")
)]
pub struct Dual {
    /// Primal value.
    pub value: f64,
    /// Directional derivative propagated through the horizon.
    pub tangent: f64,
}

impl From<f64> for Dual {
    fn from(value: f64) -> Self {
        Self { value, tangent: 0. }
    }
}

impl Dual {
    /// Square the value and differentiate it.
    #[must_use]
    pub fn square(self) -> Self {
        self * self
    }

    /// Sine and cosine of a radian angle, in that order.
    #[must_use]
    pub fn sin_cos(self) -> (Self, Self) {
        let (s, c) = self.value.sin_cos();
        (
            Self {
                value: s,
                tangent: c * self.tangent,
            },
            Self {
                value: c,
                tangent: -s * self.tangent,
            },
        )
    }
}

impl Neg for Dual {
    type Output = Self;

    fn neg(self) -> Self {
        Self {
            value: -self.value,
            tangent: -self.tangent,
        }
    }
}

impl Add for Dual {
    type Output = Self;

    fn add(self, rhs: Self) -> Self {
        Self {
            value: self.value + rhs.value,
            tangent: self.tangent + rhs.tangent,
        }
    }
}

impl Sub for Dual {
    type Output = Self;

    fn sub(self, rhs: Self) -> Self {
        self + (-rhs)
    }
}

impl Mul for Dual {
    type Output = Self;

    fn mul(self, rhs: Self) -> Self {
        Self {
            value: self.value * rhs.value,
            tangent: self.tangent * rhs.value + self.value * rhs.tangent,
        }
    }
}

impl Div for Dual {
    type Output = Self;

    fn div(self, rhs: Self) -> Self {
        let value = self.value / rhs.value;
        Self {
            value,
            tangent: (self.tangent - value * rhs.tangent) / rhs.value,
        }
    }
}

macro_rules! mixed {
    ($trait:ident, $op:ident) => {
        impl $trait<f64> for Dual {
            type Output = Dual;
            fn $op(self, rhs: f64) -> Dual {
                self.$op(Dual::from(rhs))
            }
        }
        impl $trait<Dual> for f64 {
            type Output = Dual;
            fn $op(self, rhs: Dual) -> Dual {
                Dual::from(self).$op(rhs)
            }
        }
    };
}

mixed!(Add, add);
mixed!(Sub, sub);
mixed!(Mul, mul);
mixed!(Div, div);
