//! Floating-point working precisions.
//!
//! The solver iterates in a working precision chosen at run time through
//! [`Precision`] and verifies results in `f64`. [`Real`] is the compile-time
//! side of that choice: kernels are written once against it and monomorphized
//! for each supported float.

pub(crate) mod products;

use core::fmt::{Debug, Display};
use core::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

/// Retain the rounding remainders of products and additions when
/// large, opposite objective terms cancel.
#[derive(Clone, Copy, Default)]
pub(crate) struct Dot {
    pub(crate) sum: f64,
    pub(crate) error: f64,
}

impl Dot {
    pub(crate) fn accumulate(&mut self, a: f64, b: f64) {
        self.add_product(a, b);
    }

    /// Also return the combined magnitude of the two rounding remainders.
    #[inline]
    pub(crate) fn add_product(&mut self, a: f64, b: f64) -> f64 {
        let product = a * b;
        let next = self.sum + product;
        let rounded = next - self.sum;
        let add_error = (self.sum - (next - rounded)) + (product - rounded);
        let mul_error = a.mul_add(b, -product);
        self.error += add_error + mul_error;
        self.sum = next;

        add_error.abs() + mul_error.abs()
    }

    pub(crate) fn accumulate_scaled(&mut self, scale: f64, dot: Self) {
        self.accumulate(scale, dot.sum);
        self.accumulate(scale, dot.error);
    }

    pub(crate) fn value(self) -> f64 {
        self.sum + self.error
    }
}

mod sealed {
    pub trait Sealed {}

    impl Sealed for f32 {}

    impl Sealed for f64 {}
}

/// A floating-point type that solver kernels can iterate in.
///
/// The trait is sealed: `f32` and `f64` are the only implementors, which lets
/// kernels rely on IEEE 754 semantics for infinities.
///
/// # Examples
///
/// ```
/// use jkopt::Real;
///
/// fn squared_norm<T: Real>(values: &[T]) -> T {
///     values.iter().fold(T::ZERO, |sum, &v| sum + v * v)
/// }
///
/// assert_eq!(squared_norm(&[3.0_f32, 4.0]), 25.0);
/// assert_eq!(squared_norm(&[3.0_f64, 4.0]), 25.0);
/// ```
pub trait Real:
    sealed::Sealed
    + Copy
    + PartialOrd
    + Default
    + Debug
    + Display
    + Send
    + Sync
    + 'static
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
    + AddAssign
    + SubAssign
    + MulAssign
{
    /// Additive identity.
    const ZERO: Self;
    /// Multiplicative identity.
    const ONE: Self;
    /// Positive infinity, used for absent upper bounds.
    const INFINITY: Self;
    /// Negative infinity, used for absent lower bounds.
    const NEG_INFINITY: Self;
    /// The precision this type corresponds to.
    const PRECISION: Precision;

    /// Rounds an `f64` to this type. Infinities are preserved.
    fn from_f64(value: f64) -> Self;
    /// Widens this value to `f64` exactly.
    fn to_f64(self) -> f64;
    /// Absolute value.
    fn abs(self) -> Self;
    /// Square root.
    fn sqrt(self) -> Self;
    /// The larger of two values.
    fn max(self, other: Self) -> Self;
    /// The smaller of two values.
    fn min(self, other: Self) -> Self;
    /// Whether the value is neither infinite nor NaN.
    fn is_finite(self) -> bool;
}

macro_rules! impl_real {
    ($ty:ty, $precision:expr) => {
        impl Real for $ty {
            const ZERO: Self = 0.0;
            const ONE: Self = 1.0;
            const INFINITY: Self = <$ty>::INFINITY;
            const NEG_INFINITY: Self = <$ty>::NEG_INFINITY;
            const PRECISION: Precision = $precision;

            #[inline]
            #[allow(clippy::cast_possible_truncation)]
            fn from_f64(value: f64) -> Self {
                value as $ty
            }
            #[inline]
            fn to_f64(self) -> f64 {
                f64::from(self)
            }
            #[inline]
            fn abs(self) -> Self {
                <$ty>::abs(self)
            }
            #[inline]
            fn sqrt(self) -> Self {
                <$ty>::sqrt(self)
            }
            #[inline]
            fn max(self, other: Self) -> Self {
                <$ty>::max(self, other)
            }
            #[inline]
            fn min(self, other: Self) -> Self {
                <$ty>::min(self, other)
            }
            #[inline]
            fn is_finite(self) -> bool {
                <$ty>::is_finite(self)
            }
        }
    };
}

impl_real!(f32, Precision::F32);
impl_real!(f64, Precision::F64);

/// The storage and arithmetic precision of an iteration.
///
/// The solver grades residuals in `f64` against the original problem.
/// Narrower storage can reduce the accuracy the iterations attain.
///
/// ```
/// use jkopt::{Device, Precision, Settings};
/// let settings = Settings {
///     device: Device::Cuda,
///     precision: Precision::Mixed,
///     ..Settings::default()
/// };
/// assert_eq!(settings.precision.to_string(), "mixed");
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Default)]
#[non_exhaustive]
pub enum Precision {
    /// Store matrix values and iterate vectors in `f32`.
    F32,
    /// Store matrix values and iterate vectors in `f64`. The default.
    #[default]
    F64,
    /// Store the scaled constraint matrix and its transpose in `f32`.
    /// PDHG widens the coefficients before multiplying and keeps the
    /// vectors, quadratic term, partial sums and reductions in `f64`.
    /// Requires a single CUDA or wgpu device with native double precision.
    /// Unsupported devices return [`crate::SettingsError::PrecisionUnsupported`].
    Mixed,
}

impl Display for Precision {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.write_str(match self {
            Self::F32 => "f32",
            Self::F64 => "f64",
            Self::Mixed => "mixed",
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn infinities_survive_narrowing() {
        assert_eq!(f32::from_f64(f64::INFINITY), f32::INFINITY);
        assert_eq!(f32::from_f64(f64::NEG_INFINITY), f32::NEG_INFINITY);
        assert!(!f32::from_f64(f64::INFINITY).is_finite());
    }
}
