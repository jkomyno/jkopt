//! Checked floating-point arithmetic for allocation-free kernels.

use core::fmt;

/// Why a checked arithmetic operation could not produce a usable value.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ArithmeticError {
    /// A finite result was not representable: the operation overflowed.
    Overflow,
    /// A divisor was zero.
    DivisionByZero,
    /// An input was NaN, infinite, negative where forbidden, or otherwise invalid.
    InvalidValue,
}

impl fmt::Display for ArithmeticError {
    fn fmt(&self, formatter: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            Self::Overflow => "arithmetic overflow",
            Self::DivisionByZero => "division by zero",
            Self::InvalidValue => "invalid value",
        };

        formatter.write_str(message)
    }
}

impl core::error::Error for ArithmeticError {}

mod sealed {
    pub trait Sealed {}
}

/// Floating-point scalar with checked arithmetic and a pure-core square root.
///
/// The trait is sealed: [`f32`] and [`f64`] are the only implementors.
///
/// # Examples
///
/// ```
/// use jkopt_embedded::{ArithmeticError, Scalar};
///
/// assert_eq!(1.0_f32.add(2.0), Ok(3.0));
/// assert_eq!(1.0_f32.div(0.0), Err(ArithmeticError::DivisionByZero));
/// assert_eq!(<f64 as Scalar>::sqrt(-1.0), Err(ArithmeticError::InvalidValue));
/// ```
pub trait Scalar: sealed::Sealed + Copy + PartialOrd + fmt::Debug {
    /// Wider accumulator type used by dot products and sum-of-squares.
    type Wide: Copy + PartialOrd;

    /// The additive identity.
    const ZERO: Self;

    /// The multiplicative identity.
    const ONE: Self;

    /// The additive identity of [`Scalar::Wide`].
    const WIDE_ZERO: Self::Wide;

    /// Checks that this value is finite, returning it unchanged.
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::InvalidValue`] for NaN and infinities.
    fn validate(self) -> Result<Self, ArithmeticError>;

    /// Checked addition.
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::Overflow`] when the result is not finite.
    fn add(self, rhs: Self) -> Result<Self, ArithmeticError>;

    /// Checked subtraction.
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::Overflow`] when the result is not finite.
    fn sub(self, rhs: Self) -> Result<Self, ArithmeticError>;

    /// Checked multiplication.
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::Overflow`] when the result is not finite.
    fn mul(self, rhs: Self) -> Result<Self, ArithmeticError>;

    /// Checked division.
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::DivisionByZero`] for a zero divisor and
    /// [`ArithmeticError::Overflow`] when the result is not finite.
    fn div(self, rhs: Self) -> Result<Self, ArithmeticError>;

    /// Checked absolute value.
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::Overflow`] for a non-finite input.
    fn abs(self) -> Result<Self, ArithmeticError>;

    /// Accumulates `acc + a * b` with checked arithmetic.
    ///
    /// # Errors
    ///
    /// Returns an arithmetic error when a product or the sum is not finite.
    fn mac(acc: Self::Wide, a: Self, b: Self) -> Result<Self::Wide, ArithmeticError>;

    /// Narrows a wide accumulator to this scalar.
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::InvalidValue`] when the widened value is not
    /// finite.
    fn narrow(value: Self::Wide) -> Result<Self, ArithmeticError>;

    /// Pure-core square root with power-of-two scaling.
    ///
    /// # Errors
    ///
    /// Returns [`ArithmeticError::InvalidValue`] for negative or non-finite
    /// input.
    fn sqrt(self) -> Result<Self, ArithmeticError>;

    /// Square root of a wide sum of squares.
    ///
    /// # Errors
    ///
    /// Propagates [`Scalar::narrow`] and [`Scalar::sqrt`] failures.
    fn sqrt_sum(value: Self::Wide) -> Result<Self, ArithmeticError> {
        Self::narrow(value)?.sqrt()
    }
}

macro_rules! implement_scalar {
    ($ty:ty, $bits:ty, $fraction_bits:expr, $bias:expr, $exponent_mask:expr, $subnormal_shift:expr) => {
        impl sealed::Sealed for $ty {}

        impl Scalar for $ty {
            type Wide = Self;

            const ZERO: Self = 0.0;
            const ONE: Self = 1.0;
            const WIDE_ZERO: Self::Wide = 0.0;

            fn validate(self) -> Result<Self, ArithmeticError> {
                if self.is_finite() {
                    Ok(self)
                } else {
                    Err(ArithmeticError::InvalidValue)
                }
            }

            fn add(self, rhs: Self) -> Result<Self, ArithmeticError> {
                let result = self + rhs;

                if result.is_finite() {
                    Ok(result)
                } else {
                    Err(ArithmeticError::Overflow)
                }
            }

            fn sub(self, rhs: Self) -> Result<Self, ArithmeticError> {
                let result = self - rhs;

                if result.is_finite() {
                    Ok(result)
                } else {
                    Err(ArithmeticError::Overflow)
                }
            }

            fn mul(self, rhs: Self) -> Result<Self, ArithmeticError> {
                let result = self * rhs;

                if result.is_finite() {
                    Ok(result)
                } else {
                    Err(ArithmeticError::Overflow)
                }
            }

            fn div(self, rhs: Self) -> Result<Self, ArithmeticError> {
                if rhs == 0.0 {
                    return Err(ArithmeticError::DivisionByZero);
                }

                let result = self / rhs;

                if result.is_finite() {
                    Ok(result)
                } else {
                    Err(ArithmeticError::Overflow)
                }
            }

            fn abs(self) -> Result<Self, ArithmeticError> {
                if self < 0.0 {
                    <Self as Scalar>::sub(0.0, self)
                } else if self == 0.0 {
                    Ok(0.0)
                } else {
                    self.validate().map_err(|_| ArithmeticError::Overflow)
                }
            }

            fn mac(acc: Self::Wide, a: Self, b: Self) -> Result<Self::Wide, ArithmeticError> {
                let product = <Self as Scalar>::mul(a, b)?;
                <Self as Scalar>::add(acc, product)
            }

            fn narrow(value: Self::Wide) -> Result<Self, ArithmeticError> {
                <Self as Scalar>::validate(value)
            }

            fn sqrt(self) -> Result<Self, ArithmeticError> {
                let value = self.validate()?;

                if value < 0.0 {
                    return Err(ArithmeticError::InvalidValue);
                }

                if value == 0.0 {
                    return Ok(0.0);
                }

                let bits = value.to_bits();
                let raw_exponent = ((bits >> $fraction_bits) & $exponent_mask) as i32;
                let fraction_mask = ((1 as $bits) << $fraction_bits) - 1;
                let one_exponent = ($bias as $bits) << $fraction_bits;
                let subnormal_scale = <$ty>::from_bits(
                    (($bias as $bits) + ($subnormal_shift as $bits)) << $fraction_bits,
                );
                let (mantissa, exponent) = if raw_exponent == 0 {
                    let scaled = value * subnormal_scale;
                    let scaled_bits = scaled.to_bits();
                    let scaled_exponent = ((scaled_bits >> $fraction_bits) & $exponent_mask) as i32;
                    let mantissa = <$ty>::from_bits((scaled_bits & fraction_mask) | one_exponent);
                    let exponent = scaled_exponent - $bias - $subnormal_shift as i32;

                    (mantissa, exponent)
                } else {
                    let mantissa = <$ty>::from_bits((bits & fraction_mask) | one_exponent);
                    let exponent = raw_exponent - $bias;

                    (mantissa, exponent)
                };
                let (radicand, half_exponent) = if exponent % 2 == 0 {
                    (mantissa, exponent / 2)
                } else {
                    (mantissa * 2.0, (exponent - 1) / 2)
                };
                let mut estimate: $ty = 1.5;
                let half: $ty = 0.5;

                for _ in 0..8 {
                    estimate = (estimate + radicand / estimate) * half;
                }

                let scale_bits = ((half_exponent + $bias) as $bits) << $fraction_bits;
                let scale = <$ty>::from_bits(scale_bits);
                let result = estimate * scale;

                if result.is_finite() {
                    Ok(result)
                } else {
                    Err(ArithmeticError::Overflow)
                }
            }
        }
    };
}

implement_scalar!(f32, u32, 23, 127, 0xff, 126);
implement_scalar!(f64, u64, 52, 1023, 0x7ff, 1022);

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn validation_rejects_non_finite_values() {
        assert_eq!(f32::NAN.validate(), Err(ArithmeticError::InvalidValue));
        assert_eq!(f64::INFINITY.validate(), Err(ArithmeticError::InvalidValue));
        assert_eq!(
            f64::NEG_INFINITY.validate(),
            Err(ArithmeticError::InvalidValue)
        );
        assert_eq!(1.5_f32.validate(), Ok(1.5));
    }

    #[test]
    fn checked_operations_report_overflow_and_zero_division() {
        assert_eq!(f32::MAX.add(f32::MAX), Err(ArithmeticError::Overflow));
        assert_eq!(f64::MAX.mul(2.0), Err(ArithmeticError::Overflow));
        assert_eq!(1.0_f64.div(0.0), Err(ArithmeticError::DivisionByZero));
        assert_eq!(<f32 as Scalar>::abs(1.0), Ok(1.0));
        assert_eq!(<f64 as Scalar>::abs(-2.0), Ok(2.0));
        assert_eq!(
            <f32 as Scalar>::abs(f32::INFINITY),
            Err(ArithmeticError::Overflow)
        );
        assert_eq!(
            f64::mac(f64::MAX, f64::MAX, 2.0),
            Err(ArithmeticError::Overflow)
        );
    }

    #[test]
    fn square_root_matches_std_across_scales() {
        let values_f32 = [
            0.0_f32,
            1e-30,
            1e-20,
            0.25,
            1.0,
            2.0,
            3.0,
            4.0,
            1e20,
            1e30,
            f32::MAX,
        ];

        for value in values_f32 {
            let expected = value.sqrt();
            let actual = <f32 as Scalar>::sqrt(value).expect("finite non-negative input");
            let tolerance = expected.abs().max(1.0) * 2e-6;
            assert!(
                (actual - expected).abs() <= tolerance,
                "sqrt({value}) = {actual}, expected {expected}"
            );
        }

        let tiny_f32 = f32::from_bits(1);
        let tiny_actual = <f32 as Scalar>::sqrt(tiny_f32).expect("subnormal");
        assert!((tiny_actual - tiny_f32.sqrt()).abs() < 1e-10);

        let values_f64 = [
            0.0_f64,
            1e-300,
            1e-200,
            0.25,
            1.0,
            2.0,
            3.0,
            4.0,
            1e200,
            1e300,
            f64::MAX,
        ];

        for value in values_f64 {
            let expected = value.sqrt();
            let actual = <f64 as Scalar>::sqrt(value).expect("finite non-negative input");
            let tolerance = expected.abs().max(1.0) * 1e-12;
            assert!(
                (actual - expected).abs() <= tolerance,
                "sqrt({value}) = {actual}, expected {expected}"
            );
        }

        assert_eq!(
            <f32 as Scalar>::sqrt(-1.345),
            Err(ArithmeticError::InvalidValue)
        );
        assert_eq!(
            <f64 as Scalar>::sqrt(f64::NAN),
            Err(ArithmeticError::InvalidValue)
        );
        assert_eq!(
            <f64 as Scalar>::sqrt(f64::INFINITY),
            Err(ArithmeticError::InvalidValue)
        );
    }
}
