// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::float::Float;
use core::ops::{Add, Div, Mul, Neg, Sub};

/// Complex scalar, with the same floating-point parameter as Matrix2D.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Complex<X: Float> {
    pub re: X,
    pub im: X,
}

impl<X: Float + Neg<Output = X>> Complex<X> {
    pub fn new(re: X, im: X) -> Self {
        Self { re, im }
    }
    pub fn zero() -> Self {
        Self::new(X::zero(), X::zero())
    }
    pub fn one() -> Self {
        Self::new(X::one(), X::zero())
    }
    pub fn conj(self) -> Self {
        Self::new(self.re, -self.im)
    }
    pub fn abs(self) -> X {
        X::from_f64(Into::<f64>::into(self.re).hypot(self.im.into()))
    }
    pub fn arg(self) -> X {
        X::from_f64(Into::<f64>::into(self.im).atan2(self.re.into()))
    }
    pub fn from_polar(radius: X, angle: X) -> Self {
        let (s, c) = Into::<f64>::into(angle).sin_cos();
        Self::new(radius * X::from_f64(c), radius * X::from_f64(s))
    }
    pub fn scale(self, factor: X) -> Self {
        Self::new(self.re * factor, self.im * factor)
    }
    pub fn div_real(self, divisor: X) -> Self {
        Self::new(self.re / divisor, self.im / divisor)
    }
    pub(crate) fn as_f64(self) -> Complex<f64> {
        Complex::new(self.re.into(), self.im.into())
    }
    pub(crate) fn from_f64(z: Complex<f64>) -> Self {
        Self::new(X::from_f64(z.re), X::from_f64(z.im))
    }
}
impl<X: Float + Neg<Output = X>> Add for Complex<X> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.re + rhs.re, self.im + rhs.im)
    }
}
impl<X: Float + Neg<Output = X>> Sub for Complex<X> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.re - rhs.re, self.im - rhs.im)
    }
}
impl<X: Float + Neg<Output = X>> Neg for Complex<X> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.re, -self.im)
    }
}
impl<X: Float + Neg<Output = X>> Mul for Complex<X> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.re * rhs.re - self.im * rhs.im,
            self.re * rhs.im + self.im * rhs.re,
        )
    }
}
impl<X: Float + Neg<Output = X>> Div for Complex<X> {
    type Output = Self;
    fn div(self, rhs: Self) -> Self {
        // Scale the divisor before forming its squared magnitude.
        let a = self.as_f64();
        let b = rhs.as_f64();
        let scale = b.re.abs().max(b.im.abs());
        let b = b.div_real(scale);
        let a = a.div_real(scale);
        Self::from_f64((a * b.conj()).div_real(b.re * b.re + b.im * b.im))
    }
}
