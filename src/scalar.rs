// SPDX-License-Identifier: Apache-2.0
//! Algebraic capabilities; multiplication is never assumed commutative.
use crate::{complex::Complex, float::Float};
use core::ops::{Add, Mul, Neg, Sub};

/// Associative unital ring with an abelian additive group and distributivity.
pub trait Ring:
    Copy + Add<Output = Self> + Sub<Output = Self> + Mul<Output = Self> + Neg<Output = Self>
{
    fn zero() -> Self;
    fn one() -> Self;
}

/// Positive definite, subadditive, submultiplicative real norm.
pub trait NormedRing: Ring {
    type Real: Float;
    fn norm(self) -> Self::Real;
}

/// Additive, involutive adjoint reversing products.
pub trait StarNormedRing: NormedRing {
    fn adjoint(self) -> Self;
}

/// Central real scalar action and x*x = xx* = norm(x)^2 1.
/// Implementors must satisfy these laws (up to floating-point rounding).
/// The supported scalar algebras are real, complex and Hamilton quaternion.
/// A norm alone does not imply this capability.
pub trait SvdScalar: StarNormedRing {
    /// Real component. Override to avoid cancellation in the default identity.
    fn real_part(self) -> Self::Real {
        let p: f64 = (self + Self::one()).norm().into();
        let m: f64 = (self - Self::one()).norm().into();
        Self::Real::from_f64((p * p - m * m) / 4.0)
    }
    fn from_real(x: Self::Real) -> Self;
    fn scale_real(self, x: Self::Real) -> Self;
    fn div_real(self, x: Self::Real) -> Self;
}

macro_rules! real_scalar {
    ($t:ty) => {
        impl Ring for $t {
            fn zero() -> Self {
                0.0
            }
            fn one() -> Self {
                1.0
            }
        }
        impl NormedRing for $t {
            type Real = $t;
            fn norm(self) -> Self {
                self.abs()
            }
        }
        impl StarNormedRing for $t {
            fn adjoint(self) -> Self {
                self
            }
        }
        impl SvdScalar for $t {
            fn real_part(self) -> Self { self }
            fn from_real(x: Self) -> Self {
                x
            }
            fn scale_real(self, x: Self) -> Self {
                self * x
            }
            fn div_real(self, x: Self) -> Self {
                self / x
            }
        }
    };
}
real_scalar!(f32);
real_scalar!(f64);

impl<X: Float + Neg<Output = X>> Ring for Complex<X> {
    fn zero() -> Self {
        Complex::zero()
    }
    fn one() -> Self {
        Complex::one()
    }
}
impl<X: Float + Neg<Output = X>> NormedRing for Complex<X> {
    type Real = X;
    fn norm(self) -> X {
        self.abs()
    }
}
impl<X: Float + Neg<Output = X>> StarNormedRing for Complex<X> {
    fn adjoint(self) -> Self {
        self.conj()
    }
}
impl<X: Float + Neg<Output = X>> SvdScalar for Complex<X> {
    fn real_part(self) -> X { self.re }
    fn from_real(x: X) -> Self {
        Self::new(x, X::zero())
    }
    fn scale_real(self, x: X) -> Self {
        self.scale(x)
    }
    fn div_real(self, x: X) -> Self {
        Complex::div_real(self, x)
    }
}
