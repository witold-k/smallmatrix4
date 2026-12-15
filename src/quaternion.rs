// SPDX-License-Identifier: Apache-2.0
//! Hamilton quaternions, with i*j=k and j*i=-k.
use crate::{
    float::Float,
    scalar::{NormedRing, Ring, StarNormedRing, SvdScalar},
};
use core::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Quaternion<X: Float> {
    pub w: X,
    pub i: X,
    pub j: X,
    pub k: X,
}
impl<X: Float> Quaternion<X> {
    pub fn new(w: X, i: X, j: X, k: X) -> Self {
        Self { w, i, j, k }
    }
}
impl<X: Float> Add for Quaternion<X> {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self::new(self.w + b.w, self.i + b.i, self.j + b.j, self.k + b.k)
    }
}
impl<X: Float> Sub for Quaternion<X> {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self::new(self.w - b.w, self.i - b.i, self.j - b.j, self.k - b.k)
    }
}
impl<X: Float + Neg<Output = X>> Neg for Quaternion<X> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.w, -self.i, -self.j, -self.k)
    }
}
impl<X: Float> Mul for Quaternion<X> {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let a = self;
        Self::new(
            a.w * b.w - a.i * b.i - a.j * b.j - a.k * b.k,
            a.w * b.i + a.i * b.w + a.j * b.k - a.k * b.j,
            a.w * b.j - a.i * b.k + a.j * b.w + a.k * b.i,
            a.w * b.k + a.i * b.j - a.j * b.i + a.k * b.w,
        )
    }
}
impl<X: Float + Neg<Output = X>> Ring for Quaternion<X> {
    fn zero() -> Self {
        Self::from_real(X::zero())
    }
    fn one() -> Self {
        Self::from_real(X::one())
    }
}
impl<X: Float + Neg<Output = X>> NormedRing for Quaternion<X> {
    type Real = X;
    fn norm(self) -> X {
        X::from_f64(
            Into::<f64>::into(self.w)
                .hypot(self.i.into())
                .hypot(Into::<f64>::into(self.j).hypot(self.k.into())),
        )
    }
}
impl<X: Float + Neg<Output = X>> StarNormedRing for Quaternion<X> {
    fn adjoint(self) -> Self {
        Self::new(self.w, -self.i, -self.j, -self.k)
    }
}
impl<X: Float + Neg<Output = X>> SvdScalar for Quaternion<X> {
    fn real_part(self) -> X { self.w }
    fn from_real(x: X) -> Self {
        Self::new(x, X::zero(), X::zero(), X::zero())
    }
    fn scale_real(self, x: X) -> Self {
        Self::new(self.w * x, self.i * x, self.j * x, self.k * x)
    }
    fn div_real(self, x: X) -> Self {
        Self::new(self.w / x, self.i / x, self.j / x, self.k / x)
    }
}
