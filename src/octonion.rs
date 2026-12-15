// SPDX-License-Identifier: Apache-2.0
//! Cayley-Dickson octonions (a,b) = a + b l.
//! Deliberately not an implementation of the associative Ring trait.
use crate::{quaternion::Quaternion, scalar::{Ring, StarNormedRing, SvdScalar}};
use core::ops::{Add, Sub, Mul, Neg};

type Q = Quaternion<f64>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Octonion {
    pub a: Q,
    pub b: Q,
}

impl Octonion {
    pub fn new(a: Q, b: Q) -> Self { Self { a, b } }
    pub fn from_real(x: f64) -> Self { Self::new(Q::from_real(x), Q::zero()) }
    pub fn from_components(x: [f64; 8]) -> Self {
        Self::new(Q::new(x[0], x[1], x[2], x[3]), Q::new(x[4], x[5], x[6], x[7]))
    }
    pub fn components(self) -> [f64; 8] {
        [self.a.w, self.a.i, self.a.j, self.a.k, self.b.w, self.b.i, self.b.j, self.b.k]
    }
    pub fn conj(self) -> Self { Self::new(self.a.adjoint(), -self.b) }
    pub fn norm(self) -> f64 { self.components().into_iter().fold(0.0, f64::hypot) }
    pub fn scale(self, x: f64) -> Self { Self::new(self.a.scale_real(x), self.b.scale_real(x)) }
    pub fn div_real(self, x: f64) -> Self { Self::new(self.a.div_real(x), self.b.div_real(x)) }
    pub fn dot(self, rhs: Self) -> f64 {
        self.components().into_iter().zip(rhs.components()).map(|(a,b)| a*b).sum()
    }
    pub fn imaginary(self) -> Self { self - Self::from_real(self.a.w) }
}
impl Add for Octonion {
    type Output = Self;
    fn add(self, rhs: Self) -> Self { Self::new(self.a + rhs.a, self.b + rhs.b) }
}
impl Sub for Octonion {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self { Self::new(self.a - rhs.a, self.b - rhs.b) }
}
impl Neg for Octonion {
    type Output = Self;
    fn neg(self) -> Self { Self::new(-self.a, -self.b) }
}
impl Mul for Octonion {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(self.a * rhs.a - rhs.b.adjoint() * self.b,
                  rhs.b * self.a + self.b * rhs.a.adjoint())
    }
}
