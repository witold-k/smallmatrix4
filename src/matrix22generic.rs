// SPDX-License-Identifier: Apache-2.0
//! Fixed-size matrix over an associative ring.
use crate::scalar::{Ring, StarNormedRing};
use core::ops::{Add, Mul, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Matrix22<T: Ring> {
    pub v11: T,
    pub v12: T,
    pub v21: T,
    pub v22: T,
}
impl<T: Ring> Matrix22<T> {
    pub fn new(v11: T, v12: T, v21: T, v22: T) -> Self {
        Self { v11, v12, v21, v22 }
    }
    pub fn zero() -> Self {
        Self::new(T::zero(), T::zero(), T::zero(), T::zero())
    }
    pub fn identity() -> Self {
        Self::new(T::one(), T::zero(), T::zero(), T::one())
    }
    pub fn diagonal(a: T, b: T) -> Self {
        Self::new(a, T::zero(), T::zero(), b)
    }
    pub fn mul_vector(self, x: [T; 2]) -> [T; 2] {
        [
            self.v11 * x[0] + self.v12 * x[1],
            self.v21 * x[0] + self.v22 * x[1],
        ]
    }
}
impl<T: StarNormedRing> Matrix22<T> {
    pub fn adjoint(self) -> Self {
        Self::new(
            self.v11.adjoint(),
            self.v21.adjoint(),
            self.v12.adjoint(),
            self.v22.adjoint(),
        )
    }
}
impl<T: Ring> Add for Matrix22<T> {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self::new(
            self.v11 + b.v11,
            self.v12 + b.v12,
            self.v21 + b.v21,
            self.v22 + b.v22,
        )
    }
}
impl<T: Ring> Sub for Matrix22<T> {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self::new(
            self.v11 - b.v11,
            self.v12 - b.v12,
            self.v21 - b.v21,
            self.v22 - b.v22,
        )
    }
}
impl<T: Ring> Mul for Matrix22<T> {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        let x = self.mul_vector([b.v11, b.v21]);
        let y = self.mul_vector([b.v12, b.v22]);
        Self::new(x[0], y[0], x[1], y[1])
    }
}

impl<T: Ring> core::ops::Neg for Matrix22<T> {
    type Output = Self;

    fn neg(self) -> Self {
        Self::new(-self.v11, -self.v12, -self.v21, -self.v22)
    }
}

impl<T: Ring> Ring for Matrix22<T> {
    fn zero() -> Self {
        Self::zero()
    }

    fn one() -> Self {
        Self::identity()
    }
}
