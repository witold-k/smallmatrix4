// SPDX-License-Identifier: Apache-2.0
//! Fixed-size matrices over an associative ring.
use crate::scalar::{Ring, StarNormedRing};
use core::ops::{Add, Mul, Sub};

/// Row-major matrix. Multiplication preserves scalar operand order.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Matrix33<T: Ring> {
    pub rows: [[T; 3]; 3],
}

impl<T: Ring> Matrix33<T> {
    pub fn new(rows: [[T; 3]; 3]) -> Self {
        Self { rows }
    }
    pub fn zero() -> Self {
        Self::new([[T::zero(); 3]; 3])
    }
    pub fn identity() -> Self {
        Self::diagonal([T::one(); 3])
    }
    pub fn diagonal(d: [T; 3]) -> Self {
        Self::new(core::array::from_fn(|i| {
            core::array::from_fn(|j| if i == j { d[i] } else { T::zero() })
        }))
    }
    pub fn column(self, j: usize) -> [T; 3] {
        self.rows.map(|row| row[j])
    }
    pub fn from_columns(columns: [[T; 3]; 3]) -> Self {
        Self::new(core::array::from_fn(|i| core::array::from_fn(|j| columns[j][i])))
    }
    pub fn mul_vector(self, x: [T; 3]) -> [T; 3] {
        self.rows.map(|row| (0..3).fold(T::zero(), |sum, j| sum + row[j] * x[j]))
    }
}
impl<T: StarNormedRing> Matrix33<T> {
    pub fn adjoint(self) -> Self {
        Self::from_columns(self.rows.map(|row| row.map(|x| x.adjoint())))
    }
}
impl<T: Ring> Add for Matrix33<T> {
    type Output = Self;
    fn add(self, b: Self) -> Self {
        Self::new(core::array::from_fn(|i| core::array::from_fn(|j| self.rows[i][j] + b.rows[i][j])))
    }
}
impl<T: Ring> Sub for Matrix33<T> {
    type Output = Self;
    fn sub(self, b: Self) -> Self {
        Self::new(core::array::from_fn(|i| core::array::from_fn(|j| self.rows[i][j] - b.rows[i][j])))
    }
}
impl<T: Ring> Mul for Matrix33<T> {
    type Output = Self;
    fn mul(self, b: Self) -> Self {
        Self::from_columns(core::array::from_fn(|j| self.mul_vector(b.column(j))))
    }
}
