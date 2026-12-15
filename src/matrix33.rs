// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::{float::Float, vector3d::Vector3D};
use core::ops::{Add, Mul, Neg, Sub};
/// Fixed-size 3x3 counterpart of the existing 2x2 matrix.
#[derive(Clone, Copy, Debug)]
pub struct Matrix33<X: Float> {
    pub v11: X,
    pub v12: X,
    pub v13: X,
    pub v21: X,
    pub v22: X,
    pub v23: X,
    pub v31: X,
    pub v32: X,
    pub v33: X,
}

impl<X: Float + Neg<Output = X>> Matrix33<X> {
    #[allow(clippy::too_many_arguments)]
    pub fn from_elements(
        v11: X,
        v12: X,
        v13: X,
        v21: X,
        v22: X,
        v23: X,
        v31: X,
        v32: X,
        v33: X,
    ) -> Self {
        Self {
            v11,
            v12,
            v13,
            v21,
            v22,
            v23,
            v31,
            v32,
            v33,
        }
    }

    pub fn from_rows(a: [[X; 3]; 3]) -> Self {
        Self::from_elements(
            a[0][0], a[0][1], a[0][2], a[1][0], a[1][1], a[1][2], a[2][0], a[2][1], a[2][2],
        )
    }

    pub fn to_rows(&self) -> [[X; 3]; 3] {
        [
            [self.v11, self.v12, self.v13],
            [self.v21, self.v22, self.v23],
            [self.v31, self.v32, self.v33],
        ]
    }

    pub fn new() -> Self {
        Self::from_rows([[X::zero(); 3]; 3])
    }

    pub fn identity() -> Self {
        Self::from_diag(X::one(), X::one(), X::one())
    }

    pub fn from_diag(a: X, b: X, c: X) -> Self {
        Self::from_rows([
            [a, X::zero(), X::zero()],
            [X::zero(), b, X::zero()],
            [X::zero(), X::zero(), c],
        ])
    }

    pub fn transpose(&self) -> Self {
        let a = self.to_rows();
        Self::from_rows(core::array::from_fn(|i| core::array::from_fn(|j| a[j][i])))
    }

    pub fn det(&self) -> X {
        let a = self.to_rows();
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    }

    /// Non-iterative cubic/eigenspace SVD. Returns false if residual checks fail.
    pub fn svd(&self, u: &mut Self, s: &mut Self, vt: &mut Self) -> bool {
        let a = self
            .to_rows()
            .map(|r| r.map(|z| crate::complex::Complex::new(z.into(), 0.0)));
        let Some((l, d, r)) = crate::svd33analytic::svd(a) else {
            return false;
        };
        let d = d.map(X::from_f64);
        if d.iter().any(|x| !Into::<f64>::into(*x).is_finite()) {
            return false;
        }
        *u = Self::from_rows(l.map(|r| r.map(|z| X::from_f64(z.re))));
        *vt = Self::from_rows(r.map(|r| r.map(|z| X::from_f64(z.re))));
        *s = Self::from_diag(d[0], d[1], d[2]);
        true
    }

    /// Explicit alias for the analytical SVD.
    pub fn svd_analytic(&self, u: &mut Self, s: &mut Self, vt: &mut Self) -> bool {
        self.svd(u, s, vt)
    }
}

impl<X: Float + Neg<Output = X>> Default for Matrix33<X> {
    fn default() -> Self {
        Self::new()
    }
}

impl<X: Float + Neg<Output = X>> Add for Matrix33<X> {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        let a = self.to_rows();
        let b = r.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| a[i][j] + b[i][j])
        }))
    }
}

impl<X: Float + Neg<Output = X>> Sub for Matrix33<X> {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        let a = self.to_rows();
        let b = r.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| a[i][j] - b[i][j])
        }))
    }
}

impl<X: Float + Neg<Output = X>> Mul for Matrix33<X> {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        let a = self.to_rows();
        let b = r.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| (0..3).fold(X::zero(), |s, k| s + a[i][k] * b[k][j]))
        }))
    }
}

impl<X: Float + Neg<Output = X>> Mul<Vector3D<X>> for Matrix33<X> {
    type Output = Vector3D<X>;
    fn mul(self, r: Vector3D<X>) -> Self::Output {
        let a = self.to_rows();
        let b = [r.element1, r.element2, r.element3];
        let f = |i: usize| (0..3).fold(X::zero(), |s, k| s + a[i][k] * b[k]);
        Vector3D::new(f(0), f(1), f(2))
    }
}
