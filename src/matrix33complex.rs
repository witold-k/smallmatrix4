// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::complex::Complex;
use crate::{float::Float, vector3complex::Vector3Complex};
use core::ops::{Add, Mul, Neg, Sub};
/// Fixed-size 3x3 counterpart of the existing 2x2 matrix.
#[derive(Clone, Copy, Debug)]
pub struct Matrix33Complex<X: Float> {
    pub v11: Complex<X>,
    pub v12: Complex<X>,
    pub v13: Complex<X>,
    pub v21: Complex<X>,
    pub v22: Complex<X>,
    pub v23: Complex<X>,
    pub v31: Complex<X>,
    pub v32: Complex<X>,
    pub v33: Complex<X>,
}

impl<X: Float + Neg<Output = X>> Matrix33Complex<X> {
    #[allow(clippy::too_many_arguments)]
    pub fn from_elements(
        v11: Complex<X>,
        v12: Complex<X>,
        v13: Complex<X>,
        v21: Complex<X>,
        v22: Complex<X>,
        v23: Complex<X>,
        v31: Complex<X>,
        v32: Complex<X>,
        v33: Complex<X>,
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

    pub fn from_rows(a: [[Complex<X>; 3]; 3]) -> Self {
        Self::from_elements(
            a[0][0], a[0][1], a[0][2], a[1][0], a[1][1], a[1][2], a[2][0], a[2][1], a[2][2],
        )
    }

    pub fn to_rows(&self) -> [[Complex<X>; 3]; 3] {
        [
            [self.v11, self.v12, self.v13],
            [self.v21, self.v22, self.v23],
            [self.v31, self.v32, self.v33],
        ]
    }

    pub fn new() -> Self {
        Self::from_rows([[Complex::zero(); 3]; 3])
    }

    pub fn identity() -> Self {
        Self::from_diag(Complex::one(), Complex::one(), Complex::one())
    }

    pub fn from_diag(a: Complex<X>, b: Complex<X>, c: Complex<X>) -> Self {
        Self::from_rows([
            [a, Complex::zero(), Complex::zero()],
            [Complex::zero(), b, Complex::zero()],
            [Complex::zero(), Complex::zero(), c],
        ])
    }

    pub fn transpose(&self) -> Self {
        let a = self.to_rows();
        Self::from_rows(core::array::from_fn(|i| core::array::from_fn(|j| a[j][i])))
    }

    pub fn adjoint(&self) -> Self {
        let a = self.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| a[j][i].conj())
        }))
    }

    pub fn det(&self) -> Complex<X> {
        let a = self.to_rows();
        a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0])
    }

    /// Non-iterative cubic/eigenspace SVD. Returns false if residual checks fail.
    pub fn svd(&self, u: &mut Self, s: &mut Self, vh: &mut Self) -> bool {
        let a = self.to_rows().map(|r| r.map(|z| z.as_f64()));
        let Some((l, d, r)) = crate::svd33analytic::svd(a) else {
            return false;
        };
        let d = d.map(X::from_f64);
        if d.iter().any(|x| !Into::<f64>::into(*x).is_finite()) {
            return false;
        }
        *u = Self::from_rows(l.map(|r| r.map(|z| Complex::from_f64(z))));
        *vh = Self::from_rows(r.map(|r| r.map(|z| Complex::from_f64(z))));
        *s = Self::from_diag(
            Complex::new(d[0], X::zero()),
            Complex::new(d[1], X::zero()),
            Complex::new(d[2], X::zero()),
        );
        true
    }

    /// Explicit alias for the analytical SVD.
    pub fn svd_analytic(&self, u: &mut Self, s: &mut Self, vh: &mut Self) -> bool {
        self.svd(u, s, vh)
    }
}

impl<X: Float + Neg<Output = X>> Default for Matrix33Complex<X> {
    fn default() -> Self {
        Self::new()
    }
}

impl<X: Float + Neg<Output = X>> Add for Matrix33Complex<X> {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        let a = self.to_rows();
        let b = r.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| a[i][j] + b[i][j])
        }))
    }
}

impl<X: Float + Neg<Output = X>> Sub for Matrix33Complex<X> {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        let a = self.to_rows();
        let b = r.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| a[i][j] - b[i][j])
        }))
    }
}

impl<X: Float + Neg<Output = X>> Mul for Matrix33Complex<X> {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        let a = self.to_rows();
        let b = r.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| (0..3).fold(Complex::zero(), |s, k| s + a[i][k] * b[k][j]))
        }))
    }
}

impl<X: Float + Neg<Output = X>> Mul<Vector3Complex<X>> for Matrix33Complex<X> {
    type Output = Vector3Complex<X>;
    fn mul(self, r: Vector3Complex<X>) -> Self::Output {
        let a = self.to_rows();
        let b = [r.element1, r.element2, r.element3];
        let f = |i: usize| (0..3).fold(Complex::zero(), |s, k| s + a[i][k] * b[k]);
        Vector3Complex::new(f(0), f(1), f(2))
    }
}
