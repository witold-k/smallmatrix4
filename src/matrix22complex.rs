// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::{complex::Complex, float::Float, vector2complex::Vector2Complex};
use core::ops::{Add, Mul, Neg, Sub};

/// Complex counterpart of Matrix2D, using the same row-major field names.
#[derive(Clone, Copy, Debug)]
pub struct Matrix22Complex<X: Float> {
    pub v11: Complex<X>,
    pub v12: Complex<X>,
    pub v21: Complex<X>,
    pub v22: Complex<X>,
}

impl<X: Float + Neg<Output = X>> Matrix22Complex<X> {
    pub fn new() -> Self {
        Self::from_diag(Complex::zero(), Complex::zero())
    }
    pub fn identity() -> Self {
        Self::from_diag(Complex::one(), Complex::one())
    }
    pub fn from_elements(
        v11: Complex<X>,
        v12: Complex<X>,
        v21: Complex<X>,
        v22: Complex<X>,
    ) -> Self {
        Self { v11, v12, v21, v22 }
    }
    pub fn from_diag(a: Complex<X>, d: Complex<X>) -> Self {
        Self::from_elements(a, Complex::zero(), Complex::zero(), d)
    }
    pub fn transpose(&self) -> Self {
        Self::from_elements(self.v11, self.v21, self.v12, self.v22)
    }
    /// Unlike the real transpose, the adjoint also conjugates each entry.
    pub fn adjoint(&self) -> Self {
        Self::from_elements(
            self.v11.conj(),
            self.v21.conj(),
            self.v12.conj(),
            self.v22.conj(),
        )
    }
    pub fn det(&self) -> Complex<X> {
        self.v11 * self.v22 - self.v12 * self.v21
    }
    pub fn is_unitary(&self, tolerance: X) -> bool {
        let m = self.adjoint() * *self;
        (m.v11 - Complex::one()).abs() <= tolerance
            && (m.v22 - Complex::one()).abs() <= tolerance
            && m.v12.abs() <= tolerance
            && m.v21.abs() <= tolerance
    }
    pub fn is_hermitian(&self, tolerance: X) -> bool {
        self.v11.im.abs() <= tolerance
            && self.v22.im.abs() <= tolerance
            && (self.v12 - self.v21.conj()).abs() <= tolerance
    }
    fn from_f64(m: Matrix22Complex<f64>) -> Self {
        Self::from_elements(
            Complex::from_f64(m.v11),
            Complex::from_f64(m.v12),
            Complex::from_f64(m.v21),
            Complex::from_f64(m.v22),
        )
    }

    /// A = U * S * VH. Same output-parameter convention as Matrix2D::svd.
    /// S has real, nonnegative, descending diagonal entries; U and VH are unitary.
    /// Unlike the real signed scalar SVD, arbitrary complex phases must be
    /// absorbed into the unitary factors, not just a sign.
    /// Finite inputs only. As in the real implementation, f64 intermediates
    /// and scaling limit overflow; extreme dynamic ranges can lose accuracy.
    pub fn svd(&self, u: &mut Self, s: &mut Self, vh: &mut Self) {
        let a = self.v11.as_f64();
        let b = self.v12.as_f64();
        let c = self.v21.as_f64();
        let d = self.v22.as_f64();
        // Scale by components rather than complex magnitudes to avoid overflow.
        let scale = [a, b, c, d]
            .iter()
            .fold(0.0_f64, |m, z| m.max(z.re.abs()).max(z.im.abs()));
        if scale == 0.0 {
            *u = Self::identity();
            *s = Self::new();
            *vh = Self::identity();
            return;
        }
        let (a, b, c, d) = (
            a.div_real(scale),
            b.div_real(scale),
            c.div_real(scale),
            d.div_real(scale),
        );
        // Real SVD uses two real rotation angles. Here A^H A is Hermitian:
        // remove the off-diagonal phase, then use a real Jacobi rotation.
        let p = a.abs().powi(2) + c.abs().powi(2);
        let q = b.abs().powi(2) + d.abs().powi(2);
        let z = a.conj() * b + c.conj() * d;
        let r = z.abs();
        let phase = if r == 0.0 {
            Complex::one()
        } else {
            z.conj().div_real(r)
        };
        let theta = if r == 0.0 && p == q {
            0.0
        } else {
            0.5 * (2.0 * r).atan2(p - q)
        };
        let (sn, cs) = theta.sin_cos();
        let v1 = Complex::new(cs, 0.0);
        let v2 = phase.scale(sn);
        let v = Matrix22Complex::from_elements(v1, -v2.conj(), v2, v1.conj());
        // Obtain the dominant left vector directly from A*v, avoiding
        // subtraction of nearly equal Gram eigenvalues.
        let x = a * v1 + b * v2;
        let y = c * v1 + d * v2;
        let largest = x.abs().hypot(y.abs());
        let x = x.div_real(largest);
        let y = y.div_real(largest);
        // Complete an orthonormal basis. det(V)=1, so the phase of det(A)
        // determines the second column of U, just as its sign does for real SVD.
        let det = a * d - b * c;
        let mag = det.abs();
        let phase = if mag == 0.0 {
            Complex::one()
        } else {
            det.div_real(mag)
        };
        let left = Matrix22Complex::from_elements(x, -y.conj() * phase, y, x.conj() * phase);
        *u = Self::from_f64(left);
        *vh = Self::from_f64(v.adjoint());
        *s = Self::from_diag(
            Complex::new(X::from_f64(largest * scale), X::zero()),
            Complex::new(X::from_f64((mag / largest) * scale), X::zero()),
        );
    }
}
impl<X: Float + Neg<Output = X>> Default for Matrix22Complex<X> {
    fn default() -> Self {
        Self::new()
    }
}
impl<X: Float + Neg<Output = X>> Add for Matrix22Complex<X> {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        Self::from_elements(
            self.v11 + r.v11,
            self.v12 + r.v12,
            self.v21 + r.v21,
            self.v22 + r.v22,
        )
    }
}
impl<X: Float + Neg<Output = X>> Sub for Matrix22Complex<X> {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        Self::from_elements(
            self.v11 - r.v11,
            self.v12 - r.v12,
            self.v21 - r.v21,
            self.v22 - r.v22,
        )
    }
}
impl<X: Float + Neg<Output = X>> Mul for Matrix22Complex<X> {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        Self::from_elements(
            self.v11 * r.v11 + self.v12 * r.v21,
            self.v11 * r.v12 + self.v12 * r.v22,
            self.v21 * r.v11 + self.v22 * r.v21,
            self.v21 * r.v12 + self.v22 * r.v22,
        )
    }
}
impl<X: Float + Neg<Output = X>> Mul<Vector2Complex<X>> for Matrix22Complex<X> {
    type Output = Vector2Complex<X>;
    fn mul(self, r: Vector2Complex<X>) -> Self::Output {
        Vector2Complex::new(
            self.v11 * r.element1 + self.v12 * r.element2,
            self.v21 * r.element1 + self.v22 * r.element2,
        )
    }
}
