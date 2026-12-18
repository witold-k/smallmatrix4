// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::float::Float;
use crate::vector2d::Vector2D;
use core::ops::{Add, AddAssign, Div, Mul, MulAssign, Neg, Sub, SubAssign};

/// `Matrix2D<X>`
#[derive(Clone, Copy, Debug)]
pub struct Matrix2D<X: Float> {
    pub v11: X,
    pub v12: X,
    pub v21: X,
    pub v22: X,
}

impl<X: Float + Neg<Output = X>> Matrix2D<X> {
    // Constructors

    pub fn new() -> Self {
        Self {
            v11: X::zero(),
            v12: X::zero(),
            v21: X::zero(),
            v22: X::zero(),
        }
    }

    pub fn identity() -> Self {
        Self {
            v11: X::one(),
            v12: X::zero(),
            v21: X::zero(),
            v22: X::one(),
        }
    }

    pub fn from_diag(e11: X, e22: X) -> Self {
        Self {
            v11: e11,
            v12: X::zero(),
            v21: X::zero(),
            v22: e22,
        }
    }

    pub fn from_elements(e11: X, e12: X, e21: X, e22: X) -> Self {
        Self {
            v11: e11,
            v12: e12,
            v21: e21,
            v22: e22,
        }
    }

    pub fn from_vectors(e1: Vector2D<X>, e2: Vector2D<X>) -> Self {
        Self {
            v11: e1.element1,
            v12: e2.element1,
            v21: e1.element2,
            v22: e2.element2,
        }
    }

    pub fn from_scaled(other: &Matrix2D<X>, scale: X) -> Self {
        Self {
            v11: other.v11 * scale,
            v12: other.v12 * scale,
            v21: other.v21 * scale,
            v22: other.v22 * scale,
        }
    }

    /// Rust equivalent of the iterator-based constructor:
    /// (a1, a2, size) → builds a rotation-like matrix from two arrays.
    pub fn from_arrays(a1: &[X], a2: &[X]) -> Self {
        assert_eq!(a1.len(), a2.len());
        let n = a1.len();
        if n == 0 {
            return Self::new();
        }

        // max over abs of both arrays
        let mut max_val = X::zero();
        for i in 0..n {
            let m1 = a1[i].abs();
            let m2 = a2[i].abs();
            max_val = max_val.max(m1.max(m2));
        }
        if max_val == X::zero() {
            // degenerate case: return identity
            return Self::from_diag(X::one(), X::one());
        }

        let inv_max = X::one() / max_val;

        // phi = sum( (a1_i * inv_max)^2 ) - sum( (a2_i * inv_max)^2 )
        // psi = sum( (a1_i * inv_max) * (a2_i * inv_max) )
        let mut sum1 = X::zero();
        let mut sum2 = X::zero();
        let mut psi = X::zero();

        for i in 0..n {
            let x = a1[i] * inv_max;
            let y = a2[i] * inv_max;
            sum1 = sum1 + x * x;
            sum2 = sum2 + y * y;
            psi = psi + x * y;
        }

        let phi = sum1 - sum2;
        let four = X::from_f64(4.0);
        let frac = psi / (psi * psi - four * phi * phi).sqrt();

        let half = X::from_f64(0.5);
        let cv = (half + frac * half).sqrt();
        let sv = (half - frac * half).sqrt();

        Self {
            v11: cv,
            v12: -sv,
            v21: sv,
            v22: cv,
        }
    }

    // Helpers

    #[inline]
    fn max4(a: X, b: X, c: X, d: X) -> X {
        a.max(b).max(c).max(d)
    }

    pub fn calc_v_core(v1: X, v2: X, v3: X, v4: X) -> X {
        let max = X::one() / Self::max4(v1.abs(), v2.abs(), v3.abs(), v4.abs());
        let v1m = v1 * max;
        let v2m = v2 * max;
        let phi = v1m * v1m - v2m * v2m;
        let psi = v1m * v2m;
        let four = X::from_f64(4.0);
        psi / (psi * psi - four * phi * phi).sqrt()
    }

    // Basic setters

    pub fn set_identity(&mut self) {
        self.v11 = X::one();
        self.v12 = X::zero();
        self.v21 = X::zero();
        self.v22 = X::one();
    }

    pub fn set(&mut self, e11: X, e12: X, e21: X, e22: X) {
        self.v11 = e11;
        self.v12 = e12;
        self.v21 = e21;
        self.v22 = e22;
    }

    pub fn sqr_elements(&mut self) {
        self.v11 = self.v11 * self.v11;
        self.v12 = self.v12 * self.v12;
        self.v21 = self.v21 * self.v21;
        self.v22 = self.v22 * self.v22;
    }

    // abs_max / abs_min over matrix entries

    pub fn abs_max(&self) -> X {
        self.v11
            .abs()
            .max(self.v12.abs())
            .max(self.v21.abs())
            .max(self.v22.abs())
    }

    pub fn abs_min(&self) -> X {
        self.v11
            .abs()
            .min(self.v12.abs())
            .min(self.v21.abs())
            .min(self.v22.abs())
    }

    // Determinant / inverse / transpose

    pub fn det(&self) -> X {
        self.v11 * self.v22 - self.v12 * self.v21
    }

    pub fn inverse_with_det(&self, inv_det: X) -> Self
    where
        <X as Neg>::Output: Mul<X>,
    {
        Self::from_elements(
            self.v22 * inv_det,
            -self.v12 * inv_det,
            -self.v21 * inv_det,
            self.v11 * inv_det,
        )
    }

    pub fn inverse(&self) -> Self
    where
        <X as Neg>::Output: Mul<X>,
    {
        let inv_det = X::one() / self.det();
        self.inverse_with_det(inv_det)
    }

    pub fn transpose(&self) -> Self {
        Self::from_elements(self.v11, self.v21, self.v12, self.v22)
    }

    pub fn t(&self) -> Self {
        self.transpose()
    }

    // Elementwise mul/div

    pub fn mul_elementwise(&self, other: &Matrix2D<X>) -> Self {
        Self::from_elements(
            self.v11 * other.v11,
            self.v12 * other.v12,
            self.v21 * other.v21,
            self.v22 * other.v22,
        )
    }

    pub fn div_elementwise(&self, other: &Matrix2D<X>) -> Self {
        Self::from_elements(
            self.v11 / other.v11,
            self.v12 / other.v12,
            self.v21 / other.v21,
            self.v22 / other.v22,
        )
    }

    // In-place mul on two arrays: (a1, a2) = (a1, a2) * *this

    pub fn mul_arrays(&self, a1: &mut [X], a2: &mut [X]) {
        assert_eq!(a1.len(), a2.len());
        for i in 0..a1.len() {
            let x = a1[i];
            let y = a2[i];
            let temp = x * self.v11 + y * self.v21;
            a2[i] = x * self.v12 + y * self.v22;
            a1[i] = temp;
        }
    }

    /// Computes a signed singular value decomposition using two proper rotations.
    ///
    /// The result satisfies A = R(cu, su) * diag(s1, s2) * R(cv, sv)^T,
    /// where R(c, s) = [[c, -s], [s, c]].
    /// The first diagonal value is nonnegative and s1 >= abs(s2).
    /// The second value may be negative for a negative determinant.
    /// For the zero matrix both rotations are identity.
    ///
    /// Inputs must be finite. Intermediate arithmetic uses f64 for both
    /// supported float types. Extremely small singular values may lose
    /// relative accuracy; unrepresentable singular values may overflow.
    pub fn svd_scalar(
        &self,
        cu: &mut X,
        su: &mut X,
        s1: &mut X,
        s2: &mut X,
        cv: &mut X,
        sv: &mut X,
    ) {
        let scale: f64 = self.abs_max().into();
        if scale == 0.0 {
            *cu = X::one();
            *su = X::zero();
            *cv = X::one();
            *sv = X::zero();
            *s1 = X::zero();
            *s2 = X::zero();
            return;
        }

        let a = Into::<f64>::into(self.v11) / scale;
        let b = Into::<f64>::into(self.v12) / scale;
        let c = Into::<f64>::into(self.v21) / scale;
        let d = Into::<f64>::into(self.v22) / scale;

        // Sum and difference of the left and right rotation angles.
        let alpha = (c - b).atan2(a + d);
        let beta = (c + b).atan2(a - d);
        let (sin_u, cos_u) = (0.5 * (alpha + beta)).sin_cos();
        let (sin_v, cos_v) = (0.5 * (beta - alpha)).sin_cos();

        let p = (a + d).hypot(c - b);
        let q = (a - d).hypot(c + b);
        let largest = 0.5 * (p + q);
        // det(A) / largest avoids subtracting nearly equal norms.
        let determinant = a.mul_add(d, -(b * c)) + (-b).mul_add(c, b * c);
        *cu = X::from_f64(cos_u);
        *su = X::from_f64(sin_u);
        *cv = X::from_f64(cos_v);
        *sv = X::from_f64(sin_v);
        *s1 = X::from_f64(largest * scale);
        *s2 = X::from_f64((determinant / largest) * scale);
    }

    /// Computes the conventional singular value decomposition A = U * S * VT.
    ///
    /// U and VT are orthogonal; S is diagonal with nonnegative singular
    /// values in descending order (up to floating-point rounding).
    /// Unlike svd_scalar, U may be a reflection for negative determinants.
    /// See svd_scalar for numerical limitations and input requirements.
    pub fn svd(&self, u: &mut Matrix2D<X>, s: &mut Matrix2D<X>, vt: &mut Matrix2D<X>)
    where
        <X as Neg>::Output: Mul<X>,
    {
        let mut cu = X::zero();
        let mut su = X::zero();
        let mut s1 = X::zero();
        let mut s2 = X::zero();
        let mut cv = X::zero();
        let mut sv = X::zero();

        self.svd_scalar(&mut cu, &mut su, &mut s1, &mut s2, &mut cv, &mut sv);
        *u = Self::rotate_matrix(cu, su);
        *s = Self::from_diag(s1, s2.abs());
        *vt = Self::rotate_matrix(cv, -sv);
        if s2 < X::zero() {
            u.v12 = -u.v12;
            u.v22 = -u.v22;
        }
    }

    /// Alternative real SVD using the complex interpretation f(z)=alpha*z+beta*conj(z).
    /// The phases are the same sum/difference angles as svd_scalar.
    /// This is an educational equivalent, not an independent numerical algorithm.
    pub fn svd_via_complex(&self, u: &mut Self, s: &mut Self, vt: &mut Self) {
        use crate::complex::Complex;
        let scale: f64 = self.abs_max().into();
        if scale == 0.0 {
            *u = Self::identity();
            *s = Self::new();
            *vt = Self::identity();
            return;
        }
        let a = Into::<f64>::into(self.v11) / scale;
        let b = Into::<f64>::into(self.v12) / scale;
        let c = Into::<f64>::into(self.v21) / scale;
        let d = Into::<f64>::into(self.v22) / scale;
        let alpha = Complex::new((a + d) * 0.5, (c - b) * 0.5);
        let beta = Complex::new((a - d) * 0.5, (c + b) * 0.5);
        let left = Complex::from_polar(1.0, 0.5 * (alpha.arg() + beta.arg()));
        let right = Complex::from_polar(1.0, 0.5 * (beta.arg() - alpha.arg()));
        let largest = alpha.abs() + beta.abs();
        // As in svd_scalar, avoid cancellation in the smaller singular value.
        let det = a.mul_add(d, -(b * c)) + (-b).mul_add(c, b * c);
        let small = det / largest;
        *u = Self::rotate_matrix(X::from_f64(left.re), X::from_f64(left.im));
        *vt = Self::rotate_matrix(X::from_f64(right.re), X::from_f64(-right.im));
        *s = Self::from_diag(
            X::from_f64(largest * scale),
            X::from_f64(small.abs() * scale),
        );
        if small < 0.0 {
            u.v12 = -u.v12;
            u.v22 = -u.v22;
        }
    }

    // Rotation matrix

    pub fn rotate_matrix(cos_value: X, sin_value: X) -> Self {
        Self::from_elements(cos_value, -sin_value, sin_value, cos_value)
    }
}

// Operators

impl<X: Float + Neg<Output = X>> Neg for Matrix2D<X> {
    type Output = Self;
    fn neg(self) -> Self::Output {
        Matrix2D::from_elements(-self.v11, -self.v12, -self.v21, -self.v22)
    }
}

impl<X: Float + Neg<Output = X>> Add for Matrix2D<X> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self::Output {
        Matrix2D::from_elements(
            self.v11 + rhs.v11,
            self.v12 + rhs.v12,
            self.v21 + rhs.v21,
            self.v22 + rhs.v22,
        )
    }
}

impl<X: Float + Neg<Output = X>> Sub for Matrix2D<X> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self::Output {
        Matrix2D::from_elements(
            self.v11 - rhs.v11,
            self.v12 - rhs.v12,
            self.v21 - rhs.v21,
            self.v22 - rhs.v22,
        )
    }
}

impl<X: Float + Neg<Output = X>> Mul for Matrix2D<X> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self::Output {
        Matrix2D::from_elements(
            self.v11 * rhs.v11 + self.v12 * rhs.v21,
            self.v11 * rhs.v12 + self.v12 * rhs.v22,
            self.v21 * rhs.v11 + self.v22 * rhs.v21,
            self.v21 * rhs.v12 + self.v22 * rhs.v22,
        )
    }
}

impl<X: Float + Neg<Output = X>> Mul<Vector2D<X>> for Matrix2D<X> {
    type Output = Vector2D<X>;
    fn mul(self, rhs: Vector2D<X>) -> Self::Output {
        Vector2D::new(
            self.v11 * rhs.element1 + self.v12 * rhs.element2,
            self.v21 * rhs.element1 + self.v22 * rhs.element2,
        )
    }
}

impl<X: Float + Neg<Output = X>> AddAssign for Matrix2D<X> {
    fn add_assign(&mut self, rhs: Self) {
        self.v11 = self.v11 + rhs.v11;
        self.v12 = self.v12 + rhs.v12;
        self.v21 = self.v21 + rhs.v21;
        self.v22 = self.v22 + rhs.v22;
    }
}

impl<X: Float + Neg<Output = X>> SubAssign for Matrix2D<X> {
    fn sub_assign(&mut self, rhs: Self) {
        self.v11 = self.v11 - rhs.v11;
        self.v12 = self.v12 - rhs.v12;
        self.v21 = self.v21 - rhs.v21;
        self.v22 = self.v22 - rhs.v22;
    }
}

impl<X: Float + Neg<Output = X>> MulAssign for Matrix2D<X> {
    fn mul_assign(&mut self, rhs: Self) {
        *self = *self * rhs;
    }
}

/// Elementwise division as an operator (mirroring your C++ `div` method)
impl<X: Float + Neg<Output = X>> Div for Matrix2D<X> {
    type Output = Matrix2D<X>;
    fn div(self, rhs: Self) -> Self::Output {
        self.div_elementwise(&rhs)
    }
}

impl<X: Float + Neg<Output = X>> Default for Matrix2D<X> {
    fn default() -> Self {
        Self::new()
    }
}
