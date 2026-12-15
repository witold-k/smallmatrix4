// SPDX-License-Identifier: Apache-2.0
//! Analytical 2x2 SVD over scalars with central squared norm.
use crate::{float::Float, matrix22generic::Matrix22, scalar::SvdScalar};

#[derive(Clone, Copy, Debug)]
pub struct Svd22<T: SvdScalar> {
    pub u: Matrix22<T>,
    pub singular_values: [T::Real; 2],
    pub vh: Matrix22<T>,
}
fn n<T: SvdScalar>(x: T) -> f64 {
    x.norm().into()
}
fn length<T: SvdScalar>(x: [T; 2]) -> f64 {
    n(x[0]).hypot(n(x[1]))
}
fn dot<T: SvdScalar>(x: [T; 2], y: [T; 2]) -> T {
    x[0].adjoint() * y[0] + x[1].adjoint() * y[1]
}
fn divide<T: SvdScalar>(x: T, s: f64) -> T {
    x.div_real(T::Real::from_f64(s))
}
fn scale<T: SvdScalar>(x: T, s: f64) -> T {
    x.scale_real(T::Real::from_f64(s))
}
fn normalize<T: SvdScalar>(x: [T; 2], s: f64) -> [T; 2] {
    [divide(x[0], s), divide(x[1], s)]
}
fn columns<T: SvdScalar>(x: [T; 2], y: [T; 2]) -> Matrix22<T> {
    Matrix22::new(x[0], y[0], x[1], y[1])
}
fn max_norm<T: SvdScalar>(a: Matrix22<T>) -> f64 {
    [a.v11, a.v12, a.v21, a.v22]
        .into_iter()
        .map(n)
        .fold(0.0, f64::max)
}
fn finite<T: SvdScalar>(a: Matrix22<T>) -> bool {
    [a.v11, a.v12, a.v21, a.v22]
        .into_iter()
        .all(|x| n(x).is_finite())
}
impl<T: SvdScalar> Matrix22<T> {
    /// Returns A = U diag(s) VH, with descending nonnegative real s.
    /// One analytical Gram rotation; no determinant or commutative products.
    /// Returns None for nonfinite input/output or failed residual checks.
    /// Values below a precision-dependent relative threshold are truncated.
    pub fn svd(self) -> Option<Svd22<T>> {
        if !finite(self) {
            return None;
        }
        let m = max_norm(self);
        if m == 0.0 {
            return Some(Svd22 {
                u: Self::identity(),
                singular_values: [T::Real::zero(); 2],
                vh: Self::identity(),
            });
        }
        let a = Self::new(
            divide(self.v11, m),
            divide(self.v12, m),
            divide(self.v21, m),
            divide(self.v22, m),
        );
        let x = [a.v11, a.v21];
        let y = [a.v12, a.v22];
        let p = length(x).powi(2);
        let q = length(y).powi(2);
        let z = dot(x, y);
        let r = n(z);
        let (s, c, phase) = if r == 0.0 {
            if p >= q {
                (0.0, 1.0, T::one())
            } else {
                (1.0, 0.0, T::one())
            }
        } else {
            let (s, c) = (0.5 * (2.0 * r).atan2(p - q)).sin_cos();
            (s, c, divide(z.adjoint(), r))
        };
        let v = Self::new(
            T::from_real(T::Real::from_f64(c)),
            T::from_real(T::Real::from_f64(-s)),
            scale(phase, s),
            scale(phase, c),
        );
        let b = a * v;
        let x = [b.v11, b.v21];
        let y = [b.v12, b.v22];
        let s1 = length(x);
        if !s1.is_finite() || s1 == 0.0 {
            return None;
        }
        let u1 = normalize(x, s1);
        // Right-module projection: order is essential.
        let e = if n(u1[0]) <= n(u1[1]) {
            [T::one(), T::zero()]
        } else {
            [T::zero(), T::one()]
        };
        let d = dot(u1, e);
        let w = [e[0] - u1[0] * d, e[1] - u1[1] * d];
        let w = normalize(w, length(w));
        let k = dot(w, y);
        let s2 = n(k);
        // Infer arithmetic precision without requiring a new Float method.
        let eps = if Into::<f64>::into(T::Real::from_f64(1.0 + f32::EPSILON as f64 / 2.0)) == 1.0 {
            f32::EPSILON as f64
        } else {
            f64::EPSILON
        };
        let (u2, s2) = if s2 <= 32.0 * eps * s1 {
            (w, 0.0)
        } else {
            let phase = divide(k, s2);
            ([w[0] * phase, w[1] * phase], s2)
        };
        let mut u = columns(u1, u2);
        let mut vh = v.adjoint();
        let mut values = [s1, s2];
        if s2 > s1 {
            let swap = Self::new(T::zero(), T::one(), T::one(), T::zero());
            u = u * swap;
            vh = swap * vh;
            values.swap(0, 1);
        }
        let diag = Self::diagonal(
            T::from_real(T::Real::from_f64(values[0])),
            T::from_real(T::Real::from_f64(values[1])),
        );
        let tol = 256.0 * eps;
        for error in [
            u * diag * vh - a,
            u.adjoint() * u - Self::identity(),
            u * u.adjoint() - Self::identity(),
            vh * vh.adjoint() - Self::identity(),
            vh.adjoint() * vh - Self::identity(),
        ] {
            if !finite(error) || max_norm(error) > tol {
                return None;
            }
        }
        let singular_values = values.map(|s| T::Real::from_f64(s * m));
        if singular_values
            .iter()
            .any(|s| !Into::<f64>::into(*s).is_finite())
        {
            return None;
        }
        Some(Svd22 {
            u,
            singular_values,
            vh,
        })
    }
}
