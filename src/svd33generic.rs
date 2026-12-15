// SPDX-License-Identifier: Apache-2.0
//! Analytical 3x3 SVD over real, complex and quaternion scalars.
//! Isolate one Hermitian eigenvector, then solve its two-dimensional
//! orthogonal complement with a single analytical Gram rotation.
use crate::{float::Float, matrix33generic::Matrix33, scalar::SvdScalar};

type Vector<T> = [T; 3];

#[derive(Clone, Copy, Debug)]
pub struct Svd33<T: SvdScalar> {
    pub u: Matrix33<T>,
    pub singular_values: [T::Real; 3],
    pub vh: Matrix33<T>,
}

fn norm<T: SvdScalar>(x: T) -> f64 {
    x.norm().into()
}
fn length<T: SvdScalar>(v: Vector<T>) -> f64 {
    norm(v[0]).hypot(norm(v[1])).hypot(norm(v[2]))
}
fn dot<T: SvdScalar>(x: Vector<T>, y: Vector<T>) -> T {
    (0..3).fold(T::zero(), |sum, i| sum + x[i].adjoint() * y[i])
}
fn real<T: SvdScalar>(x: f64) -> T {
    T::from_real(T::Real::from_f64(x))
}
fn scale<T: SvdScalar>(x: T, s: f64) -> T {
    x.scale_real(T::Real::from_f64(s))
}
fn divide<T: SvdScalar>(x: T, s: f64) -> T {
    x.div_real(T::Real::from_f64(s))
}
fn normalize<T: SvdScalar>(v: Vector<T>) -> Option<Vector<T>> {
    let n = length(v);
    (n > 0.0 && n.is_finite()).then(|| v.map(|x| divide(x, n)))
}

// Right-module Gram-Schmidt: the projection coefficient belongs on the right.
fn project<T: SvdScalar>(mut x: Vector<T>, basis: &[Vector<T>]) -> Vector<T> {
    for &v in basis {
        let coefficient = dot(v, x);
        x = core::array::from_fn(|i| x[i] - v[i] * coefficient);
    }
    x
}
fn complete<T: SvdScalar>(basis: &[Vector<T>]) -> Option<Vector<T>> {
    let candidates = (0..3).map(|j| {
        project(Matrix33::<T>::identity().column(j), basis)
    });
    normalize(candidates.max_by(|a, b| length(*a).total_cmp(&length(*b)))?)
}

// Moore determinant of a Hermitian matrix with real diagonal.
fn moore_det<T: SvdScalar>(h: Matrix33<T>, diagonal: [f64; 3]) -> f64 {
    let [a, b, c] = diagonal;
    let x = h.rows[0][1];
    let y = h.rows[0][2];
    let z = h.rows[1][2];
    a * b * c - a * norm(z).powi(2) - b * norm(y).powi(2)
        - c * norm(x).powi(2) + 2.0 * Into::<f64>::into((x * z * y.adjoint()).real_part())
}

// Center and scale the Hermitian cubic before solving it trigonometrically.
fn eigenvalues<T: SvdScalar>(g: Matrix33<T>, diagonal: [f64; 3]) -> ([f64; 3], f64) {
    let mean = diagonal.iter().sum::<f64>() / 3.0;
    let centered = diagonal.map(|x| x - mean);
    let mut h = g;
    for (i, &d) in centered.iter().enumerate() {
        h.rows[i][i] = real(d);
    }
    let spread = (h.rows.iter().flatten().map(|&x| norm(x).powi(2)).sum::<f64>() / 6.0).sqrt();
    if spread == 0.0 {
        return ([mean; 3], spread);
    }
    let b = Matrix33::new(h.rows.map(|row| row.map(|x| divide(x, spread))));
    let angle = (moore_det(b, centered.map(|x| x / spread)) / 2.0)
        .clamp(-1.0, 1.0).acos() / 3.0;
    let largest = mean + 2.0 * spread * angle.cos();
    let smallest = mean + 2.0 * spread * (angle + 2.0 * core::f64::consts::PI / 3.0).cos();
    let mut roots = [largest, 3.0 * mean - largest - smallest, smallest];
    roots.sort_by(|a, b| b.total_cmp(a));
    (roots, spread)
}

// Use the eigenvalue separated by the larger gap. The projector numerator
// remains well conditioned even when the other two eigenvalues coincide.
// Its scalar denominator is unnecessary when normalizing a column.
fn isolated_vector<T: SvdScalar>(
    g: Matrix33<T>, roots: [f64; 3], spread: f64, eps: f64,
) -> Option<Vector<T>> {
    if spread <= 8.0 * eps * roots[0].abs() {
        return Some(Matrix33::<T>::identity().column(0));
    }
    let (j, k) = if roots[0] - roots[1] >= roots[1] - roots[2] {
        (1, 2)
    } else {
        (0, 1)
    };
    let shifted = |lambda| {
        let h = g - Matrix33::diagonal([real(lambda); 3]);
        Matrix33::new(h.rows.map(|row| row.map(|x| divide(x, spread))))
    };
    let numerator = shifted(roots[j]) * shifted(roots[k]);
    normalize((0..3).map(|i| numerator.column(i))
        .max_by(|a, b| length(*a).total_cmp(&length(*b)))?)
}

// Diagonalize the Gram matrix restricted to span(e,f).
fn rotate_complement<T: SvdScalar>(
    a: Matrix33<T>, e: Vector<T>, f: Vector<T>,
) -> [Vector<T>; 2] {
    let x = a.mul_vector(e);
    let y = a.mul_vector(f);
    let z = dot(x, y);
    let r = norm(z);
    let p = length(x).powi(2);
    let q = length(y).powi(2);
    let theta = if r == 0.0 && p == q { 0.0 } else { 0.5 * (2.0 * r).atan2(p - q) };
    let (s, c) = theta.sin_cos();
    let phase = if r == 0.0 { T::one() } else { divide(z.adjoint(), r) };
    [
        core::array::from_fn(|i| scale(e[i], c) + scale(f[i] * phase, s)),
        core::array::from_fn(|i| scale(f[i], c) - scale(e[i] * phase.adjoint(), s)),
    ]
}

fn small<T: SvdScalar>(a: Matrix33<T>, tolerance: f64) -> bool {
    a.rows.iter().flatten().all(|&x| norm(x) <= tolerance)
}

impl<T: SvdScalar> Matrix33<T> {
    /// Returns A = U diag(s) VH, with descending nonnegative real values.
    /// Uses a cubic and one plane rotation, without iterative convergence.
    /// Returns None for nonfinite values or failed numerical verification.
    /// Singular values below a relative precision threshold are truncated.
    pub fn svd(self) -> Option<Svd33<T>> {
        let mut magnitude = 0.0_f64;
        for &x in self.rows.iter().flatten() {
            let n = norm(x);
            if !n.is_finite() {
                return None;
            }
            magnitude = magnitude.max(n);
        }
        if magnitude == 0.0 {
            return Some(Svd33 {
                u: Self::identity(), singular_values: [T::Real::zero(); 3], vh: Self::identity(),
            });
        }
        let eps = if T::Real::from_f64(1.0 + f32::EPSILON as f64 / 2.0) == T::Real::one() {
            f32::EPSILON as f64
        } else {
            f64::EPSILON
        };
        let a = Self::new(self.rows.map(|row| row.map(|x| divide(x, magnitude))));
        let g = a.adjoint() * a;
        let diagonal = core::array::from_fn(|i| length(a.column(i)).powi(2));
        let (roots, spread) = eigenvalues(g, diagonal);
        let v0 = isolated_vector(g, roots, spread, eps)?;
        let e = complete(&[v0])?;
        let f = complete(&[v0, e])?;
        let [v1, v2] = rotate_complement(a, e, f);
        let mut pairs = [v0, v1, v2].map(|v| (v, a.mul_vector(v)));
        pairs.sort_by(|a, b| length(b.1).total_cmp(&length(a.1)));

        let mut left = [[T::zero(); 3]; 3];
        let mut values = [0.0; 3];
        let cutoff = 32.0 * eps * length(pairs[0].1);
        for (i, &(_, w)) in pairs.iter().enumerate() {
            let n = length(w);
            if n > cutoff {
                left[i] = normalize(project(w.map(|x| divide(x, n)), &left[..i]))?;
                values[i] = n;
            } else {
                left[i] = complete(&left[..i])?;
            }
        }
        let u = Self::from_columns(left);
        let vh = Self::from_columns(pairs.map(|pair| pair.0)).adjoint();
        let singular_values = values.map(|s| T::Real::from_f64(s * magnitude));
        if !singular_values.iter().all(|s| Into::<f64>::into(*s).is_finite()) {
            return None;
        }
        let d = Self::diagonal(singular_values.map(|s| real(Into::<f64>::into(s) / magnitude)));
        let identity = Self::identity();
        let tolerance = 512.0 * eps;
        for error in [
            u * d * vh - a,
            u.adjoint() * u - identity,
            u * u.adjoint() - identity,
            vh.adjoint() * vh - identity,
            vh * vh.adjoint() - identity,
        ] {
            if !small(error, tolerance) {
                return None;
            }
        }
        Some(Svd33 { u, singular_values, vh })
    }
}
