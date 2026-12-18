// SPDX-License-Identifier: Apache-2.0
#![doc = include_str!("../docs/block-sign-de.md")]
use crate::{matrix22generic::Matrix22, scalar::Ring};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SignError {
    NonFinite,
    NotSymmetric,
    UnsupportedStructure,
    UnresolvedZero,
    InvalidParameters,
}

/// Nested 2x2 matrices with real leaves. No commutation of blocks required.
trait Tree: Ring + PartialEq {
    fn transpose(self) -> Self;
    fn scaled(self, factor: f64) -> Self;
    fn largest(self) -> Result<f64, SignError>;
    fn split_sign(self) -> Result<Self, SignError>;
}

/// Analytical sign of nested real 2x2 matrices with exchange symmetry.
pub trait BlockSign: Sized {
    fn block_sign(self) -> Result<Self, SignError>;
}
impl<T: Tree> BlockSign for T {
    /// Analytical sign. Above size two, each transformed node must be
    /// `[[A,B],[B,A]]`. A small eigenvalue at the input scale is rejected.
    fn block_sign(self) -> Result<Self, SignError> {
        let scale = self.largest()?;
        if self != self.transpose() {
            return Err(SignError::NotSymmetric);
        }
        if scale == 0.0 {
            return Err(SignError::UnresolvedZero);
        }
        // Two stages also allow subnormal inputs.
        let s = scale.max(f64::MIN_POSITIVE);
        self.scaled(1.0 / s).scaled(s / scale).split_sign()
    }
}

impl Tree for Matrix22<f64> {
    fn transpose(self) -> Self {
        self.adjoint()
    }
    fn scaled(self, f: f64) -> Self {
        Self::new(self.v11 * f, self.v12 * f, self.v21 * f, self.v22 * f)
    }
    fn largest(self) -> Result<f64, SignError> {
        maximum([self.v11, self.v12, self.v21, self.v22])
    }
    fn split_sign(self) -> Result<Self, SignError> {
        let (a, b, d) = (self.v11, self.v12, self.v22);
        let center = (a + d) * 0.5;
        let x = (a - d) * 0.5;
        let radius = x.hypot(b);
        if (center.abs() - radius).abs() <= 64.0 * f64::EPSILON * (center.abs() + radius).max(1.0) {
            return Err(SignError::UnresolvedZero);
        }
        if center.abs() > radius {
            return Ok(Self::identity().scaled(center.signum()));
        }
        Ok(Self::new(x, b, b, -x).scaled(1.0 / radius))
    }
}

impl<T: Ring> Tree for Matrix22<Matrix22<T>>
where
    Matrix22<T>: Tree,
{
    fn transpose(self) -> Self {
        Self::new(
            self.v11.transpose(),
            self.v21.transpose(),
            self.v12.transpose(),
            self.v22.transpose(),
        )
    }
    fn scaled(self, f: f64) -> Self {
        Self::new(
            self.v11.scaled(f),
            self.v12.scaled(f),
            self.v21.scaled(f),
            self.v22.scaled(f),
        )
    }
    fn largest(self) -> Result<f64, SignError> {
        maximum([
            self.v11.largest()?,
            self.v12.largest()?,
            self.v21.largest()?,
            self.v22.largest()?,
        ])
    }
    fn split_sign(self) -> Result<Self, SignError> {
        if self.v11 != self.v22 || self.v12 != self.v21 {
            return Err(SignError::UnsupportedStructure);
        }
        let plus = (self.v11 + self.v12).split_sign()?;
        let minus = (self.v11 - self.v12).split_sign()?;
        let a = (plus + minus).scaled(0.5);
        let b = (plus - minus).scaled(0.5);
        Ok(Self::new(a, b, b, a))
    }
}

fn maximum(values: [f64; 4]) -> Result<f64, SignError> {
    if !values.iter().all(|v| v.is_finite()) {
        return Err(SignError::NonFinite);
    }
    Ok(values.into_iter().map(f64::abs).fold(0., f64::max))
}

// Jacobi sc at fractions of the complete quarter period, by descending
// Landen transformation. The complementary modulus is delta. Symmetry
// avoids evaluating tan close to pi/2. Eight fixed scalar levels suffice
// for the supported interval of gap ratios.
fn coefficients(delta: f64, m: usize) -> Vec<(f64, f64)> {
    let (mut a, mut b) = (1., delta);
    let mut ratios = [0.; 8];
    for r in &mut ratios {
        *r = (a - b) / (a + b);
        (a, b) = ((a + b) * 0.5, (a * b).sqrt());
    }
    let mut c = vec![0.; 2 * m];
    c[m] = delta;
    for j in 1..m {
        let mut phi = 64. * std::f64::consts::PI * j as f64 / m as f64;
        for r in ratios.iter().rev() {
            phi = 0.5 * (phi + (r * phi.sin()).asin());
        }
        c[j] = (delta * phi.tan()).powi(2);
        c[2 * m - j] = delta * delta / c[j];
    }
    // Partial fractions. Pair nearby numerator and denominator factors.
    let mut terms = Vec::with_capacity(m);
    let mut norm = 0.;
    for i in (1..2 * m).step_by(2) {
        let mut weight = 1.;
        for j in (2..2 * m).step_by(2) {
            let k = if j < i { j - 1 } else { j + 1 };
            weight *= (c[j] - c[i]) / (c[k] - c[i]);
        }
        norm += weight / (1. + c[i]);
        terms.push((c[i].sqrt(), weight));
    }
    for (_, w) in &mut terms {
        *w /= norm;
    }
    terms
}

// Solve R X = B as two triangular subproblems and an off-diagonal update.
fn backsolve<const N: usize>(r: &[[f64; N]], b: &mut [[f64; N]], start: usize) {
    if b.len() == 1 {
        for x in &mut b[0] {
            *x /= r[start][start];
        }
        return;
    }
    let (top, bottom) = b.split_at_mut(b.len() / 2);
    let mid = start + top.len();
    backsolve(r, bottom, mid);
    for (row, rr) in top.iter_mut().zip(&r[start..]) {
        for (sol, &coef) in bottom.iter().zip(&rr[mid..]) {
            for (x, y) in row.iter_mut().zip(sol) {
                *x -= coef * y;
            }
        }
    }
    backsolve(r, top, start);
}

// QR of [A; t I] with right hand side [I; 0]. Apply rotations to both
// arrays. This evaluates A (A^2 + t^2 I)^-1 without forming A^2.
fn shifted<const N: usize>(a: &[[f64; N]; N], t: f64) -> Vec<[f64; N]> {
    let mut r = vec![[0.; N]; 2 * N];
    let mut b = vec![[0.; N]; 2 * N];
    r[..N].copy_from_slice(a);
    for k in 0..N {
        r[N + k][k] = t;
        b[k][k] = 1.;
    }
    for k in 0..N {
        let (head, tail) = r.split_at_mut(k + 1);
        let (bh, bt) = b.split_at_mut(k + 1);
        for (row, rhs) in tail.iter_mut().zip(bt) {
            if row[k] == 0. {
                continue;
            }
            let h = head[k][k].hypot(row[k]);
            let (c, s) = (head[k][k] / h, row[k] / h);
            for (x, y) in head[k][k..]
                .iter_mut()
                .zip(&mut row[k..])
                .chain(bh[k].iter_mut().zip(rhs))
            {
                (*x, *y) = (c * *x + s * *y, c * *y - s * *x);
            }
        }
    }
    b.truncate(N);
    backsolve(&r, &mut b, 0);
    b
}

/// Fixed-order rational approximation for real symmetric matrices.
/// Caller guarantees 0 < lower <= |lambda| <= upper for every eigenvalue.
/// Requires lower/upper >= 1e-4 and 1..=32 terms. No convergence loop.
/// A successful return does not certify the supplied bounds or accuracy.
pub fn rational_sign<const N: usize>(
    a: &[[f64; N]; N],
    lower: f64,
    upper: f64,
    terms: usize,
) -> Result<[[f64; N]; N], SignError> {
    let delta = lower / upper;
    if N == 0
        || !upper.is_finite()
        || upper <= 0.
        || !(1e-4..=1.).contains(&delta)
        || !(1..=32).contains(&terms)
    {
        return Err(SignError::InvalidParameters);
    }
    if !a.iter().flatten().all(|v| v.is_finite()) {
        return Err(SignError::NonFinite);
    }
    for (i, row) in a.iter().enumerate() {
        for (j, &x) in row.iter().enumerate() {
            if x != a[j][i] {
                return Err(SignError::NotSymmetric);
            }
            if x.abs() > upper {
                return Err(SignError::InvalidParameters);
            }
        }
    }
    let unit = a.map(|row| row.map(|x| x / upper));
    let mut out = [[0.; N]; N];
    for (t, w) in coefficients(delta, terms) {
        for (row, sol) in out.iter_mut().zip(shifted(&unit, t)) {
            for (x, y) in row.iter_mut().zip(sol) {
                *x += w * y;
            }
        }
    }
    if !out.iter().flatten().all(|v| v.is_finite()) {
        return Err(SignError::NonFinite);
    }
    Ok(core::array::from_fn(|i| {
        core::array::from_fn(|j| 0.5 * (out[i][j] + out[j][i]))
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn poles_are_positive_ordered_and_normalized() {
        for n in 1..=32 {
            for gap in [0.0001, 0.01, 0.5, 1.] {
                let p = coefficients(gap, n);
                assert_eq!(p.len(), n);
                assert!(p.iter().all(|&(t, w)| t > 0. && w > 0.));
                assert!(p.windows(2).all(|a| a[0].0 < a[1].0));
                let at_one = p.iter().map(|(t, w)| w / (1. + t * t)).sum::<f64>();
                assert!((at_one - 1.).abs() < 3e-15);
            }
        }
    }

    #[test]
    fn recursive_triangular_solve() {
        let r = [[2., -3., 1.], [0., 1., 4.], [0., 0., -2.]];
        let mut b = r;
        backsolve(&r, &mut b, 0);
        assert_eq!(b, [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]);
    }

    #[test]
    fn shifted_qr_handles_zero_pivot() {
        let y = shifted(&[[0., 2.], [2., 0.]], 1.);
        assert!(y[0][0].abs() < 1e-15 && y[1][1].abs() < 1e-15);
        assert!((y[0][1] - 0.4).abs() < 1e-15 && (y[1][0] - 0.4).abs() < 1e-15);
    }

    #[test]
    fn sign_two_nonzero_trace() {
        let a = Matrix22::new(4., 3., 3., -4.);
        let y = (a + Matrix22::identity()).block_sign().unwrap();
        assert!((y.v11 - 0.8).abs() < 1e-15 && (y.v12 - 0.6).abs() < 1e-15);
        assert_eq!(y.v21, y.v12);
        assert_eq!(y.v22, -y.v11);
        assert_eq!(
            Matrix22::diagonal(1., 1e-16).block_sign(),
            Err(SignError::UnresolvedZero)
        );
    }

    #[test]
    fn invalid_order_or_interval() {
        for (lo, hi, n) in [
            (0.01, 1., 33),
            (1e-6, 1., 32),
            (2., 1., 1),
            (1., f64::INFINITY, 4),
            (1., f64::NAN, 1),
        ] {
            assert_eq!(
                rational_sign(&[[1.]], lo, hi, n),
                Err(SignError::InvalidParameters)
            );
        }
    }
}
