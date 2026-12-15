// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::complex::Complex;
pub(crate) type Mat = [[Complex<f64>; 3]; 3];
type C = Complex<f64>;
type Vec3 = [C; 3];
fn dot(a: Vec3, b: Vec3) -> C {
    (0..3).fold(C::zero(), |s, i| s + a[i].conj() * b[i])
}

fn norm(a: Vec3) -> f64 {
    a[0].abs().hypot(a[1].abs()).hypot(a[2].abs())
}

fn cross(a: Vec3, b: Vec3) -> Vec3 {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn col(a: &Mat, j: usize) -> Vec3 {
    [a[0][j], a[1][j], a[2][j]]
}

fn eye() -> Mat {
    core::array::from_fn(|i| core::array::from_fn(|j| if i == j { C::one() } else { C::zero() }))
}

fn det(a: Mat) -> C {
    let x = cross(a[1], a[2]);
    (0..3).fold(C::zero(), |s, i| s + a[0][i] * x[i])
}

fn project(mut x: Vec3, b: &[Vec3]) -> Vec3 {
    for v in b {
        let d = dot(*v, x);
        for i in 0..3 {
            x[i] = x[i] - v[i] * d;
        }
    }
    x
}

fn complete(b: &[Vec3]) -> Vec3 {
    let mut best = [C::zero(); 3];
    for i in 0..3 {
        let mut x = [C::zero(); 3];
        x[i] = C::one();
        let x = project(x, b);
        if norm(x) > norm(best) {
            best = x;
        }
    }
    best.map(|z| z.div_real(norm(best)))
}

/// Closed-form Hermitian cubic, followed by direct eigenspace construction.
/// No convergence loop or Jacobi fallback. Fixed-size loops only.
pub(crate) fn svd(mut a: Mat) -> Option<(Mat, [f64; 3], Mat)> {
    let mut scale = 0.0_f64;
    for z in a.iter().flatten() {
        if !z.re.is_finite() || !z.im.is_finite() {
            return None;
        }
        scale = scale.max(z.re.abs()).max(z.im.abs());
    }
    if scale == 0.0 {
        return Some((eye(), [0.0; 3], eye()));
    }
    for z in a.iter_mut().flatten() {
        *z = z.div_real(scale);
    }
    let g: Mat = core::array::from_fn(|i| core::array::from_fn(|j| dot(col(&a, i), col(&a, j))));
    let mean = (g[0][0].re + g[1][1].re + g[2][2].re) / 3.0;
    let h: Mat = core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            if i == j {
                g[i][j] - C::new(mean, 0.0)
            } else {
                g[i][j]
            }
        })
    });
    let p = (h.iter().flatten().map(|z| z.abs().powi(2)).sum::<f64>() / 6.0).sqrt();
    let mut lambda = [mean; 3];
    if p > 0.0 {
        let b = h.map(|r| r.map(|z| z.div_real(p)));
        let angle = (0.5 * det(b).re).clamp(-1.0, 1.0).acos() / 3.0;
        lambda[0] = mean + 2.0 * p * angle.cos();
        lambda[2] = mean + 2.0 * p * (angle + 2.0 * core::f64::consts::PI / 3.0).cos();
        lambda[1] = 3.0 * mean - lambda[0] - lambda[2];
        lambda.sort_by(|a, b| b.total_cmp(a));
    }
    // Cubic roots close to a double root can split by O(sqrt(epsilon)).
    // Build the isolated eigenvector first, then diagonalize the remaining
    // two-dimensional restriction analytically. This avoids arbitrary
    // eigenvectors from nearly singular cross products at repeated roots.
    let isolated = if lambda[0] - lambda[1] >= lambda[1] - lambda[2] {
        0
    } else {
        2
    };
    let mut v0 = [C::zero(); 3];
    let shifted: Mat = core::array::from_fn(|i| {
        core::array::from_fn(|j| {
            if i == j {
                g[i][j] - C::new(lambda[isolated], 0.0)
            } else {
                g[i][j]
            }
        })
    });
    for (i, j) in [(0, 1), (0, 2), (1, 2)] {
        let x = cross(shifted[i], shifted[j]);
        if norm(x) > norm(v0) {
            v0 = x;
        }
    }
    let n = norm(v0);
    if n <= 32.0 * f64::EPSILON * p.max(mean).powi(2) {
        v0 = [C::one(), C::zero(), C::zero()];
    } else {
        v0 = v0.map(|z| z.div_real(n));
    }
    let e = complete(&[v0]);
    let f = complete(&[v0, e]);
    let apply = |x: Vec3| -> Vec3 {
        core::array::from_fn(|i| (0..3).fold(C::zero(), |s, j| s + a[i][j] * x[j]))
    };
    let x = apply(e);
    let y = apply(f);
    let z = dot(x, y);
    let r = z.abs();
    let theta = if r == 0.0 && dot(x, x).re == dot(y, y).re {
        0.0
    } else {
        0.5 * (2.0 * r).atan2(dot(x, x).re - dot(y, y).re)
    };
    let (sn, cs) = theta.sin_cos();
    let phase = if r == 0.0 {
        C::one()
    } else {
        z.conj().div_real(r)
    };
    let v1 = core::array::from_fn(|i| e[i].scale(cs) + f[i] * phase.scale(sn));
    let v2 = core::array::from_fn(|i| f[i].scale(cs) - e[i] * phase.conj().scale(sn));
    let mut pairs = [(v0, apply(v0)), (v1, apply(v1)), (v2, apply(v2))];
    pairs.sort_by(|a, b| norm(b.1).total_cmp(&norm(a.1)));
    let mut u = [[C::zero(); 3]; 3];
    let mut vh = u;
    let mut s = [0.0; 3];
    let tol = 32.0 * f64::EPSILON;
    for j in 0..3 {
        let (v, w) = pairs[j];
        let n = norm(w);
        vh[j] = v.map(|z| z.conj());
        let w = if n > tol {
            project(w.map(|z| z.div_real(n)), &u[..j])
        } else {
            complete(&u[..j])
        };
        let wn = norm(w);
        if wn == 0.0 {
            return None;
        }
        u[j] = w.map(|z| z.div_real(wn));
        s[j] = if n > tol { n * scale } else { 0.0 };
        if !s[j].is_finite() {
            return None;
        }
    }
    // Reject inaccurate decompositions rather than silently switching algorithms.
    for i in 0..3 {
        for j in 0..3 {
            let reconstructed =
                (0..3).fold(C::zero(), |z, k| z + u[k][i] * vh[k][j].scale(s[k] / scale));
            if (reconstructed - a[i][j]).abs() > 1e-10 {
                return None;
            }
            let expected = if i == j { C::one() } else { C::zero() };
            if (dot(u[i], u[j]) - expected).abs() > 1e-10
                || (dot(vh[i], vh[j]) - expected).abs() > 1e-10
            {
                return None;
            }
        }
    }
    Some((
        core::array::from_fn(|i| core::array::from_fn(|j| u[j][i])),
        s,
        vh,
    ))
}
