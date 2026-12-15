// SPDX-License-Identifier: Apache-2.0
//! Full real SVD of the left action on O² via two complex 2×2 SVDs.
//! See docs/octonion-operator-svd.md for the invariant four-planes.
use crate::{
    complex::Complex, matrix22generic::Matrix22, octonion::Octonion as O,
    pf_svd22::OctonionMatrix22,
};
use core::array::from_fn;

type C = Complex<f64>;
pub type Real16 = [[f64; 16]; 16];
const TOL: f64 = 8192.0 * f64::EPSILON;

/// Row-major real factors. Coordinates 0..8 and 8..16 are the two
/// octonions in Octonion::components order. Columns of u and rows of
/// vt are paired with the corresponding descending singular values.
#[derive(Clone, Debug)]
pub struct OctonionOperatorSvd {
    pub u: Real16,
    pub singular_values: [f64; 16],
    pub vt: Real16,
}

impl OctonionOperatorSvd {
    /// Reconstruct the full real left-action operator.
    pub fn reconstruct(&self) -> Real16 {
        let scale = self.singular_values[0];
        if scale == 0.0 {
            return [[0.0; 16]; 16];
        }
        let s = self.singular_values.map(|x| x / scale);
        from_fn(|i| from_fn(|j| {
            scale * (0..16).map(|k| self.u[i][k] * s[k] * self.vt[k][j]).sum::<f64>()
        }))
    }

    fn verified(&self, original: &Real16) -> bool {
        let m = self.reconstruct();
        (0..16).all(|i| (0..16).all(|j| {
            let target = if i == j { 1.0 } else { 0.0 };
            let u = (0..16).map(|k| self.u[k][i] * self.u[k][j]).sum::<f64>();
            let v = (0..16).map(|k| self.vt[i][k] * self.vt[j][k]).sum::<f64>();
            (u - target).abs() <= TOL && (v - target).abs() <= TOL
                && (original[i][j] - m[i][j]).abs() <= TOL
        }))
    }
}

fn axis(i: usize) -> O {
    O::from_components(from_fn(|j| if i == j { 1.0 } else { 0.0 }))
}

fn perpendicular(mut x: O, frame: &[O]) -> O {
    for _ in 0..2 {
        for &u in frame {
            x = x - u.scale(u.dot(x));
        }
    }
    x
}

fn unit(x: O) -> O {
    let n = x.norm();
    if n == 0.0 { O::from_real(1.0) } else { x.div_real(n) }
}

fn longest(candidates: impl Iterator<Item = O>) -> O {
    candidates.max_by(|a, b| a.dot(*a).total_cmp(&b.dot(*b))).unwrap()
}

// Complete a numerically deficient span to a four-plane. No division
// by the spectral gap is needed, even for coincident rotation angles.
fn four_plane(directions: [O; 4]) -> [O; 4] {
    let mut frame = [O::from_real(0.0); 4];
    for i in 0..4 {
        let project = |x| perpendicular(x, &frame[..i]);
        let mut v = longest(directions.into_iter().map(project));
        if v.norm() <= 64.0 * f64::EPSILON {
            v = longest((0..8).map(axis).map(project));
        }
        frame[i] = unit(v);
    }
    frame
}

// Upper chiral block of Gamma(a) Gamma(b) Gamma(c) Gamma(d).
fn product([a, b, c, d]: [O; 4], x: O) -> O {
    a.conj() * (b * (c.conj() * (d * x)))
}

// Pick a unit vector in the sector, then its partner in the direction
// of the skew part of Q. At ±I any perpendicular partner is valid.
fn sector(frame: [O; 4], q: [O; 4], sign: f64) -> ([O; 4], C) {
    let project = |x: O| (x + product(frame, x).scale(sign)).scale(0.5);
    let mut basis = [O::from_real(0.0); 4];
    let mut z = C::zero();
    for i in [0, 2] {
        let pick = |used: &[O]| unit(longest((0..8).map(|k| {
            perpendicular(project(axis(k)), used)
        })));
        let x = pick(&basis[..i]);
        basis[i] = x;
        let qx = product(q, x);
        let y = perpendicular(project(qx - x.scale(x.dot(qx))), &basis[..=i]);
        let sin = y.norm();
        let real = sin <= 128.0 * f64::EPSILON;
        basis[i + 1] = if real { pick(&basis[..=i]) } else { y.div_real(sin) };
        if i == 0 {
            z = if real {
                C::new(x.dot(qx).signum(), 0.0)
            } else {
                C::new(x.dot(qx), sin)
            };
        }
    }
    (basis, z)
}

fn embed(z: C, x: O, y: O) -> O {
    x.scale(z.re) + y.scale(z.im)
}

fn pair(x: O, y: O) -> [f64; 16] {
    let (a, b) = (x.components(), y.components());
    from_fn(|i| if i < 8 { a[i] } else { b[i - 8] })
}

impl OctonionMatrix22 {
    /// Matrix of (x,y) -> (a*x + b*y, c*x + d*y) in real coordinates.
    pub fn real_operator(self) -> Real16 {
        let columns: Real16 = from_fn(|j| {
            let e = axis(j % 8);
            pair(self.rows[0][j / 8] * e, self.rows[1][j / 8] * e)
        });
        from_fn(|i| from_fn(|j| columns[j][i]))
    }

    /// SVD of the real 16×16 operator, including both singular frames.
    /// Uses fixed-size projections and two analytical complex SVDs.
    /// Returns None on nonfinite input/output or failed scaled residuals.
    pub fn operator_svd(self) -> Option<OctonionOperatorSvd> {
        let scale = self.rows.into_iter().flatten().flat_map(O::components)
            .map(f64::abs).fold(0.0, f64::max);
        if !scale.is_finite() || !self.rows.iter().flatten()
            .all(|x| x.components().into_iter().all(f64::is_finite)) {
            return None;
        }
        let scale = if scale == 0.0 { 1.0 } else { scale };
        let scaled = Self::new(self.rows.map(|row| row.map(|x| x.div_real(scale))));
        let [[a, b], [c, d]] = scaled.rows;
        let [ra, rb, rc, rd] = [a, b, c, d].map(O::norm);
        let [a, b, c, d] = [a, b, c, d].map(|x| {
            let m = x.components().into_iter().map(f64::abs).fold(0.0, f64::max);
            if m == 0.0 { O::from_real(1.0) } else { unit(x.div_real(m)) }
        });
        let q = [c, d, b, a];
        let frame = four_plane(q);
        let mut triples = [(0.0, [0.0; 16], [0.0; 16]); 16];
        let mut index = 0;
        for sign in [1.0, -1.0] {
            let (basis, z) = sector(frame, q, sign);
            let f = Matrix22::new(C::new(ra, 0.0), C::new(rb, 0.0),
                                  C::new(rc, 0.0), z.scale(rd)).svd()?;
            let v = f.vh.adjoint();
            for (s, u0, u1, v0, v1) in [
                (f.singular_values[0], f.u.v11, f.u.v21, v.v11, v.v21),
                (f.singular_values[1], f.u.v12, f.u.v22, v.v12, v.v22),
            ] {
                for [x, y] in [[basis[0], basis[1]], [basis[2], basis[3]]] {
                    // The real and imaginary unit directions in each copy.
                    for (x, y) in [(x, y), (y, -x)] {
                        let left = pair(a * embed(u0, x, y), c * embed(u1, x, y));
                        let right = pair(embed(v0, x, y), b.conj() * (a * embed(v1, x, y)));
                        triples[index] = (s, left, right);
                        index += 1;
                    }
                }
            }
        }
        triples.sort_unstable_by(|a, b| b.0.total_cmp(&a.0));
        let mut result = OctonionOperatorSvd {
            u: from_fn(|i| from_fn(|j| triples[j].1[i])),
            singular_values: from_fn(|i| triples[i].0),
            vt: from_fn(|i| triples[i].2),
        };
        if !result.verified(&scaled.real_operator()) {
            return None;
        }
        result.singular_values = result.singular_values.map(|x| x * scale);
        if !result.singular_values.into_iter().all(f64::is_finite)
            || !result.reconstruct().into_iter().flatten().all(f64::is_finite)
        {
            return None;
        }
        Some(result)
    }
}
