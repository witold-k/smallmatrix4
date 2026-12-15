// SPDX-License-Identifier: Apache-2.0
//! Phase-factored SVD: A = D ((U Sigma) VH), with explicit parentheses.
use crate::{matrix22generic::Matrix22, octonion::Octonion as O, quaternion::Quaternion, scalar::SvdScalar};
use core::ops::Mul;
type Q = Quaternion<f64>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct OctonionMatrix22 {
    pub rows: [[O; 2]; 2],
}
impl OctonionMatrix22 {
    pub fn new(rows: [[O; 2]; 2]) -> Self { Self { rows } }
    pub fn diagonal(a: O, b: O) -> Self {
        let z = O::from_real(0.0);
        Self::new([[a,z],[z,b]])
    }
    pub fn adjoint(self) -> Self {
        Self::new(core::array::from_fn(|i| core::array::from_fn(|j| self.rows[j][i].conj())))
    }
    fn map(self, f: impl Fn(O) -> O) -> Self { Self::new(self.rows.map(|row| row.map(&f))) }
    fn max_norm(self) -> f64 { self.rows.into_iter().flatten().map(O::norm).fold(0.0, f64::max) }
    fn close(self, rhs: Self, tol: f64) -> bool {
        (0..2).all(|i| (0..2).all(|j| (self.rows[i][j]-rhs.rows[i][j]).norm() <= tol))
    }
}
impl Mul for OctonionMatrix22 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(core::array::from_fn(|i| core::array::from_fn(|j|
            self.rows[i][0]*rhs.rows[0][j] + self.rows[i][1]*rhs.rows[1][j])))
    }
}

#[derive(Clone, Copy, Debug)]
pub struct PhaseFactoredSvd22 {
    pub d: OctonionMatrix22,
    pub u: OctonionMatrix22,
    /// Singular values of the phase-reduced matrix, not the real operator.
    pub singular_values: [f64; 2],
    pub vh: OctonionMatrix22,
}
impl PhaseFactoredSvd22 {
    pub fn reconstruct(self) -> OctonionMatrix22 {
        let [s,t] = self.singular_values.map(O::from_real);
        self.d * ((self.u * OctonionMatrix22::diagonal(s,t)) * self.vh)
    }
}

/// An orthonormal quaternion frame (1,i,j,ij) inside O.
struct Frame { i: O, j: O, k: O }
impl Frame {
    fn new(x: O, y: O) -> Self {
        let x = x.imaginary();
        let y = y.imaginary();
        let (first, second) = if x.norm() >= y.norm() { (x,y) } else { (y,x) };
        let basis = |n: usize| O::from_components(core::array::from_fn(|k| if k == n {1.0} else {0.0}));
        let i = if first.norm() == 0.0 { basis(1) } else { first.div_real(first.norm()) };
        let perpendicular = |v: O| {
            let w = v - i.scale(i.dot(v));
            w - i.scale(i.dot(w))
        };
        let mut j = perpendicular(second);
        // Nearly collinear inputs: choose a well-conditioned completion.
        if j.norm() <= 32.0*f64::EPSILON*second.norm().max(1.0) {
            j = (1..8).map(|n| perpendicular(basis(n)))
                .max_by(|a,b| a.norm().total_cmp(&b.norm())).expect("seven basis vectors");
        }
        j = j.div_real(j.norm());
        Self { i, j, k: i*j }
    }
    fn encode(&self, x: O) -> Q { Q::new(x.a.w, x.dot(self.i), x.dot(self.j), x.dot(self.k)) }
    fn decode(&self, q: Q) -> O {
        O::from_real(q.w) + self.i.scale(q.i) + self.j.scale(q.j) + self.k.scale(q.k)
    }
    fn matrix(&self, m: Matrix22<Q>) -> OctonionMatrix22 {
        OctonionMatrix22::new([[self.decode(m.v11),self.decode(m.v12)],
                               [self.decode(m.v21),self.decode(m.v22)]])
    }
}
impl OctonionMatrix22 {
    /// Closed-form phase-factored decomposition, verified at scaled precision.
    /// No iterative solver. Returns None for nonfinite or unverified results.
    pub fn pf_svd(self) -> Option<PhaseFactoredSvd22> {
        if !self.rows.into_iter().flatten().all(|x| x.norm().is_finite()) { return None; }
        let magnitude = self.max_norm();
        let a = if magnitude == 0.0 { self } else { self.map(|x| x.div_real(magnitude)) };
        let phase = |x: O| if x.norm() == 0.0 { O::from_real(1.0) } else { x.div_real(x.norm()) };
        let [x,y] = [phase(a.rows[0][0]), phase(a.rows[1][0])];
        let d = Self::diagonal(x,y);
        let b = d.adjoint()*a;
        let frame = Frame::new(b.rows[0][1],b.rows[1][1]);
        // The first column is real in exact arithmetic.
        let reduced = Matrix22::new(Q::from_real(a.rows[0][0].norm()), frame.encode(b.rows[0][1]),
                                    Q::from_real(a.rows[1][0].norm()), frame.encode(b.rows[1][1]));
        let s = reduced.svd()?;
        let u = frame.matrix(s.u);
        let vh = frame.matrix(s.vh);
        let singular_values = s.singular_values.map(|v| v*magnitude);
        if !singular_values.into_iter().all(f64::is_finite) { return None; }
        let result = PhaseFactoredSvd22 { d,u,singular_values,vh };
        let identity = Self::diagonal(O::from_real(1.0),O::from_real(1.0));
        let tol = 1024.0*f64::EPSILON;
        for factor in [d,u,vh] {
            if !(factor.adjoint()*factor).close(identity,tol) ||
               !(factor*factor.adjoint()).close(identity,tol) { return None; }
        }
        let scaled = PhaseFactoredSvd22 { singular_values: if magnitude == 0.0 { [0.0;2] }
            else { singular_values.map(|v| v/magnitude) }, ..result };
        if !scaled.reconstruct().close(a,tol) { return None; }
        Some(result)
    }
}
