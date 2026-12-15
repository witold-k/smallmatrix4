// SPDX-License-Identifier: Apache-2.0
//! Six- and seven-factor decompositions of 2x2 sedenionic matrices.
//! These are algebraic factorizations, not the SVD of the real 32x32
//! left-action operator. Every nonassociative product is parenthesized.
use crate::{matrix22generic::Matrix22, sedenion::Sedenion as S};
use core::ops::Mul;

const TOL: f64 = 2048.0 * f64::EPSILON;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SedenionMatrix22 {
    pub rows: [[S; 2]; 2],
}

impl SedenionMatrix22 {
    pub fn new(rows: [[S; 2]; 2]) -> Self {
        Self { rows }
    }

    pub fn diagonal(a: S, b: S) -> Self {
        let z = S::from_real(0.0);
        Self::new([[a, z], [z, b]])
    }

    pub fn identity() -> Self {
        Self::diagonal(S::from_real(1.0), S::from_real(1.0))
    }

    pub fn adjoint(self) -> Self {
        Self::new(core::array::from_fn(|i| {
            core::array::from_fn(|j| self.rows[j][i].conj())
        }))
    }

    pub fn scale(self, x: f64) -> Self {
        self.map(|v| v.scale(x))
    }

    pub fn div_real(self, x: f64) -> Self {
        self.map(|v| v.div_real(x))
    }

    pub fn frobenius_norm(self) -> f64 {
        self.rows.into_iter().flatten().map(S::norm).fold(0.0, f64::hypot)
    }

    fn map(self, f: impl Fn(S) -> S) -> Self {
        Self::new(self.rows.map(|row| row.map(&f)))
    }

    fn from_real(m: Matrix22<f64>) -> Self {
        Self::new([[m.v11, m.v12], [m.v21, m.v22]].map(|row| row.map(S::from_real)))
    }

    fn close(self, rhs: Self, tol: f64) -> bool {
        (0..2).all(|i| (0..2).all(|j| {
            let e = self.rows[i][j] - rhs.rows[i][j];
            e.is_finite() && e.norm() <= tol
        }))
    }

    fn unitary(self) -> bool {
        (self.adjoint() * self).close(Self::identity(), TOL)
            && (self * self.adjoint()).close(Self::identity(), TOL)
    }

    fn scale_for_svd(self) -> Option<f64> {
        self.rows.into_iter().flatten().all(S::is_finite).then(|| {
            self.rows.into_iter().flatten().map(S::max_component).fold(0.0, f64::max)
        })
    }

    fn sigma(s: [f64; 2]) -> Self {
        Self::diagonal(S::from_real(s[0]), S::from_real(s[1]))
    }
}

impl Mul for SedenionMatrix22 {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(core::array::from_fn(|i| {
            core::array::from_fn(|j| {
                self.rows[i][0] * rhs.rows[0][j] + self.rows[i][1] * rhs.rows[1][j]
            })
        }))
    }
}

/// A = D1 (J (((K Sigma) L) E1)).
/// The five factors other than Sigma are algebraically unitary; K need not
/// act isometrically on arbitrary matrix entries.
#[derive(Clone, Copy, Debug)]
pub struct SedenionPhaseFactoredSvd22 {
    pub d1: SedenionMatrix22,
    pub j: SedenionMatrix22,
    pub k: SedenionMatrix22,
    /// Singular values of the real reduced core, not the operator spectrum.
    pub singular_values: [f64; 2],
    pub l: SedenionMatrix22,
    pub e1: SedenionMatrix22,
}

impl SedenionPhaseFactoredSvd22 {
    pub fn reconstruct(self) -> SedenionMatrix22 {
        let core = (self.k * SedenionMatrix22::sigma(self.singular_values)) * self.l;
        self.d1 * (self.j * (core * self.e1))
    }

    fn verified(self, a: SedenionMatrix22, m: f64) -> bool {
        [self.d1, self.j, self.k, self.l, self.e1].into_iter().all(SedenionMatrix22::unitary)
            && {
                let singular_values = if m == 0.0 {
                    [0.0; 2]
                } else {
                    self.singular_values.map(|s| s / m)
                };
                let energy_error =
                    (singular_values[0].hypot(singular_values[1]) - a.frobenius_norm()).abs();
                energy_error <= TOL
                    && (Self { singular_values, ..self }).reconstruct().close(a, TOL)
            }
    }
}

/// A = D1 (J (((F1 (K Sigma)) L) E1)).
/// Left action by D1, J, F1, K and right action by L, E1 are
/// isometries on the space of matrix entries (in exact arithmetic).
#[derive(Clone, Copy, Debug)]
pub struct SedenionIsometricPfSvd22 {
    pub d1: SedenionMatrix22,
    pub j: SedenionMatrix22,
    pub f1: SedenionMatrix22,
    pub k: SedenionMatrix22,
    /// Singular values of the real reduced core, not the operator spectrum.
    pub singular_values: [f64; 2],
    pub l: SedenionMatrix22,
    pub e1: SedenionMatrix22,
}

impl SedenionIsometricPfSvd22 {
    pub fn reconstruct(self) -> SedenionMatrix22 {
        let core = self.f1 * (self.k * SedenionMatrix22::sigma(self.singular_values));
        self.d1 * (self.j * ((core * self.l) * self.e1))
    }

    // Only valid for the structured factors produced by this algorithm:
    // F1 and F2 are diagonal, and K = F2 U with U real.
    fn compact(self) -> SedenionPhaseFactoredSvd22 {
        SedenionPhaseFactoredSvd22 {
            d1: self.d1,
            j: self.j,
            k: self.f1 * self.k,
            singular_values: self.singular_values,
            l: self.l,
            e1: self.e1,
        }
    }

    fn verified(self, a: SedenionMatrix22, m: f64) -> bool {
        [self.d1, self.j, self.f1, self.k, self.l, self.e1].into_iter().all(SedenionMatrix22::unitary)
            && {
                let singular_values = if m == 0.0 {
                    [0.0; 2]
                } else {
                    self.singular_values.map(|s| s / m)
                };
                let energy_error =
                    (singular_values[0].hypot(singular_values[1]) - a.frobenius_norm()).abs();
                energy_error <= TOL
                    && (Self { singular_values, ..self }).reconstruct().close(a, TOL)
            }
    }
}

impl SedenionMatrix22 {
    /// Closed-form six-factor decomposition, including zero divisors.
    /// Returns None for nonfinite input/output or failed numerical checks.
    pub fn pf_svd(self) -> Option<SedenionPhaseFactoredSvd22> {
        let m = self.scale_for_svd()?;
        let a = if m == 0.0 { self } else { self.div_real(m) };
        let result = self.pf_svd_isometric()?.compact();
        result.verified(a, m).then_some(result)
    }

    /// Closed-form seven-factor decomposition with entry-space isometries.
    /// No iterative solver, fallback or division by an arbitrary sedenion.
    /// The real kernel truncates very small singular values at its usual
    /// relative threshold; the complete result is checked after rescaling.
    pub fn pf_svd_isometric(self) -> Option<SedenionIsometricPfSvd22> {
        let m = self.scale_for_svd()?;
        let a = if m == 0.0 { self } else { self.div_real(m) };
        let one = S::from_real(1.0);

        // First column: two row phases per pivot.
        let [p, q] = a.rows[0][0].left_phases()?;
        let [u, v] = a.rows[1][0].left_phases()?;
        let d1 = Self::diagonal(p, u);
        let d2 = Self::diagonal(q, v);
        let b = d2.adjoint() * (d1.adjoint() * a);

        // Real Givens rotation annihilates the lower-left entry.
        // Normalize the pair first, including the case of tiny first columns.
        let r1 = a.rows[0][0].norm();
        let r2 = a.rows[1][0].norm();
        let r = r1.hypot(r2);
        let pivot = r1.max(r2);
        let (c, s) = if pivot == 0.0 {
            (1.0, 0.0)
        } else {
            let (x, y) = (r1 / pivot, r2 / pivot);
            let n = x.hypot(y);
            (x / n, y / n)
        };
        let g = Self::from_real(Matrix22::new(c, s, -s, c));
        let t = g * b;

        // Second column: two right phases make its upper entry real.
        let [p, q] = t.rows[0][1].right_phases()?;
        let e1 = Self::diagonal(one, p);
        let e2 = Self::diagonal(one, q);
        let c = (t * e1.adjoint()) * e2.adjoint();

        // Remaining lower-right entry: two more left phases, preserving
        // the zero in the first column and all the entry-space norms.
        let [p, q] = c.rows[1][1].left_phases()?;
        let f1 = Self::diagonal(one, p);
        let f2 = Self::diagonal(one, q);
        let reduced = f2.adjoint() * (f1.adjoint() * c);
        let h = Matrix22::new(r, t.rows[0][1].norm(), 0.0, c.rows[1][1].norm());
        if !reduced.close(Self::from_real(h), TOL) {
            return None;
        }

        let s = h.svd()?;
        let singular_values = s.singular_values.map(|x| x * m);
        if !singular_values.into_iter().all(f64::is_finite) {
            return None;
        }

        // Real matrices can be reassociated in any of the three slots.
        let result = SedenionIsometricPfSvd22 {
            d1,
            j: d2 * g.adjoint(),
            f1,
            k: f2 * Self::from_real(s.u),
            singular_values,
            l: Self::from_real(s.vh) * e2,
            e1,
        };
        result.verified(a, m).then_some(result)
    }
}
