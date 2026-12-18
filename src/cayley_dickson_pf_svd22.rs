// SPDX-License-Identifier: Apache-2.0
//! Phase-factored 2x2 diagonalization over every real Cayley-Dickson algebra.
//! The factors act on coefficient space, not on an associative module.
use crate::{
    cayley_dickson::CayleyDickson, cayley_dickson_phase::CayleyDicksonPhases,
    matrix22generic::Matrix22,
};

type Scalar<const N: usize> = CayleyDickson<N>;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CayleyDicksonMatrix22<const N: usize> {
    pub rows: [[CayleyDickson<N>; 2]; 2],
}

impl<const N: usize> CayleyDicksonMatrix22<N> {
    pub fn new(a: Scalar<N>, b: Scalar<N>, c: Scalar<N>, d: Scalar<N>) -> Self {
        Self { rows: [[a, b], [c, d]] }
    }

    pub fn diagonal(a: Scalar<N>, b: Scalar<N>) -> Self {
        let z = Scalar::from_real(0.0);
        Self::new(a, z, z, b)
    }

    pub fn identity() -> Self {
        Self::diagonal(Scalar::from_real(1.0), Scalar::from_real(1.0))
    }

    pub fn scale(self, s: f64) -> Self {
        Self { rows: self.rows.map(|row| row.map(|x| x.scale(s))) }
    }

    pub fn div_real(self, s: f64) -> Self {
        Self { rows: self.rows.map(|row| row.map(|x| x.div_real(s))) }
    }

    pub fn frobenius_norm(self) -> f64 {
        self.rows.into_iter().flatten().map(Scalar::norm).fold(0.0, f64::hypot)
    }

    pub fn is_finite(self) -> bool {
        self.rows.into_iter().flatten().all(Scalar::is_finite)
    }

    fn max_component(self) -> f64 {
        self.rows.into_iter().flatten().map(Scalar::max_component).fold(0.0, f64::max)
    }

    fn distance(self, rhs: Self) -> f64 {
        Self {
            rows: core::array::from_fn(|i| core::array::from_fn(|j| self.rows[i][j] - rhs.rows[i][j])),
        }.frobenius_norm()
    }

    fn embed(a: Matrix22<f64>) -> Self {
        Self::new(
            Scalar::from_real(a.v11), Scalar::from_real(a.v12),
            Scalar::from_real(a.v21), Scalar::from_real(a.v22),
        )
    }

    fn rotate_rows(self, c: f64, s: f64) -> Self {
        Self {
            rows: [
                core::array::from_fn(|j| self.rows[0][j].scale(c) + self.rows[1][j].scale(s)),
                core::array::from_fn(|j| self.rows[1][j].scale(c) - self.rows[0][j].scale(s)),
            ],
        }
    }

    /// Finite, noniterative coefficient-space diagonalization.
    /// The two nonnegative PF values are not generally the singular values
    /// of the associated real 2N x 2N left-multiplication operator.
    ///
    /// The compact phase construction and application cost O(N) time and
    /// storage, excluding explicit expansion into dense scalar factors.
    /// Returns None for nonfinite input/output or failed scaled residuals.
    pub fn pf_svd(self) -> Option<CayleyDicksonPfSvd22<N>> {
        if !self.is_finite() {
            return None;
        }
        let m = self.max_component();
        let scale = if m == 0.0 { 1.0 } else { m };
        let a = self.div_real(scale);
        let mut b = a;
        let initial_left = [
            CayleyDicksonPhases::for_left(a.rows[0][0])?,
            CayleyDicksonPhases::for_left(a.rows[1][0])?,
        ];
        for (row, phases) in b.rows.iter_mut().zip(&initial_left) {
            for x in row {
                *x = phases.reduce_left(*x);
            }
        }

        let r1 = a.rows[0][0].norm();
        let r2 = a.rows[1][0].norm();
        let r = r1.hypot(r2);
        let (c, s) = if r == 0.0 {
            (1.0, 0.0)
        } else {
            // Compute phase direction before taking the norm of the pair,
            // including when both pivots are subnormal.
            let p = r1.max(r2);
            let x = r1 / p;
            let y = r2 / p;
            let h = x.hypot(y);
            (x / h, y / h)
        };
        let mut t = b.rotate_rows(c, s);
        let upper = t.rows[0][1].norm();
        let right = CayleyDicksonPhases::for_right(t.rows[0][1])?;
        for row in &mut t.rows {
            row[1] = right.reduce_right(row[1]);
        }
        let lower = t.rows[1][1].norm();
        let final_left = CayleyDicksonPhases::for_left(t.rows[1][1])?;
        for x in &mut t.rows[1] {
            *x = final_left.reduce_left(*x);
        }
        let h = Matrix22::new(r, upper, 0.0, lower);
        // Verify the actual phase reduction against the analytical real core.
        let tol = 2048.0 * f64::EPSILON * ((N / 16).max(1) as f64);
        let bound = tol * a.frobenius_norm();
        if !t.is_finite() || t.distance(Self::embed(h)) > bound {
            return None;
        }
        let svd = h.svd()?;
        let mut result = CayleyDicksonPfSvd22 {
            initial_left,
            givens: [c, s],
            right,
            final_left,
            u: svd.u,
            vh: svd.vh,
            singular_values: svd.singular_values,
        };
        let reconstructed = result.reconstruct();
        if !reconstructed.is_finite() || reconstructed.distance(a) > bound {
            return None;
        }
        result.singular_values = result.singular_values.map(|x| x * scale);
        if !result.singular_values.into_iter().all(f64::is_finite)
            || !result.reconstruct().is_finite()
        {
            return None;
        }
        Some(result)
    }
}

/// Ordered coefficient-space isometries plus a real 2x2 SVD.
/// Reconstruction must undo the phases in reverse order. Combining the
/// phase sequences into ordinary scalar or matrix products is invalid.
#[derive(Clone, Debug)]
pub struct CayleyDicksonPfSvd22<const N: usize> {
    pub initial_left: [CayleyDicksonPhases<N>; 2],
    /// Reduction row rotation `[[c,s],[-s,c]]`.
    pub givens: [f64; 2],
    pub right: CayleyDicksonPhases<N>,
    pub final_left: CayleyDicksonPhases<N>,
    pub u: Matrix22<f64>,
    pub singular_values: [f64; 2],
    pub vh: Matrix22<f64>,
}

impl<const N: usize> CayleyDicksonPfSvd22<N> {
    pub fn scalar_factor_count(&self) -> usize {
        self.initial_left.iter().map(CayleyDicksonPhases::scalar_factor_count).sum::<usize>()
            + self.right.scalar_factor_count() + self.final_left.scalar_factor_count()
    }

    /// Reverse all reductions. Scaling before reconstructing avoids
    /// intermediate overflow when the returned diagonal is large.
    pub fn reconstruct(&self) -> CayleyDicksonMatrix22<N> {
        let m = self.singular_values[0].abs().max(self.singular_values[1].abs());
        if m == 0.0 {
            return CayleyDicksonMatrix22::diagonal(Scalar::from_real(0.0), Scalar::from_real(0.0));
        }
        let d = Matrix22::diagonal(self.singular_values[0] / m, self.singular_values[1] / m);
        let mut a = CayleyDicksonMatrix22::embed((self.u * d) * self.vh);
        for x in &mut a.rows[1] {
            *x = self.final_left.restore_left(*x);
        }
        for row in &mut a.rows {
            row[1] = self.right.restore_right(row[1]);
        }
        a = a.rotate_rows(self.givens[0], -self.givens[1]);
        for (row, phases) in a.rows.iter_mut().zip(&self.initial_left) {
            for x in row {
                *x = phases.restore_left(*x);
            }
        }
        a.scale(m)
    }
}
