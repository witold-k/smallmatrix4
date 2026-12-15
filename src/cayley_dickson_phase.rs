// SPDX-License-Identifier: Apache-2.0
//! Compact sequences of isometric Cayley-Dickson scalar multiplications.
//! See docs/cayley-dickson-pf-svd22.md for the finite phase construction.
use crate::cayley_dickson::CayleyDickson;

#[derive(Clone, Debug)]
enum Step {
    Small([f64; 8]),
    Quaternion { k: usize, q: [f64; 4] },
}

/// A left reduction, with its exact reverse in real arithmetic.
/// Right operations are defined by conjugation. Each step represents a
/// bounded number of scalar phase multiplications, not their product.
#[derive(Clone, Debug)]
pub struct CayleyDicksonPhases<const N: usize> {
    steps: Vec<Step>,
}

fn qconj([a, b, c, d]: [f64; 4]) -> [f64; 4] {
    [a, -b, -c, -d]
}

fn qmul([a, b, c, d]: [f64; 4], [w, x, y, z]: [f64; 4]) -> [f64; 4] {
    [
        a * w - b * x - c * y - d * z,
        a * x + b * w + c * z - d * y,
        a * y - b * z + c * w + d * x,
        a * z + b * y - c * x + d * w,
    ]
}

fn quartet<const N: usize>(x: &CayleyDickson<N>, k: usize) -> [f64; 4] {
    let h = N / 2;
    [x.coordinates[0], x.coordinates[k], x.coordinates[h ^ k], -x.coordinates[h]]
}

fn set_quartet<const N: usize>(x: &mut CayleyDickson<N>, k: usize, q: [f64; 4]) {
    let h = N / 2;
    x.coordinates[0] = q[0];
    x.coordinates[k] = q[1];
    x.coordinates[h ^ k] = q[2];
    x.coordinates[h] = -q[3];
}

impl<const N: usize> CayleyDicksonPhases<N> {
    /// Construct a finite isometry taking x to its nonnegative Euclidean norm.
    pub fn for_left(x: CayleyDickson<N>) -> Option<Self> {
        if !x.is_finite() {
            return None;
        }
        let mut steps = Vec::new();
        let m = x.max_component();
        if m == 0.0 {
            return Some(Self { steps });
        }
        let mut w = x.div_real(m);
        if N <= 8 {
            let unit = w.div_real(w.norm());
            let mut q = [0.0; 8];
            q[..N].copy_from_slice(unit.components());
            steps.push(Step::Small(q));
        } else {
            for k in 1..N / 2 {
                let v = quartet(&w, k);
                // No rotation is needed for an already nonnegative real pivot.
                if v[0] >= 0.0 && v[1..].iter().all(|&a| a == 0.0) {
                    continue;
                }
                let m = v.into_iter().map(f64::abs).fold(0.0, f64::max);
                let v = v.map(|a| a / m);
                let r = v.into_iter().fold(0.0, f64::hypot);
                steps.push(Step::Quaternion { k, q: v.map(|a| a / r) });
                // Exact analytical pivot; avoid propagating cancellation error
                // into the construction of the following quaternion.
                set_quartet(&mut w, k, [m * r, 0.0, 0.0, 0.0]);
            }
        }
        Some(Self { steps })
    }

    /// Construct a sequence for reduce_right and restore_right.
    pub fn for_right(x: CayleyDickson<N>) -> Option<Self> {
        Self::for_left(x.conj())
    }

    pub fn step_count(&self) -> usize {
        self.steps.len()
    }

    /// Number of individual scalar multiplications in the explicit expansion.
    pub fn scalar_factor_count(&self) -> usize {
        self.steps.iter().map(|step| match step {
            Step::Small(_) => 1,
            Step::Quaternion { .. } => 48,
        }).sum()
    }

    fn apply_step(x: &mut CayleyDickson<N>, step: &Step, inverse: bool) {
        match *step {
            Step::Small(q) => {
                let p = CayleyDickson::from_components(core::array::from_fn(|i| q[i]));
                *x = (if inverse { p } else { p.conj() }) * *x;
            }
            Step::Quaternion { k, q } => {
                let v = quartet(x, k);
                set_quartet(x, k, qmul(if inverse { q } else { qconj(q) }, v));
            }
        }
    }

    pub fn reduce_left(&self, mut x: CayleyDickson<N>) -> CayleyDickson<N> {
        for step in &self.steps {
            Self::apply_step(&mut x, step, false);
        }
        x
    }

    pub fn restore_left(&self, mut x: CayleyDickson<N>) -> CayleyDickson<N> {
        for step in self.steps.iter().rev() {
            Self::apply_step(&mut x, step, true);
        }
        x
    }

    pub fn reduce_right(&self, x: CayleyDickson<N>) -> CayleyDickson<N> {
        self.reduce_left(x.conj()).conj()
    }

    pub fn restore_right(&self, x: CayleyDickson<N>) -> CayleyDickson<N> {
        self.restore_left(x.conj()).conj()
    }

    /// Expand into scalar factors in APPLICATION order:
    /// x <- p*x for each factor p. Do not combine them into one product.
    /// Each multiplication is orthogonal on the entire scalar space.
    /// The dense expansion costs O(N^2) storage, unlike the compact sequence.
    pub fn expanded_left_factors(&self) -> Vec<CayleyDickson<N>> {
        let mut result = Vec::with_capacity(self.scalar_factor_count());
        for step in &self.steps {
            match *step {
                Step::Small(q) => {
                    let p = CayleyDickson::<N>::from_components(core::array::from_fn(|i| q[i]));
                    result.push(p.conj());
                }
                Step::Quaternion { k, q } => {
                    let [a, b, c, d] = qconj(q);
                    let p = b.atan2(a);
                    let t = d.atan2(c);
                    let beta = c.hypot(d).atan2(a.hypot(b));
                    // exp(alpha*i) exp(beta*j) exp(gamma*i)
                    // acts rightmost first. j = e_(h XOR k).
                    Self::filtered_rotation(&mut result, k, k, (p - t) / 2.0);
                    Self::filtered_rotation(&mut result, k, (N / 2) ^ k, beta);
                    Self::filtered_rotation(&mut result, k, k, (p + t) / 2.0);
                }
            }
        }
        result
    }

    /// Factors in application order x <- x*p for right reduction.
    pub fn expanded_right_factors(&self) -> Vec<CayleyDickson<N>> {
        self.expanded_left_factors().into_iter().map(CayleyDickson::conj).collect()
    }

    fn append_d(out: &mut Vec<CayleyDickson<N>>, i: usize) {
        let h = N / 2;
        for j in [h ^ i, h, i] {
            out.push(CayleyDickson::basis(j));
        }
    }

    fn append_r(out: &mut Vec<CayleyDickson<N>>, m: usize, angle: f64) {
        let (s, c) = angle.sin_cos();
        let mut p = CayleyDickson::from_real(c);
        p.coordinates[m] = s;
        out.push(p);
    }

    fn filtered_rotation(out: &mut Vec<CayleyDickson<N>>, k: usize, m: usize, angle: f64) {
        let h = N / 2;
        // Two different non-target XOR-k edges in the lower half.
        // N >= 16 guarantees at least three non-target edges.
        let i = (1..h).find(|&i| i != k).unwrap();
        let j = (1..h).find(|&j| j != k && j != i && j != (i ^ k)).unwrap();
        let t = angle / 4.0;
        // Read in application order; this is the four-way sign filter.
        Self::append_d(out, j);
        Self::append_r(out, m, -t);
        Self::append_d(out, i);
        Self::append_r(out, m, t);
        Self::append_d(out, j);
        Self::append_r(out, m, -t);
        Self::append_d(out, i);
        Self::append_r(out, m, t);
    }
}
