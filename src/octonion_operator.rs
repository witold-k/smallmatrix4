// SPDX-License-Identifier: Apache-2.0
//! Four operator singular values, each counted four times.
use crate::{octonion::Octonion as O, pf_svd22::OctonionMatrix22};

impl OctonionMatrix22 {
    /// Descending real operator singular values (multiplicity four each).
    /// Fixed-size Gram orthogonalization, no iterative eigensolver.
    pub fn operator_singular_values(self) -> Option<[f64; 4]> {
        let entries = [self.rows[0][0], self.rows[0][1], self.rows[1][0], self.rows[1][1]];
        if !entries.iter().all(|x| x.norm().is_finite()) { return None; }
        let m = entries.iter().map(|x| x.norm()).fold(0.0, f64::max);
        if m == 0.0 { return Some([0.0;4]); }
        let [a,b,c,d] = entries.map(|x| x.div_real(m));
        let p = a.dot(a)+c.dot(c);
        let q = b.dot(b)+d.dot(d);
        let alpha = a.dot(a)*b.dot(b)+c.dot(c)*d.dot(d)
            +2.0*(b.dot(a)*c.dot(d)-b.dot(c)*a.dot(d)+b.dot(d)*a.dot(c));
        // sqrt(det Gram) is the four-dimensional volume. Computing it
        // via orthogonalization avoids cancellation in a Gram determinant.
        let mut basis = [O::from_real(0.0);4];
        let mut volume = 1.0;
        for (i, mut v) in [a,b,c,d].into_iter().enumerate() {
            for _ in 0..2 {
                for u in &basis[..i] { v = v-u.scale(u.dot(v)); }
            }
            let n = v.norm();
            volume *= n;
            if n == 0.0 { break; }
            basis[i] = v.div_real(n);
        }
        let tol = 128.0*f64::EPSILON;
        let mut result = [0.0;4];
        for (i, mu) in [alpha+2.0*volume,alpha-2.0*volume].into_iter().enumerate() {
            if mu < -tol || mu > p*q+tol { return None; }
            let mu = mu.clamp(0.0,p*q);
            let hi = (p+q+(p-q).hypot(2.0*mu.sqrt()))/2.0;
            let lo = if hi == 0.0 { 0.0 } else { (p*q-mu).max(0.0)/hi };
            result[2*i] = hi.sqrt()*m;
            result[2*i+1] = lo.sqrt()*m;
        }
        if !result.iter().all(|x| x.is_finite()) { return None; }
        result.sort_by(|a,b| b.total_cmp(a));
        Some(result)
    }
}
