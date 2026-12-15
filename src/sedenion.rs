// SPDX-License-Identifier: Apache-2.0
//! Cayley-Dickson sedenions over f64. Multiplication is neither associative
//! nor alternative; in particular this type does not implement Ring.
use crate::octonion::Octonion;
use core::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Sedenion {
    pub a: Octonion,
    pub b: Octonion,
}

impl Sedenion {
    pub fn new(a: Octonion, b: Octonion) -> Self {
        Self { a, b }
    }

    pub fn from_real(x: f64) -> Self {
        Self::new(Octonion::from_real(x), Octonion::from_real(0.0))
    }

    pub fn from_components(x: [f64; 16]) -> Self {
        Self::new(
            Octonion::from_components(core::array::from_fn(|i| x[i])),
            Octonion::from_components(core::array::from_fn(|i| x[i + 8])),
        )
    }

    pub fn components(self) -> [f64; 16] {
        let a = self.a.components();
        let b = self.b.components();
        core::array::from_fn(|i| if i < 8 { a[i] } else { b[i - 8] })
    }

    pub fn conj(self) -> Self {
        Self::new(self.a.conj(), -self.b)
    }

    /// Euclidean norm; unlike the octonionic norm it is not multiplicative.
    pub fn norm(self) -> f64 {
        self.a.norm().hypot(self.b.norm())
    }

    pub fn scale(self, x: f64) -> Self {
        Self::new(self.a.scale(x), self.b.scale(x))
    }

    pub fn div_real(self, x: f64) -> Self {
        Self::new(self.a.div_real(x), self.b.div_real(x))
    }

    pub fn dot(self, rhs: Self) -> f64 {
        self.a.dot(rhs.a) + self.b.dot(rhs.b)
    }

    pub fn is_finite(self) -> bool {
        self.components().into_iter().all(f64::is_finite)
    }

    pub(crate) fn max_component(self) -> f64 {
        self.components().into_iter().map(f64::abs).fold(0.0, f64::max)
    }

    /// Return `[p, q]` with `q* (p* x) = |x|` (stars denote conjugation).
    /// Both phases act isometrically by left and right multiplication.
    /// The zero element uses two identity phases.
    /// No inverse of an arbitrary sedenion is required, even for zero divisors.
    pub fn left_phases(self) -> Option<[Self; 2]> {
        self.phases(false)
    }

    /// Return `[p, q]` with `(x p*) q* = |x|`.
    /// Both phases act isometrically by left and right multiplication.
    pub fn right_phases(self) -> Option<[Self; 2]> {
        self.phases(true)
    }

    fn phases(self, right: bool) -> Option<[Self; 2]> {
        if !self.is_finite() {
            return None;
        }
        let m = self.max_component();
        let one = Self::from_real(1.0);
        if m == 0.0 {
            return Some([one; 2]);
        }

        // Normalize the octonionic direction separately, including subnormals.
        let am = self.a.components().into_iter().map(f64::abs).fold(0.0, f64::max);
        let u = if am == 0.0 {
            Octonion::from_real(1.0)
        } else {
            let a = self.a.div_real(am);
            a.div_real(a.norm())
        };
        let p = Self::new(u, Octonion::from_real(0.0));

        // p* x = (|a|, b u*) or x p* = (|a|, b u).
        // Construct the real first component explicitly, not by cancellation.
        let x = self.div_real(m);
        let b = if right { x.b * u } else { x.b * u.conj() };
        let q = Self::new(Octonion::from_real(x.a.norm()), b);
        let q = q.div_real(q.norm());
        (p.is_finite() && q.is_finite()).then_some([p, q])
    }
}

impl Add for Sedenion {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::new(self.a + rhs.a, self.b + rhs.b)
    }
}

impl Sub for Sedenion {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::new(self.a - rhs.a, self.b - rhs.b)
    }
}

impl Neg for Sedenion {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.a, -self.b)
    }
}

impl Mul for Sedenion {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        Self::new(
            self.a * rhs.a - rhs.b.conj() * self.b,
            rhs.b * self.a + self.b * rhs.a.conj(),
        )
    }
}
