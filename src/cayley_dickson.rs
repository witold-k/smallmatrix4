// SPDX-License-Identifier: Apache-2.0
//! Real Cayley-Dickson algebras of arbitrary power-of-two dimension.
//! No associativity, alternativity or multiplicative norm is assumed.
use core::ops::{Add, Mul, Neg, Sub};

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CayleyDickson<const N: usize> {
    pub(crate) coordinates: [f64; N],
}

impl<const N: usize> CayleyDickson<N> {
    /// N must be a nonzero power of two.
    pub fn from_components(coordinates: [f64; N]) -> Self {
        assert!(N.is_power_of_two(), "Cayley-Dickson dimension must be a power of two");
        Self { coordinates }
    }

    pub fn from_real(x: f64) -> Self {
        Self::from_components(core::array::from_fn(|i| if i == 0 { x } else { 0.0 }))
    }

    pub fn basis(index: usize) -> Self {
        assert!(index < N);
        Self::from_components(core::array::from_fn(|i| if i == index { 1.0 } else { 0.0 }))
    }

    pub fn components(&self) -> &[f64; N] {
        &self.coordinates
    }

    pub fn conj(self) -> Self {
        Self::from_components(core::array::from_fn(|i| {
            if i == 0 { self.coordinates[i] } else { -self.coordinates[i] }
        }))
    }

    pub fn norm(self) -> f64 {
        self.coordinates.into_iter().fold(0.0, f64::hypot)
    }

    pub fn dot(self, rhs: Self) -> f64 {
        self.coordinates.into_iter().zip(rhs.coordinates).map(|(x, y)| x * y).sum()
    }

    pub fn scale(self, s: f64) -> Self {
        Self::from_components(self.coordinates.map(|x| x * s))
    }

    pub fn div_real(self, s: f64) -> Self {
        Self::from_components(self.coordinates.map(|x| x / s))
    }

    pub fn is_finite(self) -> bool {
        self.coordinates.into_iter().all(f64::is_finite)
    }

    pub(crate) fn max_component(self) -> f64 {
        self.coordinates.into_iter().map(f64::abs).fold(0.0, f64::max)
    }
}

/// e_i e_j = sign(N,i,j) e_(i XOR j) for
/// (a,b)(c,d) = (ac - conj(d)b, da + b conj(c)).
pub(crate) fn basis_sign(n: usize, i: usize, j: usize) -> f64 {
    if n == 1 {
        return 1.0;
    }
    let h = n / 2;
    match (i < h, j < h) {
        (true, true) => basis_sign(h, i, j),
        (true, false) => basis_sign(h, j - h, i),
        (false, true) => {
            (if j == 0 { 1.0 } else { -1.0 }) * basis_sign(h, i - h, j)
        }
        (false, false) => {
            (if j == h { -1.0 } else { 1.0 }) * basis_sign(h, j - h, i - h)
        }
    }
}

impl<const N: usize> Add for CayleyDickson<N> {
    type Output = Self;
    fn add(self, rhs: Self) -> Self {
        Self::from_components(core::array::from_fn(|i| self.coordinates[i] + rhs.coordinates[i]))
    }
}

impl<const N: usize> Sub for CayleyDickson<N> {
    type Output = Self;
    fn sub(self, rhs: Self) -> Self {
        Self::from_components(core::array::from_fn(|i| self.coordinates[i] - rhs.coordinates[i]))
    }
}

impl<const N: usize> Neg for CayleyDickson<N> {
    type Output = Self;
    fn neg(self) -> Self {
        self.scale(-1.0)
    }
}

impl<const N: usize> Mul for CayleyDickson<N> {
    type Output = Self;
    fn mul(self, rhs: Self) -> Self {
        let mut result = [0.0; N];
        for (i, x) in self.coordinates.into_iter().enumerate() {
            for (j, y) in rhs.coordinates.into_iter().enumerate() {
                result[i ^ j] += basis_sign(N, i, j) * x * y;
            }
        }
        Self::from_components(result)
    }
}
