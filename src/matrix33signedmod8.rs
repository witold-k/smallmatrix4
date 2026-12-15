// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::vector3signedmod8::Vector3SignedMod8;

/// Packed row-major matrix over Z/8Z. No ordinary SVD exists in general.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Matrix33SignedMod8(u32);
impl Matrix33SignedMod8 {
    #[allow(clippy::too_many_arguments)]
    pub fn new(a: i8, b: i8, c: i8, d: i8, e: i8, f: i8, g: i8, h: i8, i: i8) -> Self {
        Self::from_rows([[a, b, c], [d, e, f], [g, h, i]])
    }

    pub fn from_rows(a: [[i8; 3]; 3]) -> Self {
        Self(
            a.iter()
                .flatten()
                .enumerate()
                .fold(0, |s, (i, x)| s | (((*x as u32) & 7) << (i * 3))),
        )
    }

    pub fn to_rows(self) -> [[i8; 3]; 3] {
        core::array::from_fn(|i| {
            core::array::from_fn(|j| {
                let x = self.0 >> ((i * 3 + j) * 3);
                (((x & 7) as i8) ^ 4) - 4
            })
        })
    }

    pub fn packed(self) -> u32 {
        self.0
    }

    pub fn zero() -> Self {
        Self(0)
    }

    pub fn identity() -> Self {
        Self::from_diag(1, 1, 1)
    }

    pub fn from_diag(a: i8, b: i8, c: i8) -> Self {
        Self::from_rows([[a, 0, 0], [0, b, 0], [0, 0, c]])
    }

    pub fn transpose(self) -> Self {
        let a = self.to_rows();
        Self::from_rows(core::array::from_fn(|i| core::array::from_fn(|j| a[j][i])))
    }

    pub fn transpose_sqr(self) -> Self {
        self.transpose() * self
    }

    pub fn is_identity(self) -> bool {
        self == Self::identity()
    }

    pub fn is_orthogonal(self) -> bool {
        self.transpose_sqr().is_identity()
    }

    pub fn det(self) -> i8 {
        let a = self.to_rows().map(|r| r.map(i32::from));
        let x = a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1])
            - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
            + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]);
        (((x & 7) as i8) ^ 4) - 4
    }
}

impl From<u32> for Matrix33SignedMod8 {
    fn from(x: u32) -> Self {
        Self(x & 134217727)
    }
}

impl core::ops::Add for Matrix33SignedMod8 {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        let a = self.to_rows();
        let b = r.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| a[i][j] + b[i][j])
        }))
    }
}

impl core::ops::Sub for Matrix33SignedMod8 {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        let a = self.to_rows();
        let b = r.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| a[i][j] - b[i][j])
        }))
    }
}

impl core::ops::Mul for Matrix33SignedMod8 {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        let a = self.to_rows();
        let b = r.to_rows();
        Self::from_rows(core::array::from_fn(|i| {
            core::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum::<i8>())
        }))
    }
}

impl core::ops::Mul<Vector3SignedMod8> for Matrix33SignedMod8 {
    type Output = Vector3SignedMod8;
    fn mul(self, r: Vector3SignedMod8) -> Self::Output {
        let a = self.to_rows();
        let b = r.to_array();
        Vector3SignedMod8::from_array(core::array::from_fn(|i| {
            (0..3).map(|k| a[i][k] * b[k]).sum::<i8>()
        }))
    }
}
