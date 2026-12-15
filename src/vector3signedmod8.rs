// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

/// Packed three-component vector, signed modulo 8.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Vector3SignedMod8(u16);
impl Vector3SignedMod8 {
    pub fn new(a: i8, b: i8, c: i8) -> Self {
        Self::from_array([a, b, c])
    }

    pub fn from_array(a: [i8; 3]) -> Self {
        Self(
            a.iter()
                .enumerate()
                .fold(0, |s, (i, x)| s | (((*x as u16) & 7) << (i * 3))),
        )
    }

    pub fn to_array(self) -> [i8; 3] {
        core::array::from_fn(|i| {
            let x = self.0 >> (i * 3);
            (((x & 7) as i8) ^ 4) - 4
        })
    }

    pub fn packed(self) -> u16 {
        self.0
    }
}

impl From<u16> for Vector3SignedMod8 {
    fn from(x: u16) -> Self {
        Self(x & 511)
    }
}

impl core::ops::Add for Vector3SignedMod8 {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        let a = self.to_array();
        let b = r.to_array();
        Self::from_array(core::array::from_fn(|i| a[i] + b[i]))
    }
}

impl core::ops::Sub for Vector3SignedMod8 {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        let a = self.to_array();
        let b = r.to_array();
        Self::from_array(core::array::from_fn(|i| a[i] - b[i]))
    }
}

impl core::ops::Mul for Vector3SignedMod8 {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        let a = self.to_array();
        let b = r.to_array();
        Self::from_array(core::array::from_fn(|i| a[i] * b[i]))
    }
}
