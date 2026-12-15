// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

/// Packed three-component vector, GF(2).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub struct Vector3bool(u16);
impl Vector3bool {
    pub fn new(a: i8, b: i8, c: i8) -> Self {
        Self::from_array([a, b, c])
    }

    pub fn from_array(a: [i8; 3]) -> Self {
        Self(
            a.iter()
                .enumerate()
                .fold(0, |s, (i, x)| s | (((*x as u16) & 1) << i)),
        )
    }

    pub fn to_array(self) -> [i8; 3] {
        core::array::from_fn(|i| {
            let x = self.0 >> i;
            (x & 1) as i8
        })
    }

    pub fn packed(self) -> u16 {
        self.0
    }
}

impl From<u16> for Vector3bool {
    fn from(x: u16) -> Self {
        Self(x & 7)
    }
}

impl core::ops::Add for Vector3bool {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        let a = self.to_array();
        let b = r.to_array();
        Self::from_array(core::array::from_fn(|i| a[i] + b[i]))
    }
}

impl core::ops::Sub for Vector3bool {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        let a = self.to_array();
        let b = r.to_array();
        Self::from_array(core::array::from_fn(|i| a[i] - b[i]))
    }
}

impl core::ops::Mul for Vector3bool {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        let a = self.to_array();
        let b = r.to_array();
        Self::from_array(core::array::from_fn(|i| a[i] * b[i]))
    }
}
