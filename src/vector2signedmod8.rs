// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::Int3;
use crate::Vector2SignedMod8;
use std::fmt;
use std::fmt::Debug;
use std::fmt::Display;
use std::fmt::Formatter;
use std::ops;

impl From<u8> for Vector2SignedMod8 {
    #[inline(always)]
    fn from(data: u8) -> Vector2SignedMod8 {
        Vector2SignedMod8 { data: data & 0x3f }
    }
}

impl ops::Add<Vector2SignedMod8> for Vector2SignedMod8 {
    type Output = Vector2SignedMod8;

    #[inline(always)]
    fn add(self, rhs: Vector2SignedMod8) -> Vector2SignedMod8 {
        let l0 = Int3::new_from_u8(self.data, 0);
        let l1 = Int3::new_from_u8(self.data, 3);
        let r0 = Int3::new_from_u8(rhs.data, 0);
        let r1 = Int3::new_from_u8(rhs.data, 3);
        Vector2SignedMod8 {
            data: (l0 + r0).to_u8(0) | (l1 + r1).to_u8(3),
        }
    }
}

impl ops::Sub<Vector2SignedMod8> for Vector2SignedMod8 {
    type Output = Vector2SignedMod8;

    #[inline(always)]
    fn sub(self, rhs: Vector2SignedMod8) -> Vector2SignedMod8 {
        let l0 = Int3::new_from_u8(self.data, 0);
        let l1 = Int3::new_from_u8(self.data, 3);
        let r0 = Int3::new_from_u8(rhs.data, 0);
        let r1 = Int3::new_from_u8(rhs.data, 3);
        Vector2SignedMod8 {
            data: (l0 - r0).to_u8(0) | (l1 - r1).to_u8(3),
        }
    }
}

impl ops::Mul<Vector2SignedMod8> for Vector2SignedMod8 {
    type Output = Vector2SignedMod8;

    #[inline(always)]
    fn mul(self, rhs: Vector2SignedMod8) -> Vector2SignedMod8 {
        let l0 = Int3::new_from_u8(self.data, 0);
        let l1 = Int3::new_from_u8(self.data, 3);
        let r0 = Int3::new_from_u8(rhs.data, 0);
        let r1 = Int3::new_from_u8(rhs.data, 3);
        Vector2SignedMod8 {
            data: (l0 * r0).to_u8(0) | (l1 * r1).to_u8(3),
        }
    }
}

impl Debug for Vector2SignedMod8 {
    // Required method
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        f.debug_tuple("")
            .field(&self.data)
            .field(&": [")
            .field(&self.get0())
            .field(&", ")
            .field(&self.get1())
            .field(&"]")
            .finish()
    }
}

impl Display for Vector2SignedMod8 {
    // Required method
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        f.write_fmt(format_args!("[{}, {}]", self.get0(), self.get1()))
    }
}

impl Vector2SignedMod8 {
    pub const POSSIBILITIES: u8 = 1 << 6;

    #[inline(always)]
    pub fn new(v0: i8, v1: i8) -> Self {
        Self {
            data: (v0 as u8 & 0x7) | ((v1 as u8 & 0x7) << 3),
        }
    }

    #[inline(always)]
    pub fn is_zero(self) -> bool {
        0 == self.data
    }

    #[inline(always)]
    pub fn is_all_equal(self) -> bool {
        let v0: u8 = self.data & 0x7;
        let v1: u8 = (self.data >> 3) & 0x7;
        v0 == v1
    }

    #[inline(always)]
    pub fn get0(self) -> i8 {
        Int3::new_from_u8(self.data, 0).into()
    }

    #[inline(always)]
    pub fn get1(self) -> i8 {
        Int3::new_from_u8(self.data, 3).into()
    }
}
