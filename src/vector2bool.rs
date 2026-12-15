// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::Vector2bool;
use std::fmt;
use std::fmt::Debug;
use std::fmt::Display;
use std::fmt::Formatter;
use std::ops;

impl From<u8> for Vector2bool {
    #[inline(always)]
    fn from(data: u8) -> Vector2bool {
        Vector2bool { data: data & 3 }
    }
}

impl ops::Add<Vector2bool> for Vector2bool {
    type Output = Vector2bool;

    #[inline(always)]
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn add(self, rhs: Vector2bool) -> Vector2bool {
        Vector2bool {
            data: self.data ^ rhs.data,
        }
    }
}

impl ops::Sub<Vector2bool> for Vector2bool {
    type Output = Vector2bool;

    #[inline(always)]
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn sub(self, rhs: Vector2bool) -> Vector2bool {
        Vector2bool {
            data: self.data ^ rhs.data,
        }
    }
}

#[allow(clippy::suspicious_arithmetic_impl)]
impl ops::Mul<Vector2bool> for Vector2bool {
    type Output = Vector2bool;

    #[inline(always)]
    fn mul(self, rhs: Vector2bool) -> Vector2bool {
        Vector2bool {
            data: self.data & rhs.data,
        }
    }
}

impl Debug for Vector2bool {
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

impl Display for Vector2bool {
    // Required method
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        f.write_fmt(format_args!("[{}, {}]", self.get0(), self.get1()))
    }
}

impl Vector2bool {
    pub const POSSIBILITIES: u8 = 1 << 2;

    #[inline(always)]
    pub fn new(v0: u8, v1: u8) -> Self {
        Self {
            data: (v0 & 1) | ((v1 & 0x1) << 1),
        }
    }

    #[inline(always)]
    pub fn is_zero(self) -> bool {
        0 == self.data
    }

    #[inline(always)]
    pub fn is_all_equal(self) -> bool {
        self.get0() == self.get1()
    }

    #[inline(always)]
    pub fn get0(self) -> u8 {
        self.data & 0x1
    }

    #[inline(always)]
    pub fn get1(self) -> u8 {
        (self.data >> 1) & 0x1
    }
}
