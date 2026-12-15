// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::Matrix22bool;
use crate::Vector2bool;
use std::fmt::Debug;
use std::fmt::Display;
use std::fmt::Formatter;
use std::ops;

impl From<u16> for Matrix22bool {
    #[inline(always)]
    fn from(data: u16) -> Matrix22bool {
        Matrix22bool {
            data: (data as u8) & 15,
        }
    }
}

#[allow(clippy::suspicious_arithmetic_impl)]
impl ops::Add<Matrix22bool> for Matrix22bool {
    type Output = Matrix22bool;

    #[inline(always)]
    fn add(self, rhs: Matrix22bool) -> Matrix22bool {
        Matrix22bool {
            data: self.data ^ rhs.data,
        }
    }
}

#[allow(clippy::suspicious_arithmetic_impl)]
impl ops::Sub<Matrix22bool> for Matrix22bool {
    type Output = Matrix22bool;

    #[inline(always)]
    fn sub(self, rhs: Matrix22bool) -> Matrix22bool {
        Matrix22bool {
            data: self.data ^ rhs.data,
        }
    }
}

impl ops::Mul<Matrix22bool> for Matrix22bool {
    type Output = Matrix22bool;

    #[inline(always)]
    fn mul(self, rhs: Matrix22bool) -> Matrix22bool {
        let l00 = self.get00();
        let l01 = self.get01();
        let l10 = self.get10();
        let l11 = self.get11();

        let r00 = rhs.get00();
        let r01 = rhs.get01();
        let r10 = rhs.get10();
        let r11 = rhs.get11();

        Matrix22bool {
            data: ((l00 & r00 ^ l01 & r10)
                | ((l00 & r01 ^ l01 & r11) << 1)
                | ((l10 & r00 ^ l11 & r10) << 2)
                | ((l10 & r01 ^ l11 & r11) << 3)),
        }
    }
}

impl ops::Mul<Vector2bool> for Matrix22bool {
    type Output = Vector2bool;

    #[inline(always)]
    fn mul(self, rhs: Vector2bool) -> Vector2bool {
        let l00 = self.get00();
        let l01 = self.get01();
        let l10 = self.get10();
        let l11 = self.get11();

        let r0 = rhs.get0();
        let r1 = rhs.get1();

        Vector2bool {
            data: ((l00 & r0) ^ (l01 & r1)) | (((l10 & r0) ^ (l11 & r1)) << 1),
        }
    }
}

impl Debug for Matrix22bool {
    // Required method
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        f.debug_tuple("")
            .field(&self.data)
            .field(&": [[")
            .field(&self.get00())
            .field(&", ")
            .field(&self.get01())
            .field(&"], [")
            .field(&self.get10())
            .field(&", ")
            .field(&self.get11())
            .field(&"]]")
            .finish()
    }
}

impl Display for Matrix22bool {
    // Required method
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        f.write_fmt(format_args!(
            "[[{}, {}], [{}, {}]]",
            self.get00(),
            self.get01(),
            self.get10(),
            self.get11()
        ))
    }
}

impl Matrix22bool {
    pub const POSSIBILITIES: u8 = 1 << 4;

    #[inline(always)]
    pub fn new(m00: u8, m01: u8, m10: u8, m11: u8) -> Self {
        Self {
            data: (m00 & 0x1) | ((m01 & 0x1) << 1) | ((m10 & 0x1) << 2) | ((m11 & 0x1) << 3),
        }
    }

    #[inline(always)]
    pub fn new_diag_from(data: u8) -> Self {
        Self::new(data & 1, 0, 0, (data >> 1) & 1)
    }

    #[inline(always)]
    pub fn transpose(self) -> Self {
        let m00 = self.data & 0x1;
        let m01 = (self.data >> 1) & 0x1;
        let m10 = (self.data >> 2) & 0x1;
        let m11 = (self.data >> 3) & 0x1;

        Self {
            data: (m00 & 0x1) | ((m10 & 0x1) << 1) | ((m01 & 0x1) << 2) | ((m11 & 0x1) << 3),
        }
    }

    #[inline(always)]
    pub fn transpose_sqr(self) -> Self {
        self.transpose() * self
    }

    #[inline(always)]
    pub fn is_identity(self) -> bool {
        0b1001 == self.data
    }

    #[inline(always)]
    pub fn is_zero(self) -> bool {
        0 == self.data
    }

    #[inline(always)]
    pub fn is_diag(self) -> bool {
        self.data & 0b1001 == self.data
    }

    #[inline(always)]
    pub fn is_all_equal(self) -> bool {
        let m00 = self.data & 0x1;
        let m01 = (self.data >> 1) & 0x1;
        let m10 = (self.data >> 2) & 0x1;
        let m11 = (self.data >> 3) & 0x1;
        m00 == m01 && m00 == m10 && m00 == m11
    }

    #[inline(always)]
    pub fn is_orthogonal(self) -> bool {
        self.transpose_sqr().is_identity()
    }

    #[inline(always)]
    pub fn get00(self) -> u8 {
        self.data & 0x1
    }

    #[inline(always)]
    pub fn get01(self) -> u8 {
        (self.data >> 1) & 0x1
    }

    #[inline(always)]
    pub fn get10(self) -> u8 {
        (self.data >> 2) & 0x1
    }

    #[inline(always)]
    pub fn get11(self) -> u8 {
        (self.data >> 3) & 0x1
    }
}
