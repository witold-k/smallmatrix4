// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::Int3;
use crate::Matrix22SignedMod8;
use crate::Vector2SignedMod8;
use std::fmt::Debug;
use std::fmt::Display;
use std::fmt::Formatter;
use std::ops;

impl From<u16> for Matrix22SignedMod8 {
    #[inline(always)]
    fn from(data: u16) -> Matrix22SignedMod8 {
        Matrix22SignedMod8 {
            data: data & 0x0fff,
        }
    }
}

impl ops::Add<Matrix22SignedMod8> for Matrix22SignedMod8 {
    type Output = Matrix22SignedMod8;

    #[inline(always)]
    fn add(self, rhs: Matrix22SignedMod8) -> Matrix22SignedMod8 {
        let l00 = Int3::new_from_u16(self.data, 0);
        let l01 = Int3::new_from_u16(self.data, 3);
        let l10 = Int3::new_from_u16(self.data, 6);
        let l11 = Int3::new_from_u16(self.data, 9);

        let r00 = Int3::new_from_u16(rhs.data, 0);
        let r01 = Int3::new_from_u16(rhs.data, 3);
        let r10 = Int3::new_from_u16(rhs.data, 6);
        let r11 = Int3::new_from_u16(rhs.data, 9);

        Matrix22SignedMod8 {
            data: (l00 + r00).to_u16(0)
                | (l01 + r01).to_u16(3)
                | (l10 + r10).to_u16(6)
                | (l11 + r11).to_u16(9),
        }
    }
}

impl ops::Sub<Matrix22SignedMod8> for Matrix22SignedMod8 {
    type Output = Matrix22SignedMod8;

    #[inline(always)]
    fn sub(self, rhs: Matrix22SignedMod8) -> Matrix22SignedMod8 {
        let l00 = Int3::new_from_u16(self.data, 0);
        let l01 = Int3::new_from_u16(self.data, 3);
        let l10 = Int3::new_from_u16(self.data, 6);
        let l11 = Int3::new_from_u16(self.data, 9);

        let r00 = Int3::new_from_u16(rhs.data, 0);
        let r01 = Int3::new_from_u16(rhs.data, 3);
        let r10 = Int3::new_from_u16(rhs.data, 6);
        let r11 = Int3::new_from_u16(rhs.data, 9);

        Matrix22SignedMod8 {
            data: (l00 - r00).to_u16(0)
                | (l01 - r01).to_u16(3)
                | (l10 - r10).to_u16(6)
                | (l11 - r11).to_u16(9),
        }
    }
}

impl ops::Mul<Matrix22SignedMod8> for Matrix22SignedMod8 {
    type Output = Matrix22SignedMod8;

    #[inline(always)]
    fn mul(self, rhs: Matrix22SignedMod8) -> Matrix22SignedMod8 {
        let l00 = Int3::new_from_u16(self.data, 0);
        let l01 = Int3::new_from_u16(self.data, 3);
        let l10 = Int3::new_from_u16(self.data, 6);
        let l11 = Int3::new_from_u16(self.data, 9);

        let r00 = Int3::new_from_u16(rhs.data, 0);
        let r01 = Int3::new_from_u16(rhs.data, 3);
        let r10 = Int3::new_from_u16(rhs.data, 6);
        let r11 = Int3::new_from_u16(rhs.data, 9);

        Matrix22SignedMod8 {
            data: (l00 * r00 + l01 * r10).to_u16(0)
                | (l00 * r01 + l01 * r11).to_u16(3)
                | (l10 * r00 + l11 * r10).to_u16(6)
                | (l10 * r01 + l11 * r11).to_u16(9),
        }
    }
}

impl ops::Mul<Vector2SignedMod8> for Matrix22SignedMod8 {
    type Output = Vector2SignedMod8;

    #[inline(always)]
    fn mul(self, rhs: Vector2SignedMod8) -> Vector2SignedMod8 {
        let l00 = Int3::new_from_u16(self.data, 0);
        let l01 = Int3::new_from_u16(self.data, 3);
        let l10 = Int3::new_from_u16(self.data, 6);
        let l11 = Int3::new_from_u16(self.data, 9);

        let r0 = Int3::new_from_u8(rhs.data, 0);
        let r1 = Int3::new_from_u8(rhs.data, 3);

        Vector2SignedMod8 {
            data: (l00 * r0 + l01 * r1).to_u8(0) | (l10 * r0 + l11 * r1).to_u8(3),
        }
    }
}

impl Debug for Matrix22SignedMod8 {
    // Required method
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        let m00 = Int3::new_from_u16(self.data, 0);
        let m01 = Int3::new_from_u16(self.data, 3);
        let m10 = Int3::new_from_u16(self.data, 6);
        let m11 = Int3::new_from_u16(self.data, 9);

        f.debug_tuple("")
            .field(&self.data)
            .field(&": [[")
            .field(&m00)
            .field(&", ")
            .field(&m01)
            .field(&"], [")
            .field(&m10)
            .field(&", ")
            .field(&m11)
            .field(&"]]")
            .finish()
    }
}

impl Display for Matrix22SignedMod8 {
    // Required method
    fn fmt(&self, f: &mut Formatter<'_>) -> std::fmt::Result {
        let m00 = Int3::new_from_u16(self.data, 0);
        let m01 = Int3::new_from_u16(self.data, 3);
        let m10 = Int3::new_from_u16(self.data, 6);
        let m11 = Int3::new_from_u16(self.data, 9);

        f.write_fmt(format_args!("[[{}, {}], [{}, {}]]", m00, m01, m10, m11))
    }
}

impl Matrix22SignedMod8 {
    pub const POSSIBILITIES: u16 = 1 << 12;

    #[inline(always)]
    pub fn new(m00: i8, m01: i8, m10: i8, m11: i8) -> Self {
        Self {
            data: ((m00 as u8 & 0x7) as u16)
                | (((m01 as u8 & 0x7) as u16) << 3)
                | (((m10 as u8 & 0x7) as u16) << 6)
                | (((m11 as u8 & 0x7) as u16) << 9),
        }
    }

    #[inline(always)]
    pub fn new_diag_from(data: u8) -> Self {
        let m00: u8 = data & 0x7;
        let m11: u8 = (data >> 3) & 0x7;

        Self {
            data: (m00 as u16) | ((m11 as u16) << 9),
        }
    }

    #[inline(always)]
    pub fn transpose(self) -> Self {
        let m00: u8 = (self.data & 0x7) as u8;
        let m01: u8 = ((self.data >> 3) & 0x7) as u8;
        let m10: u8 = ((self.data >> 6) & 0x7) as u8;
        let m11: u8 = ((self.data >> 9) & 0x7) as u8;

        Self {
            data: ((m00 & 0x7) as u16)
                | (((m10 & 0x7) as u16) << 3)
                | (((m01 & 0x7) as u16) << 6)
                | (((m11 & 0x7) as u16) << 9),
        }
    }

    #[inline(always)]
    pub fn transpose_sqr(self) -> Self {
        self.transpose() * self
    }

    #[inline(always)]
    pub fn is_identity(self) -> bool {
        0b001_000_000_001 == self.data
    }

    #[inline(always)]
    pub fn is_zero(self) -> bool {
        0 == self.data
    }

    #[inline(always)]
    pub fn is_diag(self) -> bool {
        self.data & 0b111_000_000_111 == self.data
    }

    #[inline(always)]
    pub fn is_all_equal(self) -> bool {
        let m00: u8 = (self.data & 0x7) as u8;
        let m01: u8 = ((self.data >> 3) & 0x7) as u8;
        let m10: u8 = ((self.data >> 6) & 0x7) as u8;
        let m11: u8 = ((self.data >> 9) & 0x7) as u8;
        m00 == m01 && m00 == m10 && m00 == m11
    }

    #[inline(always)]
    pub fn is_orthogonal(self) -> bool {
        self.transpose_sqr().is_identity()
    }

    #[inline(always)]
    pub fn get00(self) -> i8 {
        Int3::new_from_u16(self.data, 0).into()
    }

    #[inline(always)]
    pub fn get01(self) -> i8 {
        Int3::new_from_u16(self.data, 3).into()
    }

    #[inline(always)]
    pub fn get10(self) -> i8 {
        Int3::new_from_u16(self.data, 6).into()
    }

    #[inline(always)]
    pub fn get11(self) -> i8 {
        Int3::new_from_u16(self.data, 9).into()
    }
}
