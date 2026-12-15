// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::Int3;
use std::fmt;
use std::fmt::Debug;
use std::fmt::Display;
use std::fmt::Formatter;
use std::ops;

impl From<i8> for Int3 {
    #[inline(always)]
    fn from(data: i8) -> Int3 {
        Int3::new(data)
    }
}

impl From<Int3> for i8 {
    #[inline(always)]
    fn from(val: Int3) -> Self {
        val.get()
    }
}

impl ops::Add<Int3> for Int3 {
    type Output = Int3;

    #[inline(always)]
    fn add(self, rhs: Int3) -> Int3 {
        Int3::new(self.data + rhs.data)
    }
}

impl ops::Sub<Int3> for Int3 {
    type Output = Int3;

    #[inline(always)]
    fn sub(self, rhs: Int3) -> Int3 {
        Int3::new(self.data - rhs.data)
    }
}

impl ops::Mul<Int3> for Int3 {
    type Output = Int3;

    #[inline(always)]
    fn mul(self, rhs: Int3) -> Int3 {
        Int3::new(self.data * rhs.data)
    }
}

impl Debug for Int3 {
    // Required method
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        f.debug_tuple("").field(&self.get()).finish()
    }
}

impl Display for Int3 {
    // Required method
    fn fmt(&self, f: &mut Formatter<'_>) -> fmt::Result {
        f.write_fmt(format_args!("{}", self.get()))
    }
}

impl Int3 {
    pub const POSSIBILITIES: u8 = 1 << 3;

    #[inline(always)]
    pub fn new(val: i8) -> Self {
        Self {
            data: (((val as u8 & 0x7) as i8) << 5) >> 5,
        }
    }

    #[inline(always)]
    pub fn new_from_u8(val: u8, offset: u8) -> Self {
        Self {
            data: ((((val >> offset) & 0x7) as i8) << 5) >> 5,
        }
    }

    #[inline(always)]
    pub fn new_from_u16(val: u16, offset: u8) -> Self {
        Self {
            data: ((((val >> offset) & 0x7) as i8) << 5) >> 5,
        }
    }

    #[inline(always)]
    pub fn get(self) -> i8 {
        ((self.data & 0x7) << 5) >> 5
    }

    #[inline(always)]
    pub fn is_zero(self) -> bool {
        0 == self.data
    }

    #[inline(always)]
    pub fn to_u8(self, offset: u8) -> u8 {
        assert!(offset <= 5);
        ((self.data as u8) & 7) << offset
    }

    #[inline(always)]
    pub fn to_u16(self, offset: u8) -> u16 {
        assert!(offset <= 13);
        ((self.data as u16) & 7) << offset
    }
}
