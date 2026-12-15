// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::float::Float;
use crate::CosSin;
use core::ops::{AddAssign, SubAssign};

impl<F: Float + Into<f64>> CosSin<F> {
    /// Equivalent to default constructor: cos = 1, sin = 0
    pub fn new() -> Self {
        Self {
            cos: F::one(),
            sin: F::zero(),
        }
    }

    /// Construct directly from cos and sin
    pub fn from_values(cos: F, sin: F) -> Self {
        Self { cos, sin }
    }

    /// Slow: uses sin() and cos()
    pub fn from_angle_slow(angle: F) -> Self {
        let a: f64 = angle.into();
        Self {
            cos: F::from_f64(a.cos()),
            sin: F::from_f64(a.sin()),
        }
    }

    /// Historical fast entry point. Uses sin_cos to preserve the correct quadrant.
    pub fn from_angle_fast(angle: F) -> Self {
        let a: f64 = angle.into();
        let (sin, cos) = a.sin_cos();

        Self {
            cos: F::from_f64(cos),
            sin: F::from_f64(sin),
        }
    }

    /// Principal signed angle in radians, in [-pi, pi].
    pub fn to_rad(&self) -> F {
        F::from_f64(Into::<f64>::into(self.sin).atan2(self.cos.into()))
    }

    /// Principal signed angle in degrees.
    pub fn to_deg(&self) -> F {
        F::from_f64(Into::<f64>::into(self.to_rad()).to_degrees())
    }
}

// Coordinate addition, not composition of rotations.
impl<F: Float + AddAssign> AddAssign for CosSin<F> {
    fn add_assign(&mut self, other: Self) {
        self.cos += other.cos;
        self.sin += other.sin;
    }
}

// Coordinate subtraction, not subtraction of angles.
impl<F: Float + SubAssign> SubAssign for CosSin<F> {
    fn sub_assign(&mut self, other: Self) {
        self.cos -= other.cos;
        self.sin -= other.sin;
    }
}

impl<F: Float + Into<f64>> Default for CosSin<F> {
    fn default() -> Self {
        Self::new()
    }
}
