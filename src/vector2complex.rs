// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::{complex::Complex, float::Float};
use core::ops::Neg;

/// Complex counterpart of Vector2D.
#[derive(Clone, Copy, Debug)]
pub struct Vector2Complex<X: Float> {
    pub element1: Complex<X>,
    pub element2: Complex<X>,
}
impl<X: Float + Neg<Output = X>> Vector2Complex<X> {
    pub fn new(e1: Complex<X>, e2: Complex<X>) -> Self {
        Self {
            element1: e1,
            element2: e2,
        }
    }
}
