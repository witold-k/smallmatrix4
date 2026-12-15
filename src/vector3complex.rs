// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::complex::Complex;
use crate::float::Float;

#[derive(Clone, Copy, Debug)]
pub struct Vector3Complex<X: Float> {
    pub element1: Complex<X>,
    pub element2: Complex<X>,
    pub element3: Complex<X>,
}

impl<X: Float> Vector3Complex<X> {
    pub fn new(element1: Complex<X>, element2: Complex<X>, element3: Complex<X>) -> Self {
        Self {
            element1,
            element2,
            element3,
        }
    }
}
