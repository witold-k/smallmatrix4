// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::float::Float;

#[derive(Clone, Copy, Debug)]
pub struct Vector3D<X: Float> {
    pub element1: X,
    pub element2: X,
    pub element3: X,
}

impl<X: Float> Vector3D<X> {
    pub fn new(element1: X, element2: X, element3: X) -> Self {
        Self {
            element1,
            element2,
            element3,
        }
    }
}
