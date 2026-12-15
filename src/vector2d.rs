// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use crate::float::Float;

#[derive(Clone, Copy, Debug)]
pub struct Vector2D<X: Float> {
    pub element1: X,
    pub element2: X,
}

impl<X: Float> Vector2D<X> {
    pub fn new(e1: X, e2: X) -> Self {
        Self {
            element1: e1,
            element2: e2,
        }
    }
}
