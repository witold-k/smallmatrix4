// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

pub mod cossin;
pub mod float;
pub mod int3;
pub mod matrix22;
pub mod matrix22bool;
pub mod matrix22signedmod8;
pub mod vector2bool;
pub mod vector2d;
pub mod vector2signedmod8;

use crate::float::Float;
use serde::{Deserialize, Serialize};
use std::cmp::PartialEq;
use std::hash::Hash;

/// `CosSin<F>` stores cosine and sine of an angle.
/// Input angles are always in radians.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CosSin<F: Float> {
    pub cos: F,
    pub sin: F,
}

#[derive(Copy, Clone, PartialEq, Hash)]
pub struct Int3 {
    // 3 bits in 8 bits
    data: i8,
}

#[derive(Copy, Clone, PartialEq, Hash)]
pub struct Vector2bool {
    // 2 * 3 bits = 6 bits fits in 8 bits
    data: u8,
}

#[derive(Copy, Clone, PartialEq, Hash)]
pub struct Matrix22bool {
    // 4 * 3 bits = 12 bits fits in 16 bits
    data: u8,
}

#[derive(Copy, Clone, PartialEq, Hash)]
pub struct Vector2SignedMod8 {
    // 2 * 3 bits = 6 bits fits in 8 bits
    data: u8,
}

#[derive(Copy, Clone, PartialEq, Hash)]
pub struct Matrix22SignedMod8 {
    // 4 * 3 bits = 12 bits fits in 16 bits
    data: u16,
}

pub mod complex;
pub mod matrix22complex;
pub mod matrix33;
pub mod matrix33bool;
pub mod matrix33complex;
pub mod matrix33signedmod8;
mod svd33analytic;
pub mod vector2complex;
pub mod vector3bool;
pub mod vector3complex;
pub mod vector3d;
pub mod vector3signedmod8;

pub mod matrix22generic;
pub mod quaternion;
pub mod scalar;
pub mod svd22generic;

pub mod matrix33generic;
pub mod svd33generic;

pub mod octonion;
pub mod pf_svd22;

pub mod octonion_operator;

pub mod sedenion;
pub mod sedenion_pf_svd22;

pub mod cayley_dickson;
pub mod cayley_dickson_phase;
pub mod cayley_dickson_pf_svd22;

pub mod octonion_operator_svd;
pub mod block_sign;
