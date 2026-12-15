// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

//! # High-Level Architecture Overview
//!
//! ## Core Responsibility
//! The `main.rs` file serves as the entry point for the `smallmatrix4` project. It demonstrates the usage of various matrix and vector operations, specifically focusing on the `Matrix22SignedMod8` and `Vector2SignedMod8` types. The main function performs several operations including matrix and vector initialization, matrix multiplication, and checking for identity matrices.
//!
//! ## Key Components
//! - **Matrix22SignedMod8**: A 2x2 matrix with elements of type `i8`, wrapped in a `u16` for efficient storage and manipulation. Key methods include matrix transposition, squaring, and checking for identity and orthogonal properties.
//! - **Vector2SignedMod8**: A 2-dimensional vector with elements of type `i8`, wrapped in a `u8` for efficient storage and manipulation. Key methods include vector addition, subtraction, and checking for zero and equality.
//!
//! ## Architectural Role
//! The `main.rs` file is a crucial component of the application, demonstrating the core functionalities provided by the `Matrix22SignedMod8` and `Vector2SignedMod8` types. It acts as a test harness for these types, showcasing their methods and properties. The file is dependent on the definitions and implementations of these types, which are defined in their respective modules (`matrix22signedmod8.rs` and `vector2signedmod8.rs`). The `main.rs` file also leverages the `POSSIBILITIES` constant defined in these modules to iterate over all possible matrix and vector states.
//!
//! The file is part of the larger `smallmatrix4` system, which includes other modules for matrix and vector operations, such as `matrix22.rs`, `vector2d.rs`, and `cossin.rs`. These modules provide a comprehensive set of tools for working with matrices and vectors, enabling complex mathematical operations and manipulations.
//!
//! By executing the `main.rs` file, developers can verify the correctness and performance of the matrix and vector operations implemented in the `smallmatrix4` library.

use smallmatrix4::Matrix22SignedMod8;
use smallmatrix4::Vector2SignedMod8;

fn main() {
    let m1 = Matrix22SignedMod8::new(1, 0, 0, 0);
    let m2 = Matrix22SignedMod8::new(0, 2, 0, 0);
    let m3 = Matrix22SignedMod8::new(0, 0, -2, 0);
    let m4 = Matrix22SignedMod8::new(0, 0, 0, -1);
    println!("{}\n{}\n{}\n{}\n", m1, m2, m3, m4);

    for m in 0..Matrix22SignedMod8::POSSIBILITIES {
        let matm = Matrix22SignedMod8::from(m);
        let matmmul = matm.transpose_sqr();
        if matmmul.is_identity() {
            println!("M = {} => MTM = {}", matm, matmmul);
        }
    }

    let mat = Matrix22SignedMod8::new(1, 2, -1, 1);

    for v in 0..Vector2SignedMod8::POSSIBILITIES {
        let diag = Matrix22SignedMod8::new_diag_from(v);
        //println!("DIAG = {}\n", diag);

        for l in 0..Matrix22SignedMod8::POSSIBILITIES {
            let matl = Matrix22SignedMod8::from(l);
            if !matl.is_orthogonal() || matl.is_diag() {
                continue;
            }
            for r in 0..Matrix22SignedMod8::POSSIBILITIES {
                let matr = Matrix22SignedMod8::from(r);
                if !matr.is_orthogonal() || matr.is_diag() {
                    continue;
                }
                if matl * diag * matr == mat {
                    println!("{} * {} * {} = {}", matl, diag, matr, mat);
                }
            }
        }
    }
}
