// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use smallmatrix4::{
    complex::Complex, matrix33::Matrix33, matrix33bool::Matrix33bool,
    matrix33complex::Matrix33Complex, matrix33signedmod8::Matrix33SignedMod8,
    vector3bool::Vector3bool, vector3signedmod8::Vector3SignedMod8,
};
type R = Matrix33<f64>;
type C = Complex<f64>;
type M = Matrix33Complex<f64>;
fn real_check(a: R, scale: f64) {
    let (mut u, mut s, mut v) = (R::new(), R::new(), R::new());
    assert!(a.svd(&mut u, &mut s, &mut v));
    assert!(s.v11 >= s.v22 && s.v22 >= s.v33 && s.v33 >= 0.0);
    let r = u * R::from_diag(s.v11 / scale, s.v22 / scale, s.v33 / scale) * v;
    for i in 0..3 {
        for j in 0..3 {
            let id = if i == j { 1.0 } else { 0.0 };
            assert!((r.to_rows()[i][j] - a.to_rows()[i][j] / scale).abs() < 1e-12);
            assert!(((u.transpose() * u).to_rows()[i][j] - id).abs() < 1e-12);
            assert!(((v * v.transpose()).to_rows()[i][j] - id).abs() < 1e-12);
            if i != j {
                assert_eq!(s.to_rows()[i][j], 0.0);
            }
        }
    }
}

#[test]
fn exhaustive_real() {
    for mut n in 0..19683 {
        let a = core::array::from_fn(|_| {
            core::array::from_fn(|_| {
                let x = f64::from(n % 3) - 1.0;
                n /= 3;
                x
            })
        });
        real_check(R::from_rows(a), 1.0);
    }
}

#[test]
fn scaled_real() {
    for scale in [1e-150, 1.0, 1e150] {
        real_check(
            R::from_rows(
                [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]].map(|r| r.map(|x| x * scale)),
            ),
            scale,
        );
    }
    let (mut u, mut s, mut v) = (R::identity(), R::identity(), R::identity());
    assert!(!R::from_diag(f64::NAN, 1.0, 1.0).svd(&mut u, &mut s, &mut v));
    assert_eq!(s.to_rows(), R::identity().to_rows());
}

fn complex_check(a: M) {
    let (mut u, mut s, mut v) = (M::new(), M::new(), M::new());
    assert!(a.svd(&mut u, &mut s, &mut v));
    assert!(s.v11.re >= s.v22.re && s.v22.re >= s.v33.re && s.v33.re >= 0.0);
    for i in 0..3 {
        for j in 0..3 {
            let id = if i == j { C::one() } else { C::zero() };
            assert!(((u * s * v).to_rows()[i][j] - a.to_rows()[i][j]).abs() < 1e-11);
            assert!(((u.adjoint() * u).to_rows()[i][j] - id).abs() < 1e-12);
            assert!(((v * v.adjoint()).to_rows()[i][j] - id).abs() < 1e-12);
            assert_eq!(s.to_rows()[i][j].im, 0.0);
            if i != j {
                assert_eq!(s.to_rows()[i][j], C::zero());
            }
        }
    }
}

#[test]
fn complex_cases() {
    complex_check(M::new());
    complex_check(M::identity());
    complex_check(M::from_rows([[C::new(1.0, 2.0); 3]; 3]));
    let mut state = 1234567u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) % 201) as f64 / 100.0 - 1.0
    };
    for _ in 0..10000 {
        complex_check(M::from_rows(core::array::from_fn(|_| {
            core::array::from_fn(|_| C::new(next(), next()))
        })));
    }
}

#[test]
fn binary_exhaustive() {
    for a in 0u16..512 {
        let m = Matrix33bool::from(a);
        let x = m.to_rows();
        assert_eq!(m.transpose().transpose(), m);
        assert_eq!(m * Matrix33bool::identity(), m);
        for b in 0u16..512 {
            let n = Matrix33bool::from(b);
            let y = n.to_rows();
            let expected = core::array::from_fn(|i| {
                core::array::from_fn(|j| (0..3).map(|k| x[i][k] * y[k][j]).sum::<i8>() % 2)
            });
            assert_eq!((m * n).to_rows(), expected);
        }
        for b in 0u16..8 {
            let v = Vector3bool::from(b);
            let y = v.to_array();
            assert_eq!(
                (m * v).to_array(),
                core::array::from_fn(|i| (0..3).map(|k| x[i][k] * y[k]).sum::<i8>() % 2)
            );
        }
    }
}

#[test]
fn modular_cases() {
    let mut state = 123u32;
    let mut next = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        state
    };
    let reduce = |x: i32| ((x + 4).rem_euclid(8) - 4) as i8;
    for _ in 0..10000 {
        let m = Matrix33SignedMod8::from(next());
        let n = Matrix33SignedMod8::from(next());
        let a = m.to_rows();
        let b = n.to_rows();
        assert_eq!(m.transpose().transpose(), m);
        assert_eq!(m * Matrix33SignedMod8::identity(), m);
        assert_eq!(
            (m * n).to_rows(),
            core::array::from_fn(|i| core::array::from_fn(|j| reduce(
                (0..3)
                    .map(|k| i32::from(a[i][k]) * i32::from(b[k][j]))
                    .sum()
            )))
        );
        let v = Vector3SignedMod8::from(next() as u16);
        let x = v.to_array();
        assert_eq!(
            (m * v).to_array(),
            core::array::from_fn(|i| reduce(
                (0..3).map(|k| i32::from(a[i][k]) * i32::from(x[k])).sum()
            ))
        );
    }
}

#[test]
fn f32_real_and_complex() {
    let a = Matrix33::from_diag(3.0_f32, 1.0, 2.0);
    let (mut u, mut s, mut v) = (Matrix33::new(), Matrix33::new(), Matrix33::new());
    assert!(a.svd(&mut u, &mut s, &mut v));
    assert!(((u * s * v).v22 - 1.0).abs() < 1e-5);
    let a = Matrix33Complex::from_diag(
        Complex::new(0.0_f32, 3.0),
        Complex::new(1.0, 0.0),
        Complex::new(2.0, 0.0),
    );
    let (mut u, mut s, mut v) = (
        Matrix33Complex::new(),
        Matrix33Complex::new(),
        Matrix33Complex::new(),
    );
    assert!(a.svd(&mut u, &mut s, &mut v));
    assert!(((u * s * v).v11 - a.v11).abs() < 1e-5);
}
