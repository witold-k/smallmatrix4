// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use smallmatrix4::{complex::Complex, matrix22::Matrix2D, matrix22complex::Matrix22Complex};

type C = Complex<f64>;
type M = Matrix22Complex<f64>;

fn entries(m: M) -> [C; 4] {
    [m.v11, m.v12, m.v21, m.v22]
}

fn check(m: M, scale: f64) {
    let (mut u, mut s, mut vh) = (M::new(), M::new(), M::new());
    m.svd(&mut u, &mut s, &mut vh);
    assert!(u.is_unitary(1e-12));
    assert!(vh.is_unitary(1e-12));
    assert_eq!(s.v12, C::zero());
    assert_eq!(s.v21, C::zero());
    assert_eq!(s.v11.im, 0.0);
    assert_eq!(s.v22.im, 0.0);
    assert!(s.v22.re >= 0.0 && s.v11.re / scale + 1e-12 >= s.v22.re / scale);
    let normalized = M::from_diag(s.v11.div_real(scale), s.v22.div_real(scale));
    for (actual, expected) in entries(u * normalized * vh).into_iter().zip(entries(m)) {
        assert!((actual - expected.div_real(scale)).abs() < 1e-12);
    }
}

#[test]
fn complex_arithmetic() {
    let a = C::new(2.0, 3.0);
    let b = C::new(-1.0, 4.0);
    assert_eq!(a + b, C::new(1.0, 7.0));
    assert_eq!(a - b, C::new(3.0, -1.0));
    assert_eq!(a * b, C::new(-14.0, 5.0));
    assert!(((a / b) * b - a).abs() < 1e-12);
    assert_eq!(a.conj(), C::new(2.0, -3.0));
    assert!((C::from_polar(a.abs(), a.arg()) - a).abs() < 1e-12);
}

#[test]
fn exhaustive_complex_svd() {
    for mut code in 0..6561 {
        let mut values = [0.0; 8];
        for value in &mut values {
            *value = f64::from(code % 3) - 1.0;
            code /= 3;
        }
        let [a, b, c, d, e, f, g, h] = values;
        check(
            M::from_elements(C::new(a, b), C::new(c, d), C::new(e, f), C::new(g, h)),
            1.0,
        );
    }
}

#[test]
fn scaled_complex_svd() {
    for scale in [1e-150, 1.0, 1e150] {
        check(
            M::from_elements(
                C::new(2.0, 1.0).scale(scale),
                C::new(-1.0, 3.0).scale(scale),
                C::new(4.0, -2.0).scale(scale),
                C::new(1.0, 1.0).scale(scale),
            ),
            scale,
        );
    }
    let m = M::from_diag(C::new(0.0, 1.0), C::new(0.0, 1e-14));
    let (mut u, mut s, mut vh) = (M::new(), M::new(), M::new());
    m.svd(&mut u, &mut s, &mut vh);
    assert!((s.v22.re / 1e-14 - 1.0).abs() < 1e-12);
}

#[test]
fn real_svd_via_complex_matches_real_and_complex() {
    for a in -2..=2 {
        for b in -2..=2 {
            for c in -2..=2 {
                for d in -2..=2 {
                    let (a, b, c, d) = (f64::from(a), f64::from(b), f64::from(c), f64::from(d));
                    let m = Matrix2D::from_elements(a, b, c, d);
                    let (mut u, mut s, mut vt) =
                        (Matrix2D::new(), Matrix2D::new(), Matrix2D::new());
                    m.svd_via_complex(&mut u, &mut s, &mut vt);
                    let r = u * s * vt;
                    for error in [r.v11 - a, r.v12 - b, r.v21 - c, r.v22 - d] {
                        assert!(error.abs() < 1e-12);
                    }
                    let (mut u0, mut s0, mut vt0) =
                        (Matrix2D::new(), Matrix2D::new(), Matrix2D::new());
                    m.svd(&mut u0, &mut s0, &mut vt0);
                    let cm = M::from_elements(
                        C::new(a, 0.0),
                        C::new(b, 0.0),
                        C::new(c, 0.0),
                        C::new(d, 0.0),
                    );
                    let (mut cu, mut cs, mut cv) = (M::new(), M::new(), M::new());
                    cm.svd(&mut cu, &mut cs, &mut cv);
                    assert!((s.v11 - s0.v11).abs() < 1e-12);
                    assert!((s.v22 - s0.v22).abs() < 1e-12);
                    assert!((s.v11 - cs.v11.re).abs() < 1e-12);
                    assert!((s.v22 - cs.v22.re).abs() < 1e-12);
                }
            }
        }
    }
}

#[test]
fn complex_f32() {
    let m = Matrix22Complex::from_diag(Complex::new(0.0_f32, 2.0), Complex::new(-1.0, 0.0));
    let (mut u, mut s, mut vh) = (
        Matrix22Complex::new(),
        Matrix22Complex::new(),
        Matrix22Complex::new(),
    );
    m.svd(&mut u, &mut s, &mut vh);
    assert!(u.is_unitary(1e-5));
    assert!(vh.is_unitary(1e-5));
    let r = u * s * vh - m;
    for z in [r.v11, r.v12, r.v21, r.v22] {
        assert!(z.abs() < 1e-5);
    }
}
