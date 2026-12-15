// SPDX-License-Identifier: Apache-2.0
use smallmatrix4::{
    matrix22generic::Matrix22,
    octonion::Octonion,
    pf_svd22::OctonionMatrix22,
    sedenion::Sedenion as S,
    sedenion_pf_svd22::{SedenionIsometricPfSvd22, SedenionMatrix22 as M, SedenionPhaseFactoredSvd22},
};

const TOL: f64 = 1e-11;

fn e(n: usize) -> S {
    S::from_components(core::array::from_fn(|i| f64::from(u8::from(i == n))))
}

fn close(a: M, b: M, tolerance: f64) {
    for (a, b) in a.rows.into_iter().flatten().zip(b.rows.into_iter().flatten()) {
        assert!((a - b).norm() <= tolerance, "{a:?} != {b:?}");
    }
}

fn unitary(m: M) {
    close(m.adjoint() * m, M::identity(), TOL);
    close(m * m.adjoint(), M::identity(), TOL);
}

fn check_scaled(a: M, scale: f64) -> [f64; 2] {
    let six = a.pf_svd().expect("verified compact PF-SVD");
    let seven = a.pf_svd_isometric().expect("verified isometric PF-SVD");
    assert_eq!(six.singular_values, seven.singular_values);
    for f in [six.d1, six.j, six.k, six.l, six.e1, seven.f1, seven.k] {
        unitary(f);
    }
    let values = six.singular_values.map(|s| s / scale);
    assert!(values[0].is_finite() && values[0] >= values[1] && values[1] >= 0.0);
    let scaled = a.div_real(scale);
    close(
        SedenionPhaseFactoredSvd22 { singular_values: values, ..six }.reconstruct(),
        scaled,
        TOL,
    );
    close(
        SedenionIsometricPfSvd22 { singular_values: values, ..seven }.reconstruct(),
        scaled,
        TOL,
    );
    assert!((values[0].hypot(values[1]) - scaled.frobenius_norm()).abs() <= TOL);
    values
}

fn generator(seed: u64) -> impl FnMut() -> S {
    let mut state = seed;
    move || {
        S::from_components(core::array::from_fn(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            2.0 * (state >> 11) as f64 / (1_u64 << 53) as f64 - 1.0
        }))
    }
}

#[test]
fn arithmetic_and_zero_divisors() {
    let x = e(1) + e(10);
    let y = e(4) - e(15);
    assert_eq!(x * y, S::from_real(0.0));
    assert_ne!(x, S::from_real(0.0));
    assert_ne!(y, S::from_real(0.0));
    assert_ne!(x.conj() * (x * y), (x.conj() * x) * y);
    let components = core::array::from_fn(|i| i as f64 - 8.0);
    let c = S::from_components(components);
    assert_eq!(c.components(), components);
    assert_eq!(c.conj().conj(), c);
    assert_eq!((x * c).conj(), c.conj() * x.conj());
    for i in 1..16 {
        assert_eq!(e(i) * e(i), -e(0));
    }

    // The real left-action operator has a kernel even though the
    // phase-factored diagonal value is strictly positive.
    let values = check_scaled(M::diagonal(x, S::from_real(0.0)), 1.0);
    assert!((values[0] - 2.0_f64.sqrt()).abs() < TOL);
    assert_eq!(values[1], 0.0);
}

#[test]
fn phase_isometries() {
    let mut next = generator(6);
    let z = S::from_real(0.0);
    let inputs = [z, e(8), e(1) + e(10), e(2) + e(4) + e(11), next(), next()];
    for x in inputs {
        let [p, q] = x.left_phases().unwrap();
        let [r, s] = x.right_phases().unwrap();
        assert!((q.conj() * (p.conj() * x) - S::from_real(x.norm())).norm() < TOL);
        assert!(((x * r.conj()) * s.conj() - S::from_real(x.norm())).norm() < TOL);
        for f in [p, q, r, s] {
            for i in 0..16 {
                let v = e(i);
                assert!((f.conj() * (f * v) - v).norm() < TOL);
                assert!(((v * f) * f.conj() - v).norm() < TOL);
                for j in 0..16 {
                    let expected = if i == j { 1.0 } else { 0.0 };
                    assert!(((f * v).dot(f * e(j)) - expected).abs() < TOL);
                    assert!(((v * f).dot(e(j) * f) - expected).abs() < TOL);
                }
            }
        }
    }
}

#[test]
fn matrix_entry_isometries() {
    let mut next = generator(42);
    let a = M::new([[next(), next()], [next(), next()]]);
    let s = a.pf_svd_isometric().unwrap();
    // Test the Gram matrix of each real 64-dimensional action, not merely
    // its algebraic unitarity on the 2x2 sedenionic identity.
    let basis: [M; 64] = core::array::from_fn(|n| {
        let mut m = M::diagonal(S::from_real(0.0), S::from_real(0.0));
        m.rows[(n / 16) / 2][(n / 16) % 2] = e(n % 16);
        m
    });
    let dot = |a: M, b: M| {
        a.rows.into_iter().flatten().zip(b.rows.into_iter().flatten())
            .map(|(x, y)| x.dot(y)).sum::<f64>()
    };
    for (f, right) in [(s.d1, false), (s.j, false), (s.f1, false), (s.k, false),
                       (s.l, true), (s.e1, true)] {
        let transformed = basis.map(|b| if right { b * f } else { f * b });
        for (i, &v) in transformed.iter().enumerate() {
            let restored = if right { v * f.adjoint() } else { f.adjoint() * v };
            close(restored, basis[i], TOL);
            for (j, &w) in transformed.iter().enumerate() {
                let expected = if i == j { 1.0 } else { 0.0 };
                assert!((dot(v, w) - expected).abs() < TOL);
            }
        }
    }
}

#[test]
fn structured_and_dense() {
    let z = S::from_real(0.0);
    let x = e(1) + e(10);
    let y = e(4) - e(15);
    let mut next = generator(123456);
    for a in [
        M::diagonal(z, z),
        M::identity(),
        M::diagonal(x, y),
        M::new([[z, x], [z, y]]),
        M::new([[x, z], [y, z]]),
        M::new([[x, y], [x, y]]),
        M::new([[x, y], [y, x]]),
        M::new([[e(8), e(9)], [e(10), e(11)]]),
        M::new([[e(1), z], [z, e(10)]]),
    ] {
        check_scaled(a, 1.0);
    }
    let values = check_scaled(M::new([[x, y], [x, y]]), 1.0);
    assert_eq!(values[1], 0.0);
    for _ in 0..4096 {
        check_scaled(M::new([[next(), next()], [next(), next()]]), 1.0);
    }
}

#[test]
fn real_and_octonionic_subalgebras() {
    for r in [
        [[3.0, 0.0], [0.0, -2.0]],
        [[1.0, 2.0], [3.0, 4.0]],
        [[0.0, 2.0], [0.0, 3.0]],
        [[1.0, 1.0], [1.0, 1.0]],
    ] {
        let a = M::new(r.map(|row| row.map(S::from_real)));
        let expected = Matrix22::new(r[0][0], r[0][1], r[1][0], r[1][1])
            .svd().unwrap().singular_values;
        let actual = check_scaled(a, 1.0);
        for (a, b) in actual.into_iter().zip(expected) {
            assert!((a - b).abs() <= TOL);
        }
    }
    let mut next = generator(73);
    for _ in 0..256 {
        let a = M::new(core::array::from_fn(|_| {
            core::array::from_fn(|_| S::new(next().a, Octonion::from_real(0.0)))
        }));
        let oct = OctonionMatrix22::new(a.rows.map(|row| row.map(|x| x.a)));
        let expected = oct.pf_svd().unwrap().singular_values;
        for (x, y) in check_scaled(a, 1.0).into_iter().zip(expected) {
            assert!((x - y).abs() <= TOL);
        }
    }
}

#[test]
fn extreme_scales_and_nonfinite() {
    let a = M::new([[e(1) + e(10), e(11)], [e(3), e(4) - e(15)]]);
    let expected = check_scaled(a, 1.0);
    for scale in [1e-300, 1e-150, 1e150, 1e300] {
        for (x, y) in check_scaled(a.scale(scale), scale).into_iter().zip(expected) {
            assert!((x - y).abs() <= TOL);
        }
    }
    let tiny = f64::from_bits(1);
    let a = M::diagonal(S::from_real(tiny), S::from_real(tiny));
    assert_eq!(check_scaled(a, tiny), [1.0, 1.0]);
    let a = M::diagonal(S::from_real(f64::MAX), S::from_real(0.0));
    assert_eq!(check_scaled(a, f64::MAX), [1.0, 0.0]);
    for a in [
        M::diagonal(S::from_real(f64::NAN), S::from_real(1.0)),
        M::diagonal(S::from_real(f64::INFINITY), S::from_real(1.0)),
        M::new([[S::from_real(f64::MAX); 2]; 2]),
    ] {
        assert!(a.pf_svd().is_none());
        assert!(a.pf_svd_isometric().is_none());
    }
}

#[test]
fn small_first_column_and_rank_deficiency() {
    let z = S::from_real(0.0);
    let x = e(1) + e(10);
    for scale in [1e-12, 1e-100, 1e-300, f64::from_bits(1), 0.0] {
        check_scaled(M::new([[x.scale(scale), e(6)], [e(4).scale(scale), e(12)]]), 1.0);
        check_scaled(M::new([[x, x.scale(scale)], [z, e(8).scale(scale)]]), 1.0);
    }
}
