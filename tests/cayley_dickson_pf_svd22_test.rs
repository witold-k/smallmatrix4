// SPDX-License-Identifier: Apache-2.0
use smallmatrix4::{
    cayley_dickson::CayleyDickson as Cd,
    cayley_dickson_pf_svd22::CayleyDicksonMatrix22 as Mat,
    cayley_dickson_phase::CayleyDicksonPhases as Phases,
    matrix22generic::Matrix22,
    sedenion::Sedenion,
    octonion::Octonion,
};

fn samples<const N: usize>(seed: &mut u64) -> Cd<N> {
    Cd::from_components(core::array::from_fn(|_| {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((*seed >> 11) as f64) / (1_u64 << 53) as f64 * 2.0 - 1.0
    }))
}

fn close<const N: usize>(a: Cd<N>, b: Cd<N>, tolerance: f64) {
    let residual = (a - b).norm();
    assert!(residual <= tolerance, "N={N}, residual={residual}, bound={tolerance}");
}

fn phase_checks<const N: usize>() {
    let mut seed = 26;
    for _ in 0..12 {
        let x = samples::<N>(&mut seed);
        let y = samples::<N>(&mut seed);
        let target = Cd::from_real(x.norm());
        let left = Phases::for_left(x).unwrap();
        let right = Phases::for_right(x).unwrap();
        let tol = 2e-12 * x.norm().max(y.norm());
        close(left.reduce_left(x), target, tol);
        close(right.reduce_right(x), target, tol);
        close(left.restore_left(left.reduce_left(y)), y, tol);
        close(right.restore_right(right.reduce_right(y)), y, tol);
        assert!((left.reduce_left(y).norm() - y.norm()).abs() <= tol);
        assert!((right.reduce_right(y).norm() - y.norm()).abs() <= tol);
        if N >= 16 {
            assert!(left.step_count() <= N / 2 - 1);
            assert_eq!(left.scalar_factor_count(), left.step_count() * 48);
        }
    }
}

fn expansion_checks<const N: usize>() {
    let mut seed = 17;
    let x = samples::<N>(&mut seed);
    let y = samples::<N>(&mut seed);
    let phases = Phases::for_left(x).unwrap();
    let right = Phases::for_right(x).unwrap();
    let factors = phases.expanded_left_factors();
    let right_factors = right.expanded_right_factors();
    assert_eq!(factors.len(), phases.scalar_factor_count());
    let tol = 3e-12 * y.norm();
    let mut l = y;
    for p in &factors {
        assert!((p.norm() - 1.0).abs() <= 1e-14);
        let next = *p * l;
        close(p.conj() * next, l, tol);
        assert!((next.norm() - l.norm()).abs() <= tol);
        l = next;
    }
    close(l, phases.reduce_left(y), tol);
    for p in factors.iter().rev() {
        l = p.conj() * l;
    }
    close(l, y, tol);
    let r = right_factors.iter().fold(y, |v, p| v * *p);
    close(r, right.reduce_right(y), tol);
    close(right_factors.iter().rev().fold(r, |v, p| v * p.conj()), y, tol);
}

fn matrix_check<const N: usize>(a: Mat<N>) {
    let scale = a.rows.iter().flatten().flat_map(|x| x.components()).map(|x| x.abs()).fold(0.0, f64::max);
    let scale = if scale == 0.0 { 1.0 } else { scale };
    let f = a.pf_svd().expect("finite PF-SVD");
    let r = f.reconstruct().div_real(scale);
    let a = a.div_real(scale);
    let tol = 3e-12 * a.frobenius_norm().max(1.0);
    for (r, a) in r.rows.into_iter().flatten().zip(a.rows.into_iter().flatten()) {
        close(r, a, tol);
    }
    let [s1, s2] = f.singular_values;
    assert!(s1 >= s2 && s2 >= 0.0);
    assert!(((s1 / scale).hypot(s2 / scale) - a.frobenius_norm()).abs() <= tol);
    for u in [f.u, f.vh] {
        let e = u.adjoint() * u - Matrix22::identity();
        assert!([e.v11, e.v12, e.v21, e.v22].into_iter().all(|x| x.abs() <= 1e-12));
    }
}

fn matrix_checks<const N: usize>() {
    let mut seed = 57;
    let z = Cd::<N>::from_real(0.0);
    let o = Cd::<N>::from_real(1.0);
    matrix_check(Mat::new(z, z, z, z));
    matrix_check(Mat::<N>::identity());
    let x = samples::<N>(&mut seed);
    let y = samples::<N>(&mut seed);
    matrix_check(Mat::new(z, x, z, y));
    matrix_check(Mat::new(x, z, y, z));
    matrix_check(Mat::new(x, x, y, y));
    matrix_check(Mat::new(z, y, x, z));
    matrix_check(Mat::new(o, o, o, o + o.scale(1e-14)));
    for _ in 0..16 {
        let a = Mat::new(samples(&mut seed), samples(&mut seed), samples(&mut seed), samples::<N>(&mut seed));
        for scale in [1.0, 1e-290, 1e290] {
            matrix_check(a.scale(scale));
        }
    }
}

#[test]
fn dimensions_and_phases() {
    phase_checks::<1>();
    phase_checks::<2>();
    phase_checks::<4>();
    phase_checks::<8>();
    phase_checks::<16>();
    phase_checks::<32>();
    phase_checks::<64>();
    phase_checks::<128>();
    phase_checks::<256>();
    phase_checks::<1024>();
}

#[test]
fn explicit_scalar_expansions() {
    expansion_checks::<1>();
    expansion_checks::<8>();
    expansion_checks::<16>();
    expansion_checks::<32>();
    expansion_checks::<64>();
}

#[test]
fn pf_svd_all_dimensions() {
    matrix_checks::<1>();
    matrix_checks::<2>();
    matrix_checks::<4>();
    matrix_checks::<8>();
    matrix_checks::<16>();
    matrix_checks::<32>();
    matrix_checks::<64>();
    matrix_checks::<128>();
    matrix_checks::<256>();
    matrix_checks::<1024>();
}

#[test]
fn multiplication_matches_specialized_algebras() {
    let mut seed = 42;
    for _ in 0..8 {
        let a = samples::<8>(&mut seed);
        let b = samples::<8>(&mut seed);
        close(a * b, Cd::from_components(
            (Octonion::from_components(*a.components()) * Octonion::from_components(*b.components())).components(),
        ), 1e-13);
        let a = samples::<16>(&mut seed);
        let b = samples::<16>(&mut seed);
        close(a * b, Cd::from_components(
            (Sedenion::from_components(*a.components()) * Sedenion::from_components(*b.components())).components(),
        ), 1e-13);
        close((a * b).conj(), b.conj() * a.conj(), 1e-13);
    }
}

#[test]
fn basis_and_zero_divisors() {
    for i in 1..64 {
        let e = Cd::<64>::basis(i);
        assert_eq!(e * e, Cd::from_real(-1.0));
        let mut seed = 13;
        let x = samples::<64>(&mut seed);
        close(e * (e * x), -x, 0.0);
        close((x * e) * e, -x, 0.0);
    }
    for i in 0..32 {
        let x = Cd::<32>::basis(i).scale(-3.0);
        let p = Phases::for_left(x).unwrap();
        let q = Phases::for_right(x).unwrap();
        close(p.reduce_left(x), Cd::from_real(3.0), 1e-14);
        close(q.reduce_right(x), Cd::from_real(3.0), 1e-14);
    }
    let x = Cd::<32>::basis(3) + Cd::basis(10);
    let y = Cd::<32>::basis(6) - Cd::basis(15);
    assert_eq!(x * y, Cd::from_real(0.0));
    matrix_check(Mat::new(x, y, y, x));
}

#[test]
fn real_embedding_and_nonfinite() {
    let a = Matrix22::new(-2.0, 3.0, 4.0, 1.0);
    let expected = a.svd().unwrap();
    let f = Mat::new(Cd::<32>::from_real(a.v11), Cd::from_real(a.v12),
                     Cd::from_real(a.v21), Cd::from_real(a.v22)).pf_svd().unwrap();
    for (x, y) in f.singular_values.into_iter().zip(expected.singular_values) {
        assert!((x - y).abs() < 1e-12);
    }
    assert!(Phases::for_left(Cd::<16>::from_real(f64::NAN)).is_none());
    assert!(Mat::diagonal(Cd::<16>::from_real(f64::INFINITY), Cd::from_real(1.0)).pf_svd().is_none());
}

#[test]
#[should_panic(expected = "power of two")]
fn rejects_invalid_dimension() {
    let _ = Cd::<3>::from_real(0.0);
}
