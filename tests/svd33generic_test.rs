use smallmatrix4::{
    matrix33generic::Matrix33,
    quaternion::Quaternion,
    scalar::{Ring, SvdScalar},
};

type Q = Quaternion<f64>;

fn check<T: SvdScalar>(a: Matrix33<T>, tolerance: f64) -> [f64; 3] {
    let s = a.svd().expect("analytical SVD");
    let values = s.singular_values.map(Into::<f64>::into);
    assert!(values[0] >= values[1] && values[1] >= values[2] && values[2] >= 0.0);
    let d = Matrix33::diagonal(s.singular_values.map(T::from_real));
    let identity = Matrix33::identity();
    for error in [
        s.u * d * s.vh - a,
        s.u.adjoint() * s.u - identity,
        s.u * s.u.adjoint() - identity,
        s.vh * s.vh.adjoint() - identity,
        s.vh.adjoint() * s.vh - identity,
    ] {
        for x in error.rows.into_iter().flatten() {
            assert!(Into::<f64>::into(x.norm()) < tolerance);
        }
    }
    values
}

#[test]
fn known_quaternion_spectra() {
    let i = Q::new(0.0, 1.0, 0.0, 0.0);
    let j = Q::new(0.0, 0.0, 1.0, 0.0);
    let k = Q::new(0.0, 0.0, 0.0, 1.0);
    let c = 0.6;
    let s = 0.8;
    let u = Matrix33::new([
        [Q::from_real(c), i.scale_real(s), Q::zero()],
        [i.scale_real(s), Q::from_real(c), Q::zero()],
        [Q::zero(), Q::zero(), j],
    ]);
    let v = Matrix33::new([
        [k, Q::zero(), Q::zero()],
        [Q::zero(), Q::from_real(c), j.scale_real(s)],
        [Q::zero(), j.scale_real(s), Q::from_real(c)],
    ]);
    for expected in [[5.0, 3.0, 1.0], [5.0, 5.0, 1.0], [5.0, 1.0, 1.0],
        [2.0; 3], [5.0, 1.0, 0.0], [5.0, 0.0, 0.0], [0.0; 3]] {
        let a = u * Matrix33::diagonal(expected.map(Q::from_real)) * v.adjoint();
        let actual = check(a, 1e-10);
        for (x, y) in actual.into_iter().zip(expected) {
            assert!((x - y).abs() < 1e-10);
        }
    }
}

#[test]
fn dense_quaternion_matrices() {
    let mut state = 123456789u64;
    let mut component = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) % 17) as f64 - 8.0
    };
    for _ in 0..4096 {
        let a = Matrix33::new(core::array::from_fn(|_| core::array::from_fn(|_| {
            Q::new(component(), component(), component(), component())
        })));
        check(a, 1e-9);
    }
}

#[test]
fn real_and_complex() {
    use smallmatrix4::complex::Complex;
    let a = [[1.0_f64, 2.0, 3.0], [4.0, 5.0, 6.0], [7.0, 8.0, 9.0]];
    check(Matrix33::new(a), 1e-10);
    check(Matrix33::new(a.map(|r| r.map(|x| Complex::new(x, 1.0 - x)))), 1e-10);
    check(Matrix33::new(a.map(|r| r.map(|x| x as f32))), 1e-3);
}
