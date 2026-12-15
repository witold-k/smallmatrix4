use smallmatrix4::{
    matrix22generic::Matrix22,
    quaternion::Quaternion,
    scalar::{NormedRing, Ring, SvdScalar},
};
type Q = Quaternion<f64>;
fn check(a: Matrix22<Q>) {
    let s = a.svd().expect("SVD");
    assert!(s.singular_values[0] >= s.singular_values[1]);
    assert!(s.singular_values[1] >= 0.0);
    let d = Matrix22::diagonal(
        Q::from_real(s.singular_values[0]),
        Q::from_real(s.singular_values[1]),
    );
    for e in [
        s.u * d * s.vh - a,
        s.u.adjoint() * s.u - Matrix22::identity(),
        s.vh * s.vh.adjoint() - Matrix22::identity(),
    ] {
        for x in [e.v11, e.v12, e.v21, e.v22] {
            assert!(x.norm() < 1e-10);
        }
    }
}
#[test]
fn quaternion_svd() {
    let i = Q::new(0., 1., 0., 0.);
    let j = Q::new(0., 0., 1., 0.);
    let k = Q::new(0., 0., 0., 1.);
    assert_eq!(i * j, k);
    assert_eq!(j * i, -k);
    check(Matrix22::zero());
    check(Matrix22::identity());
    check(Matrix22::new(i, j, k, Q::one()));
    check(Matrix22::new(i, i, j, j));
    let a = [Q::zero(), Q::one(), i, j, k, -i, -j, -k];
    for &w in &a {
        for &x in &a {
            for &y in &a {
                for &z in &a {
                    check(Matrix22::new(w, x, y, z));
                }
            }
        }
    }
}
#[test]
fn real_and_complex() {
    use smallmatrix4::complex::Complex;
    let a = Matrix22::new(3.0f64, 0., 0., -2.);
    assert_eq!(a.svd().unwrap().singular_values, [3., 2.]);
    let a = Matrix22::new(0.0f32, 1., 2., 0.);
    assert_eq!(a.svd().unwrap().singular_values, [2., 1.]);
    let i = Complex::new(0.0f64, 1.);
    let a = Matrix22::new(i, i, Complex::one(), -i);
    let s = a.svd().unwrap();
    let e =
        s.u * Matrix22::diagonal(
            Complex::from_real(s.singular_values[0]),
            Complex::from_real(s.singular_values[1]),
        ) * s.vh
            - a;
    assert!(e.v11.norm() + e.v12.norm() + e.v21.norm() + e.v22.norm() < 1e-12);
}
