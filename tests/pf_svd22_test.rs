use smallmatrix4::{octonion::Octonion as O, pf_svd22::OctonionMatrix22 as M};

fn e(n: usize) -> O {
    O::from_components(core::array::from_fn(|i| if i == n { 1.0 } else { 0.0 }))
}
fn close(a: M, b: M, tol: f64) {
    for i in 0..2 {
        for j in 0..2 {
            assert!((a.rows[i][j]-b.rows[i][j]).norm() <= tol);
        }
    }
}
fn check(a: M) {
    let s = a.pf_svd().expect("verified PF-SVD");
    assert!(s.singular_values[0] >= s.singular_values[1]);
    assert!(s.singular_values[1] >= 0.0);
    close(a,s.reconstruct(),1e-10);
    let id = M::diagonal(e(0),e(0));
    for f in [s.d,s.u,s.vh] {
        close(f*f.adjoint(),id,1e-12);
        close(f.adjoint()*f,id,1e-12);
    }
    let gram = a.adjoint()*a;
    let p = gram.rows[0][0].components()[0];
    let q = gram.rows[1][1].components()[0];
    let z = gram.rows[0][1].norm();
    let reduced = s.d.adjoint()*a;
    close(reduced.adjoint()*reduced,gram,1e-10);
    let discriminant = (p-q).hypot(2.0*z);
    for (actual, expected) in s.singular_values.into_iter().zip([
        (p+q+discriminant)/2.0, (p+q-discriminant)/2.0
    ]) {
        assert!((actual*actual-expected).abs() < 1e-9);
    }
    let energy: f64 = a.rows.into_iter().flatten().map(|x| x.norm().powi(2)).sum();
    assert!((energy-s.singular_values.iter().map(|x| x*x).sum::<f64>()).abs() < 1e-9);
}
#[test]
fn algebra() {
    assert_ne!((e(1)*e(2))*e(4),e(1)*(e(2)*e(4)));
    for i in 1..8 {
        assert_eq!(e(i)*e(i),-e(0));
        for j in 1..8 {
            assert_eq!((e(i)*e(i))*e(j),e(i)*(e(i)*e(j)));
        }
    }
}
#[test]
fn degenerate_and_dense() {
    let z = O::from_real(0.0);
    for a in [M::diagonal(z,z),M::diagonal(e(1),e(4)),
        M::new([[z,e(3)],[z,e(7)]]), M::new([[e(1),e(1)],[e(4),e(4)]]),
        M::new([[e(1),e(2)],[e(4),e(7)]])] { check(a); }
    let mut state = 17_u64;
    let mut next = || O::from_components(core::array::from_fn(|_| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) % 17) as f64 - 8.0
    }));
    for _ in 0..4096 { check(M::new([[next(),next()],[next(),next()]])); }
}
