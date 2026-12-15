// SPDX-License-Identifier: Apache-2.0
use smallmatrix4::{octonion::Octonion as O, pf_svd22::OctonionMatrix22 as Mat};
use core::array::from_fn;

fn e(i: usize) -> O {
    O::from_components(from_fn(|j| if i == j { 1.0 } else { 0.0 }))
}

fn check(a: Mat) {
    let f = a.operator_svd().expect("verified operator SVD");
    let scale = f.singular_values[0].max(f64::MIN_POSITIVE);
    let r = f.reconstruct();
    let m = a.real_operator();
    assert!(f.singular_values.windows(2).all(|s| s[0] >= s[1] && s[1] >= 0.0));
    for chunk in f.singular_values.chunks_exact(4) {
        assert!(chunk.iter().all(|x| *x == chunk[0]));
    }
    for i in 0..16 {
        for j in 0..16 {
            let target = if i == j { 1.0 } else { 0.0 };
            let uu = (0..16).map(|k| f.u[k][i] * f.u[k][j]).sum::<f64>();
            let vv = (0..16).map(|k| f.vt[i][k] * f.vt[j][k]).sum::<f64>();
            assert!((uu - target).abs() < 3e-12 && (vv - target).abs() < 3e-12);
            assert!((r[i][j] - m[i][j]).abs() <= 3e-12 * scale);
        }
    }
    // Both singular-vector identities, evaluated by octonion arithmetic.
    for (k, &s) in f.singular_values.iter().enumerate() {
        let v: [O; 2] = from_fn(|j| O::from_components(from_fn(|i| f.vt[k][8 * j + i])));
        let u: [O; 2] = from_fn(|j| O::from_components(from_fn(|i| f.u[8 * j + i][k])));
        for (i, row) in a.rows.iter().enumerate() {
            let av = row[0] * v[0] + row[1] * v[1];
            let atu = a.rows[0][i].conj() * u[0] + a.rows[1][i].conj() * u[1];
            assert!((av - u[i].scale(s)).norm() <= 6e-12 * scale);
            assert!((atu - v[i].scale(s)).norm() <= 6e-12 * scale);
        }
    }
}

#[test]
fn four_distinct_and_all_zero_patterns() {
    let entries = [e(0), e(1), e(2), e(4).scale(2.0)];
    for mask in 0..16 {
        let [a, b, c, d]: [O; 4] = from_fn(|i| {
            if mask & (1 << i) == 0 { O::from_real(0.0) } else { entries[i] }
        });
        check(Mat::new([[a, b], [c, d]]));
    }
    let a = Mat::new([[entries[0], entries[1]], [entries[2], entries[3]]]);
    let f = a.operator_svd().unwrap();
    for (chunk, s) in f.singular_values.chunks_exact(4).zip(a.operator_singular_values().unwrap()) {
        assert!((chunk[0] - s).abs() < 1e-13);
    }
}

#[test]
fn full_frames_near_degeneracies() {
    let mut seed = 42_u64;
    let mut sample = || O::from_components(from_fn(|_| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 11) as f64 / (1_u64 << 52) as f64 - 1.0
    }));
    for _ in 0..64 {
        let [a, b, c, d] = [sample(), sample(), sample(), sample()];
        let matrix = Mat::new([[a, b], [c, d]]);
        check(matrix);
        let f = matrix.operator_svd().unwrap();
        for (chunk, s) in f.singular_values.chunks_exact(4).zip(matrix.operator_singular_values().unwrap()) {
            assert!((chunk[0] - s).abs() < 1e-10);
        }
        for t in [0.0, 1e-14, 1e-9] {
            check(Mat::new([[a, b], [c, a + b + c + d.scale(t)]]));
            check(Mat::new([[a, b], [a + c.scale(t), b + d.scale(t)]]));
        }
    }
}

#[test]
fn scales_and_nonfinite() {
    for s in [1e-290, 1.0, 1e290] {
        let [a, b, c, d] = [e(0), e(1), e(2), e(4)].map(|x| x.scale(s));
        check(Mat::new([[a, b], [c, d]]));
        check(Mat::new([[a, a], [a, a]]));
        check(Mat::diagonal(b, d));
    }
    for x in [f64::NAN, f64::INFINITY, f64::MAX] {
        let a = O::from_real(x);
        assert!(Mat::new([[a, a], [a, a]]).operator_svd().is_none());
    }
}
