// SPDX-License-Identifier: Apache-2.0
use smallmatrix4::{
    block_sign::{rational_sign, BlockSign, SignError::*},
    matrix22generic::Matrix22 as M,
};

#[test]
fn noncommuting_blocks_and_two_levels() {
    let a = M::diagonal(2., 1.);
    let b = M::new(0., 2., 2., 0.);
    assert_ne!(a * b, b * a);
    let g = M::new(a, b, b, a);
    let s = g.block_sign().unwrap();
    let t = 1. / 17_f64.sqrt();
    assert!((s.v11.v11 - t).abs() < 2e-15);
    assert!((s.v12.v12 - 4. * t).abs() < 2e-15);
    assert_eq!(s.v11.v12, 0.);
    assert_eq!(s.v22, s.v11);
    assert_eq!(s.v12, s.v21);
    let h = M::new(g, M::identity(), M::identity(), g);
    let y = h.block_sign().unwrap();
    let e = y * y - M::identity();
    for x in [e, y * h - h * y] {
        for p in [x.v11, x.v12, x.v21, x.v22] {
            for q in [p.v11, p.v12, p.v21, p.v22] {
                assert!([q.v11, q.v12, q.v21, q.v22].iter().all(|v| v.abs() < 1e-14));
            }
        }
    }
}

#[test]
fn limits_and_rejections() {
    let i = M::<f64>::identity();
    for v in [f64::MAX, 1e-310, f64::from_bits(1)] {
        assert_eq!(M::diagonal(-v, -v).block_sign(), Ok(-i));
        assert_eq!(M::diagonal(v, v).block_sign(), Ok(i));
    }
    assert_eq!(M::diagonal(i, -i).block_sign(), Err(UnsupportedStructure));
    assert_eq!(M::new(i, i, i, i).block_sign(), Err(UnresolvedZero));
    assert_eq!(M::new(1., 2., 0., 1.).block_sign(), Err(NotSymmetric));
    assert_eq!(M::diagonal(f64::NAN, 1.).block_sign(), Err(NonFinite));
    assert_eq!(rational_sign(&[[1.]], 0., 1., 16), Err(InvalidParameters));
    assert_eq!(rational_sign(&[[1.]], 1., 1., 0), Err(InvalidParameters));
    assert_eq!(
        rational_sign(&[[1., 0.], [1., 1.]], 0.1, 2., 4),
        Err(NotSymmetric)
    );
    assert_eq!(
        rational_sign(&[[f64::INFINITY]], 0.1, 2., 4),
        Err(NonFinite)
    );
    assert!((rational_sign(&[[-1.]], 1., 1., 8).unwrap()[0][0] + 1.).abs() < 1e-14);
}

fn sample<const N: usize>(gap: f64, terms: usize, seed: &mut u64) -> f64 {
    // Construct Q by a deterministic sequence of plane rotations.
    let mut q = [[0.; N]; N];
    for (i, row) in q.iter_mut().enumerate() {
        row[i] = 1.;
    }
    for i in 0..N {
        for j in i + 1..N {
            *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let (s, c) =
                ((*seed >> 11) as f64 * std::f64::consts::TAU / (1_u64 << 53) as f64).sin_cos();
            for row in &mut q {
                (row[i], row[j]) = (c * row[i] - s * row[j], s * row[i] + c * row[j]);
            }
        }
    }
    let mut a = [[0.; N]; N];
    let mut expected = a;
    for i in 0..N {
        for j in 0..N {
            for k in 0..N {
                let sign = if k % 2 == 0 { 1. } else { -1. };
                let value = sign * q[i][k] * q[j][k];
                expected[i][j] += value;
                a[i][j] += value * gap.powf(k as f64 / (N - 1) as f64);
            }
        }
    }
    let y = rational_sign(&a, gap, 1., terms).unwrap();
    y.iter()
        .flatten()
        .zip(expected.iter().flatten())
        .map(|(x, r)| (x - r).powi(2))
        .sum::<f64>()
        .sqrt()
}
#[test]
fn known_dense_spectra() {
    let mut seed = 42;
    assert!(sample::<5>(0.1, 16, &mut seed) < 1e-12);
    for gap in [0.1, 0.01, 0.001, 0.0001] {
        for terms in [12, 16, 24, 32] {
            let mut state = seed;
            let worst = (0..10)
                .map(|_| sample::<32>(gap, terms, &mut state))
                .fold(0., f64::max);
            println!("gap={gap} terms={terms} max Frobenius error={worst:.3e}");
            if terms == 32 {
                assert!(worst < 1e-10);
            }
        }
    }
}
