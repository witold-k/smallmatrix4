// SPDX-License-Identifier: Apache-2.0
use smallmatrix4::{octonion::Octonion as O, pf_svd22::OctonionMatrix22 as M};
use std::array::from_fn;

const DIM: usize = 16;
type RealMatrix = [[f64; DIM]; DIM];

fn e(n: usize) -> O {
    O::from_components(from_fn(|i| if i == n { 1.0 } else { 0.0 }))
}

#[test]
fn four_distinct_values() {
    let a = M::new([[e(0), e(1)], [e(2), e(4).scale(2.0)]]);
    let actual = a.operator_singular_values().unwrap();
    let expected = [
        45.0_f64.sqrt(),
        13.0_f64.sqrt(),
        -13.0_f64.sqrt(),
        -45.0_f64.sqrt(),
    ]
    .map(|x| ((7.0 + x) / 2.0).sqrt());
    for (a, b) in actual.into_iter().zip(expected) {
        assert!((a - b).abs() < 1e-12);
    }
}

#[test]
fn degeneracies() {
    let z = O::from_real(0.0);
    assert_eq!(
        M::diagonal(z, z).operator_singular_values().unwrap(),
        [0.0; 4]
    );
    assert_eq!(
        M::diagonal(e(1), e(4).scale(2.0))
            .operator_singular_values()
            .unwrap(),
        [2.0, 2.0, 1.0, 1.0]
    );
    let a = M::new([[e(0), e(0)], [e(0), e(0)]]);
    let s = a.operator_singular_values().unwrap();
    for (a, b) in s.into_iter().zip([2.0, 2.0, 0.0, 0.0]) {
        assert!((a - b).abs() < 1e-12);
    }
}

// Build the real operator by applying it to each coordinate basis vector
// of O^2. The reference does not use the quartic formula or its invariants.
fn real_operator(a: M) -> RealMatrix {
    let columns: RealMatrix = from_fn(|j| {
        let block = j / 8;
        let basis = e(j % 8);
        let top = (a.rows[0][block] * basis).components();
        let bottom = (a.rows[1][block] * basis).components();
        from_fn(|i| if i < 8 { top[i] } else { bottom[i - 8] })
    });
    from_fn(|i| from_fn(|j| columns[j][i]))
}

fn gram(a: &RealMatrix) -> RealMatrix {
    from_fn(|i| from_fn(|j| a.iter().map(|row| row[i] * row[j]).sum()))
}

fn multiply(a: &RealMatrix, b: &RealMatrix) -> RealMatrix {
    from_fn(|i| from_fn(|j| (0..DIM).map(|k| a[i][k] * b[k][j]).sum()))
}

fn trace(a: &RealMatrix) -> f64 {
    a.iter().enumerate().map(|(i, row)| row[i]).sum()
}

// Certify both the candidate eigenvalues and their multiplicities:
// 1. The symmetric matrix G must satisfy the polynomial with those roots.
// 2. The first four power sums must agree, counting each root four times.
//
// In exact arithmetic the spectral theorem and the invertibility of the
// Vandermonde matrix on the distinct roots imply equality of the spectra.
// Floating-point residuals are numerical evidence, not an exact proof.
fn check_spectrum(a: M) {
    let values = a.operator_singular_values().expect("finite spectrum");
    assert!(values.iter().all(|s| s.is_finite() && *s >= 0.0));
    assert!(values.windows(2).all(|pair| pair[0] >= pair[1]));

    let g = gram(&real_operator(a));
    // Scale squared singular values and G identically for the residuals.
    let scale = trace(&g) / 8.0;
    if scale == 0.0 {
        assert_eq!(values, [0.0; 4]);
        return;
    }
    let g = g.map(|row| row.map(|x| x / scale));
    let roots = values.map(|s| (s / scale.sqrt()).powi(2));
    let tolerance = 1e-12;

    // Evaluate P(G) = product_k (G - lambda_k I) directly.
    let mut residual: RealMatrix = from_fn(|i| {
        from_fn(|j| if i == j { 1.0 } else { 0.0 })
    });
    for lambda in roots {
        let shifted = from_fn(|i| {
            from_fn(|j| g[i][j] - if i == j { lambda } else { 0.0 })
        });
        residual = multiply(&residual, &shifted);
    }
    let error = residual
        .iter()
        .flatten()
        .map(|x| x.abs())
        .fold(0.0, f64::max);
    assert!(error < tolerance, "polynomial residual {error:e} for {a:?}");

    // The trace identities distinguish incorrect multiplicities, even
    // when several of the analytical roots coincide.
    let mut power = g;
    for k in 1..=4 {
        let expected = 4.0 * roots.iter().map(|x| x.powi(k)).sum::<f64>();
        let error = (trace(&power) - expected).abs();
        assert!(
            error < tolerance,
            "trace of G^{k}: residual {error:e} for {a:?}"
        );
        if k < 4 {
            power = multiply(&power, &g);
        }
    }
}

#[test]
fn real_operator_spectrum() {
    let z = O::from_real(0.0);
    for a in [
        M::diagonal(z, z),
        M::diagonal(e(1), e(4)),
        M::diagonal(e(1), e(4).scale(2.0)),
        M::new([[e(0), e(1)], [e(2), e(4).scale(2.0)]]),
        M::new([[e(1), z], [e(4), z]]),
        M::new([[e(1), e(1)], [e(4), e(4)]]),
        M::new([[e(0), e(1)], [e(2), e(3)]]),
    ] {
        check_spectrum(a);
    }

    // Deterministic dense samples, no external random-number generator.
    let mut state = 42_u64;
    let mut next = || {
        O::from_components(from_fn(|_| {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            2.0 * (state >> 11) as f64 / (1_u64 << 53) as f64 - 1.0
        }))
    };
    for _ in 0..1024 {
        check_spectrum(M::new([[next(), next()], [next(), next()]]));
    }
}
