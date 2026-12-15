// SPDX-License-Identifier: Apache-2.0
//! Exact tests for the real sedenion left-action spectrum and Galois certificate.
#[path = "support/modular_polynomial.rs"]
mod modular_polynomial;

use core::array::from_fn;
use modular_polynomial::{characteristic, square_free_factor_degrees};
use smallmatrix4::sedenion::Sedenion as S;

type IntMatrix<const D: usize> = [[i64; D]; D];

// Independent integer implementation of the Cayley-Dickson pair rule.
// The product index is always i XOR j.
fn basis_sign(n: usize, i: usize, j: usize) -> i64 {
    if n == 1 {
        return 1;
    }
    let h = n / 2;
    match (i < h, j < h) {
        (true, true) => basis_sign(h, i, j),
        (true, false) => basis_sign(h, j - h, i),
        (false, true) => {
            (if j == 0 { 1 } else { -1 }) * basis_sign(h, i - h, j)
        }
        (false, false) => {
            (if j == h { -1 } else { 1 }) * basis_sign(h, j - h, i - h)
        }
    }
}

fn left<const N: usize>(x: [i64; N]) -> IntMatrix<N> {
    from_fn(|i| from_fn(|j| x[i ^ j] * basis_sign(N, i ^ j, j)))
}

fn operator<const N: usize, const D: usize>(entries: [[i64; N]; 4]) -> IntMatrix<D> {
    assert_eq!(D, 2 * N);
    let blocks = entries.map(left);
    from_fn(|i| from_fn(|j| blocks[2 * (i / N) + j / N][i % N][j % N]))
}

fn gram<const D: usize>(m: &IntMatrix<D>) -> IntMatrix<D> {
    from_fn(|i| from_fn(|j| m.iter().map(|row| row[i] * row[j]).sum()))
}

fn multiply<const D: usize>(a: &IntMatrix<D>, b: &IntMatrix<D>) -> IntMatrix<D> {
    from_fn(|i| from_fn(|j| a[i].iter().zip(b).map(|(&x, row)| x * row[j]).sum()))
}

fn trace<const D: usize>(a: &IntMatrix<D>) -> i64 {
    a.iter().enumerate().map(|(i, row)| row[i]).sum()
}

fn sparse<const N: usize>(terms: &[(usize, i64)]) -> [i64; N] {
    let mut result = [0; N];
    for &(i, coefficient) in terms {
        result[i] += coefficient;
    }
    result
}

fn example() -> [[i64; 16]; 4] {
    [
        sparse(&[(2, 2), (14, 2)]),
        sparse(&[(8, 2), (12, 2)]),
        sparse(&[(1, 2), (8, 1)]),
        sparse(&[(4, 3), (12, 1)]),
    ]
}

fn determinant<const N: usize>(m: IntMatrix<N>) -> i128 {
    // Fraction-free Bareiss elimination, including checked integer
    // arithmetic so that a wrapped result cannot pass the certificate.
    let mut a = m.map(|row| row.map(i128::from));
    let mut sign = 1_i128;
    let mut previous = 1_i128;
    for k in 0..N - 1 {
        let Some(pivot) = (k..N).find(|&i| a[i][k] != 0) else {
            return 0;
        };
        if pivot != k {
            a.swap(pivot, k);
            sign = -sign;
        }
        let row = a[k];
        for r in &mut a[k + 1..] {
            let factor = r[k];
            for (x, &y) in r[k + 1..].iter_mut().zip(&row[k + 1..]) {
                let numerator = x.checked_mul(row[k]).unwrap()
                    .checked_sub(factor.checked_mul(y).unwrap()).unwrap();
                assert_eq!(numerator % previous, 0);
                *x = numerator / previous;
            }
            r[k] = 0;
        }
        previous = row[k];
    }
    sign * a[N - 1][N - 1]
}

#[test]
fn integer_operator_matches_sedenion_arithmetic() {
    let entries = example();
    let [a, b, c, d] = entries.map(|x| S::from_components(x.map(|n| n as f64)));
    let m: IntMatrix<32> = operator(entries);
    for j in 0..32 {
        let e = S::from_components(from_fn(|i| if i == j % 16 { 1.0 } else { 0.0 }));
        let (x, y) = if j < 16 { (a * e, c * e) } else { (b * e, d * e) };
        let (x, y) = (x.components(), y.components());
        for (i, v) in x.into_iter().chain(y).enumerate() {
            assert_eq!(v, m[i][j] as f64);
        }
    }
}

#[test]
fn cyclic_gram_has_32_distinct_eigenvalues() {
    let m: IntMatrix<32> = operator(example());
    assert_eq!(determinant(m), 11_267_997_696_000);
    let g = gram(&m);
    assert_eq!(trace(&g), 496);
    // A cyclic vector forces minimal polynomial degree 32. Full rank
    // modulo 107 implies full rank over Q. A symmetric real matrix
    // is diagonalizable, hence has 32 different eigenvalues here.
    let mut v = [0_i64; 32];
    v[0] = 1;
    let mut krylov = [[0_i64; 32]; 32];
    for row in &mut krylov {
        *row = v;
        v = g.map(|r| r.iter().zip(v).map(|(&a, b)| a * b).sum::<i64>().rem_euclid(107));
    }
    for i in 0..32 {
        let p = (i..32).find(|&j| krylov[j][i] != 0).expect("full rank");
        krylov.swap(i, p);
        let pivot = krylov[i];
        for row in &mut krylov[i + 1..] {
            let factor = row[i];
            for (x, y) in row.iter_mut().zip(pivot) {
                *x = (*x * pivot[i] - factor * y).rem_euclid(107);
            }
        }
    }
}

#[test]
fn exact_galois_certificate() {
    let m: IntMatrix<32> = operator(example());
    let det = determinant(m);
    assert_eq!(det, 11_267_997_696_000);
    let g = gram(&m);
    // Monicity, degree, trace, determinant and square-free factor degrees.
    // These are the three Dedekind cycle types used in the documentation.
    for (p, target) in [
        (107_i64, &[32][..]),
        (37, &[1, 31][..]),
        (23, &[2, 13, 17][..]),
    ] {
        let f = characteristic(g, p);
        assert_eq!(f.len(), 33);
        assert_eq!(f[32], 1);
        assert_eq!(f[31], (-trace(&g)).rem_euclid(p));
        assert_eq!(f[0], (det * det).rem_euclid(i128::from(p)) as i64);
        let degrees = square_free_factor_degrees(&f, p);
        assert_eq!(degrees.as_slice(), target);
        println!("mod {p} irreducible degrees {degrees:?}");
    }
}

#[test]
fn embedded_octonion_block_identity() {
    let entries: [[i64; 8]; 4] = [
        sparse(&[(0, 1)]), sparse(&[(1, 1)]),
        sparse(&[(2, 1)]), sparse(&[(4, 2)]),
    ];
    let big: IntMatrix<32> = operator(entries.map(|a| from_fn::<_, 16, _>(|i| {
        if i < 8 { a[i] } else { 0 }
    })));
    let small: IntMatrix<16> = operator(entries);
    let conjugated = entries.map(|a| from_fn::<_, 8, _>(|i| if i == 0 { a[i] } else { -a[i] }));
    let other: IntMatrix<16> = operator(conjugated);
    let s = |i: usize| if i % 8 == 0 { 1 } else { -1 };
    let expected: IntMatrix<32> = from_fn(|i| from_fn(|j| match (i < 16, j < 16) {
        (true, true) => small[i][j],
        (false, false) => s(i) * other[i - 16][j - 16] * s(j),
        _ => 0,
    }));
    let order = |i: usize| (i % 16 / 8) * 16 + (i / 16) * 8 + i % 8;
    let grouped: IntMatrix<32> = from_fn(|i| from_fn(|j| big[order(i)][order(j)]));
    assert_eq!(grouped, expected);
}

#[test]
fn single_sedenion_has_exact_gram_multiplicities() {
    // With H = L_x^T L_x - r I, verify H^3 = d² H,
    // tr(H) = 0, tr(H²) = 8d². Symmetry then forces the multiplicities
    // 4,8,4 for -d,0,+d when d>0, and H=0 when d=0.
    let mut seed = 42_u64;
    let mut sample = || from_fn(|_| {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((seed >> 32) % 7) as i64 - 3
    });
    let cases = (0..500).map(|_| (sample(), sample())).chain([
        ([0; 8], [0; 8]),
        (sparse(&[(1, 1)]), sparse(&[(2, 1)])),
        (sparse(&[(1, 2)]), sparse(&[(2, 1)])),
        (sparse(&[(1, 5)]), sparse(&[(2, 1)])),
        (sparse(&[(0, 3), (1, 2)]), sparse(&[(1, 4)])),
    ]);
    for (a, b) in cases {
        let x: [i64; 16] = from_fn(|i| if i < 8 { a[i] } else { b[i - 8] });
        let r: i64 = x.iter().map(|v| v * v).sum();
        let ab = left(a);
        let ba = left(b);
        let d2: i64 = ab.iter().zip(ba).map(|(u, v)| {
            let k: i64 = u.iter().zip(b).map(|(&x, y)| x * y).sum::<i64>()
                - v.iter().zip(a).map(|(&x, y)| x * y).sum::<i64>();
            k * k
        }).sum();
        assert!(d2 <= r * r);
        let mut h = gram(&left(x));
        for (i, row) in h.iter_mut().enumerate() {
            row[i] -= r;
        }
        let h2 = multiply(&h, &h);
        assert_eq!(trace(&h), 0);
        assert_eq!(trace(&h2), 8 * d2);
        assert_eq!(multiply(&h2, &h), h.map(|row| row.map(|v| d2 * v)));
    }
}

#[test]
fn modular_polynomial_sanity_checks() {
    // A pivot is needed in the first subdiagonal column.
    let a = [[0, 0, 2], [0, 3, 0], [1, 0, 0]];
    // det(X I - A) = (X-3)(X²-2).
    assert_eq!(characteristic(a, 23), vec![6, 21, 20, 1]);
    // X²-3 irreducible mod 7; X²-1 splits in two different roots.
    assert_eq!(square_free_factor_degrees(&[4, 0, 1], 7), vec![2]);
    assert_eq!(square_free_factor_degrees(&[6, 0, 1], 7), vec![1, 1]);
}

#[test]
#[should_panic(expected = "repeated factor")]
fn repeated_factor_is_rejected() {
    square_free_factor_degrees(&[1, 5, 1], 7); // (X-1)²
}
