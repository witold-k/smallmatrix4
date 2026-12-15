// SPDX-License-Identifier: Apache-2.0
//! Exact witness for 32 distinct squared operator singular values.
//! The stronger Galois certificate is in scripts/check_sedenion_spectrum.py.
use core::array::from_fn;
use smallmatrix4::sedenion::Sedenion as S;

fn e(i: usize) -> S {
    S::from_components(from_fn(|j| if i == j { 1.0 } else { 0.0 }))
}

#[test]
fn cyclic_gram_has_32_distinct_eigenvalues() {
    let a = (e(2) + e(14)).scale(2.0);
    let b = (e(8) + e(12)).scale(2.0);
    let c = e(1).scale(2.0) + e(8);
    let d = e(4).scale(3.0) + e(12);
    // Each small integer product is exactly representable in f64.
    let columns: [[i64; 32]; 32] = from_fn(|j| {
        let v = e(j % 16);
        let (x, y) = if j < 16 { (a * v, c * v) } else { (b * v, d * v) };
        let (x, y) = (x.components(), y.components());
        from_fn(|i| if i < 16 { x[i] as i64 } else { y[i - 16] as i64 })
    });
    let gram: [[i64; 32]; 32] = columns.map(|x| {
        columns.map(|y| x.iter().zip(y).map(|(&a, b)| a * b).sum())
    });
    assert_eq!((0..32).map(|i| gram[i][i]).sum::<i64>(), 496);
    // A cyclic vector forces minimal polynomial degree 32. Full rank
    // modulo 107 implies full rank over Q. A symmetric real matrix
    // is diagonalizable, hence has 32 different eigenvalues here.
    let mut v = [0_i64; 32];
    v[0] = 1;
    let mut krylov = [[0_i64; 32]; 32];
    for row in &mut krylov {
        *row = v;
        v = gram.map(|g| g.iter().zip(v).map(|(&a, b)| a * b).sum::<i64>().rem_euclid(107));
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
