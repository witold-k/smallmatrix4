// SPDX-License-Identifier: Apache-2.0
//! Small prime-field routines for the exact characteristic polynomial certificate.
//! Coefficients are in ascending order, with no trailing zero coefficients.
//! The zero polynomial is represented by an empty vector.

fn inverse(x: i64, p: i64) -> i64 {
    (1..p).find(|&y| (x * y).rem_euclid(p) == 1).expect("nonzero field element")
}

/// Characteristic polynomial via similarity to upper Hessenberg form.
/// All arithmetic takes place in F_p. There is no division by the degree
/// of the polynomial, which is essential when p = 23 < 32.
pub fn characteristic<const N: usize>(mut a: [[i64; N]; N], p: i64) -> Vec<i64> {
    for row in &mut a {
        for x in row {
            *x = x.rem_euclid(p);
        }
    }
    for k in 1..N {
        let Some(pivot) = (k..N).find(|&i| a[i][k - 1] != 0) else {
            continue;
        };
        // Apply the same permutation to rows and columns (similarity).
        a.swap(k, pivot);
        for row in &mut a {
            row.swap(k, pivot);
        }
        let inv = inverse(a[k][k - 1], p);
        for i in k + 1..N {
            let pivot_row = a[k];
            let factor = a[i][k - 1] * inv % p;
            // E A E^-1: row i -= factor * row k;
            // column k += factor * column i.
            for (x, y) in a[i].iter_mut().zip(pivot_row) {
                *x = (*x - factor * y).rem_euclid(p);
            }
            for row in &mut a {
                row[k] = (row[k] + factor * row[i]) % p;
            }
        }
    }
    // D_j = det(X I - leading j-by-j Hessenberg block).
    // Expansion in the final column gives
    // D_j = (X-h[j-1,j-1]) D_(j-1)
    //       - sum_i h[i,j-1] * product_(k=i..j-2) h[k+1,k] * D_i.
    let mut polys = vec![vec![1]];
    for j in 1..=N {
        let mut d = vec![0; j + 1];
        for (i, &c) in polys[j - 1].iter().enumerate() {
            d[i] = (d[i] - a[j - 1][j - 1] * c).rem_euclid(p);
            d[i + 1] = (d[i + 1] + c) % p;
        }
        let mut product = 1;
        for i in (0..j - 1).rev() {
            product = product * a[i + 1][i] % p;
            let coefficient = product * a[i][j - 1] % p;
            for (x, &c) in d.iter_mut().zip(&polys[i]) {
                *x = (*x - coefficient * c).rem_euclid(p);
            }
        }
        polys.push(d);
    }
    polys.pop().unwrap()
}

fn trim(a: &mut Vec<i64>) {
    while a.last() == Some(&0) {
        a.pop();
    }
}

fn remainder(mut a: Vec<i64>, b: &[i64], p: i64) -> Vec<i64> {
    assert!(!b.is_empty());
    let inv = inverse(*b.last().unwrap(), p);
    trim(&mut a);
    while a.len() >= b.len() {
        let shift = a.len() - b.len();
        let factor = *a.last().unwrap() * inv % p;
        for (x, &y) in a[shift..].iter_mut().zip(b) {
            *x = (*x - factor * y).rem_euclid(p);
        }
        trim(&mut a);
    }
    a
}

fn gcd(mut a: Vec<i64>, mut b: Vec<i64>, p: i64) -> Vec<i64> {
    while !b.is_empty() {
        let r = remainder(a, &b, p);
        a = b;
        b = r;
    }
    if let Some(&lead) = a.last() {
        let inv = inverse(lead, p);
        for x in &mut a {
            *x = *x * inv % p;
        }
    }
    a
}

fn multiply_mod(a: &[i64], b: &[i64], f: &[i64], p: i64) -> Vec<i64> {
    if a.is_empty() || b.is_empty() {
        return Vec::new();
    }
    let mut r = vec![0; a.len() + b.len() - 1];
    for (i, &x) in a.iter().enumerate() {
        for (j, &y) in b.iter().enumerate() {
            r[i + j] = (r[i + j] + x * y) % p;
        }
    }
    remainder(r, f, p)
}

fn power_mod(mut a: Vec<i64>, mut exponent: i64, f: &[i64], p: i64) -> Vec<i64> {
    let mut r = vec![1];
    while exponent > 0 {
        if exponent % 2 == 1 {
            r = multiply_mod(&r, &a, f, p);
        }
        a = multiply_mod(&a, &a, f, p);
        exponent /= 2;
    }
    r
}

/// Returns all irreducible factor degrees of a nonconstant square-free
/// monic polynomial over F_p, without having to print each factor.
/// X^(p^k)-X is exactly the product of the monic irreducibles whose
/// degrees divide k. Thus successive gcd degrees identify every factor
/// degree. The derivative check excludes repetitions.
pub fn square_free_factor_degrees(f: &[i64], p: i64) -> Vec<usize> {
    assert!(f.len() >= 2 && f.last() == Some(&1));
    let n = f.len() - 1;
    let mut derivative: Vec<_> = f.iter().enumerate().skip(1)
        .map(|(i, &c)| i as i64 * c % p).collect();
    trim(&mut derivative);
    assert_eq!(gcd(f.to_vec(), derivative, p), vec![1], "repeated factor");

    let mut frobenius = vec![0, 1];
    let mut degrees = Vec::new();
    for k in 1..=n {
        // Obtain X^(p^k) modulo f using the previous power.
        frobenius = power_mod(frobenius, p, f, p);
        let mut h = frobenius.clone();
        h.resize(h.len().max(2), 0);
        h[1] = (h[1] - 1).rem_euclid(p);
        trim(&mut h);
        let total = gcd(f.to_vec(), h, p).len() - 1;
        let known: usize = degrees.iter().copied().filter(|&d| k % d == 0).sum();
        assert!(total >= known && (total - known) % k == 0);
        for _ in 0..(total - known) / k {
            degrees.push(k);
        }
    }
    assert_eq!(degrees.iter().sum::<usize>(), n);
    degrees
}
