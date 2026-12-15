// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use smallmatrix4::float::Float;
use smallmatrix4::matrix22::Matrix2D;

#[cfg(test)]
mod tests {
    use super::*;

    // Helper function to check floating point equality within a small tolerance
    fn approx_eq(a: f64, b: f64) -> bool {
        (a - b).abs() < 1e-10
    }

    #[test]
    fn test_matrix_identity() {
        let identity: Matrix2D<f32> = Matrix2D::new();
        assert_eq!(identity.v11, Float::zero());
        assert_eq!(identity.v12, Float::zero());
        assert_eq!(identity.v21, Float::zero());
        assert_eq!(identity.v22, Float::zero());
    }

    // Helper function to verify that U * S * VT reconstructs the original matrix
    fn verify_svd(matrix: Matrix2D<f64>, u: Matrix2D<f64>, s: Matrix2D<f64>, vt: Matrix2D<f64>) {
        // Calculate: US = U * S
        let us = Matrix2D::from_elements(
            u.v11 * s.v11 + u.v12 * s.v21,
            u.v11 * s.v12 + u.v12 * s.v22,
            u.v21 * s.v11 + u.v22 * s.v21,
            u.v21 * s.v12 + u.v22 * s.v22,
        );
        // Calculate: USVT = (U * S) * VT
        let usvt = Matrix2D::from_elements(
            us.v11 * vt.v11 + us.v12 * vt.v21,
            us.v11 * vt.v12 + us.v12 * vt.v22,
            us.v21 * vt.v11 + us.v22 * vt.v21,
            us.v21 * vt.v12 + us.v22 * vt.v22,
        );

        // Assert all elements match the original matrix
        assert!(
            approx_eq(usvt.v11, matrix.v11),
            "v11 mismatch: expected {}, got {}",
            matrix.v11,
            usvt.v11
        );
        assert!(
            approx_eq(usvt.v12, matrix.v12),
            "v12 mismatch: expected {}, got {}",
            matrix.v12,
            usvt.v12
        );
        assert!(
            approx_eq(usvt.v21, matrix.v21),
            "v21 mismatch: expected {}, got {}",
            matrix.v21,
            usvt.v21
        );
        assert!(
            approx_eq(usvt.v22, matrix.v22),
            "v22 mismatch: expected {}, got {}",
            matrix.v22,
            usvt.v22
        );
    }

    #[test]
    fn test_mul_arrays() {
        let matrix = Matrix2D::from_elements(1.0, 2.0, 3.0, 4.0);
        let mut a1 = [1.0, 2.0];
        let mut a2 = [3.0, 4.0];

        matrix.mul_arrays(&mut a1, &mut a2);

        // Step-by-step mathematical trace for each index i:
        // temp = x * v11 + y * v21
        // a2[i] = x * v12 + y * v22
        // a1[i] = temp
        //
        // i=0: x=1, y=3 -> temp = 1*1 + 3*3 = 10; a2 = 1*2 + 3*4 = 14; a1 = 10
        // i=1: x=2, y=4 -> temp = 2*1 + 4*3 = 14; a2 = 2*2 + 4*4 = 20; a1 = 14
        assert!(approx_eq(a1[0], 10.0));
        assert!(approx_eq(a2[0], 14.0));
        assert!(approx_eq(a1[1], 14.0));
        assert!(approx_eq(a2[1], 20.0));
    }

    #[test]
    fn test_svd_zero_matrix() {
        let matrix = Matrix2D::from_elements(0.0, 0.0, 0.0, 0.0);
        let mut u = Matrix2D::identity();
        let mut s = Matrix2D::identity();
        let mut vt = Matrix2D::identity();

        matrix.svd(&mut u, &mut s, &mut vt);

        // Singular values must be strictly 0
        assert!(approx_eq(s.v11, 0.0));
        assert!(approx_eq(s.v22, 0.0));

        // Edge case branch should fall back to Identity matrices for U and VT
        assert!(approx_eq(u.v11, 1.0));
        assert!(approx_eq(vt.v11, 1.0));
    }

    #[test]
    fn test_svd_diagonal_matrix() {
        let matrix = Matrix2D::from_elements(3.0, 0.0, 0.0, 2.0);
        let mut u = Matrix2D::identity();
        let mut s = Matrix2D::identity();
        let mut vt = Matrix2D::identity();

        matrix.svd(&mut u, &mut s, &mut vt);

        // Verify that mathematical reconstruction equals the source matrix
        verify_svd(matrix, u, s, vt);
    }

    #[test]
    fn test_svd_general_matrix() {
        // An asymmetric matrix to test generic SVD correctness
        let matrix = Matrix2D::from_elements(4.0, 11.0, -11.0, 5.0);
        let mut u = Matrix2D::identity();
        let mut s = Matrix2D::identity();
        let mut vt = Matrix2D::identity();

        matrix.svd(&mut u, &mut s, &mut vt);

        // 1. Matrix reconstruction check (U * S * VT == original)
        verify_svd(matrix, u, s, vt);

        // 2. Structural checks: S must remain a strict diagonal matrix
        assert!(approx_eq(s.v12, 0.0));
        assert!(approx_eq(s.v21, 0.0));

        // 3. Orthogonality checks: determinants of U and VT must be 1 or -1
        let det_u = u.v11 * u.v22 - u.v12 * u.v21;
        let det_vt = vt.v11 * vt.v22 - vt.v12 * vt.v21;
        assert!(approx_eq(det_u.abs(), 1.0));
        assert!(approx_eq(det_vt.abs(), 1.0));
    }

    #[test]
    fn test_svd_edge_cases() {
        for matrix in [
            Matrix2D::from_elements(1.0, 0.0, 0.0, 1.0),
            Matrix2D::from_elements(0.0, -1.0, 1.0, 0.0),
            Matrix2D::from_elements(1.0, 0.0, 0.0, -1.0),
            Matrix2D::from_elements(1.0, 2.0, 2.0, 4.0),
            Matrix2D::from_elements(-3.0, 0.0, 0.0, -2.0),
            Matrix2D::from_elements(0.0, 0.0, 0.0, 3.0),
            Matrix2D::from_elements(1.0, 2.0, 3.0, 4.0),
        ] {
            let mut u = Matrix2D::new();
            let mut s = Matrix2D::new();
            let mut vt = Matrix2D::new();
            matrix.svd(&mut u, &mut s, &mut vt);
            verify_svd(matrix, u, s, vt);
            verify_svd(Matrix2D::identity(), u.transpose(), Matrix2D::identity(), u);
            verify_svd(
                Matrix2D::identity(),
                vt,
                Matrix2D::identity(),
                vt.transpose(),
            );
            assert!(s.v11 >= s.v22 && s.v22 >= 0.0);
            assert_eq!(s.v12, 0.0);
            assert_eq!(s.v21, 0.0);
        }
    }

    #[test]
    fn test_svd_f32() {
        let a = Matrix2D::from_elements(4.0_f32, 11.0, -11.0, 5.0);
        let mut u = Matrix2D::new();
        let mut s = Matrix2D::new();
        let mut vt = Matrix2D::new();
        a.svd(&mut u, &mut s, &mut vt);
        let reconstructed = u * s * vt;
        for error in [
            reconstructed.v11 - a.v11,
            reconstructed.v12 - a.v12,
            reconstructed.v21 - a.v21,
            reconstructed.v22 - a.v22,
        ] {
            assert!(error.abs() < 1e-5);
        }
    }

    #[test]
    fn test_rotate_matrix() {
        let angle = std::f64::consts::FRAC_PI_6; // 30 degrees in radians
        let cos_val: f64 = angle.cos();
        let sin_val: f64 = angle.sin();

        let rot = Matrix2D::rotate_matrix(cos_val, sin_val);

        assert!(approx_eq(rot.v11, cos_val));
        assert!(approx_eq(rot.v12, -sin_val));
        assert!(approx_eq(rot.v21, sin_val));
        assert!(approx_eq(rot.v22, cos_val));
    }
}

#[test]
fn svd_scaled_and_signed_grid() {
    for scale in [1e-150_f64, 1.0, 1e150] {
        for a in -2..=2 {
            for b in -2..=2 {
                for c in -2..=2 {
                    for d in -2..=2 {
                        let m = Matrix2D::from_elements(
                            f64::from(a) * scale,
                            f64::from(b) * scale,
                            f64::from(c) * scale,
                            f64::from(d) * scale,
                        );
                        let (mut cu, mut su, mut s1, mut s2, mut cv, mut sv) =
                            (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                        m.svd_scalar(&mut cu, &mut su, &mut s1, &mut s2, &mut cv, &mut sv);
                        assert!((cu * cu + su * su - 1.0).abs() < 1e-12);
                        assert!((cv * cv + sv * sv - 1.0).abs() < 1e-12);
                        assert!(s1 >= 0.0 && s1 / scale + 1e-12 >= s2.abs() / scale);
                        let det = a * d - b * c;
                        if det != 0 {
                            assert_eq!(s2.is_sign_negative(), det < 0);
                        }
                        let r = Matrix2D::rotate_matrix(cu, su)
                            * Matrix2D::from_diag(s1 / scale, s2 / scale)
                            * Matrix2D::rotate_matrix(cv, -sv);
                        assert_matrix_close(
                            r,
                            [f64::from(a), f64::from(b), f64::from(c), f64::from(d)],
                        );
                        let (mut u, mut s, mut vt) =
                            (Matrix2D::new(), Matrix2D::new(), Matrix2D::new());
                        m.svd(&mut u, &mut s, &mut vt);
                        assert!(s.v22 >= 0.0 && s.v11 / scale + 1e-12 >= s.v22 / scale);
                        assert_eq!((s.v12, s.v21), (0.0, 0.0));
                        assert_matrix_close(u.transpose() * u, [1.0, 0.0, 0.0, 1.0]);
                        assert_matrix_close(vt * vt.transpose(), [1.0, 0.0, 0.0, 1.0]);
                        let r = u * Matrix2D::from_diag(s.v11 / scale, s.v22 / scale) * vt;
                        assert_matrix_close(
                            r,
                            [f64::from(a), f64::from(b), f64::from(c), f64::from(d)],
                        );
                    }
                }
            }
        }
    }
}

fn assert_matrix_close(m: Matrix2D<f64>, expected: [f64; 4]) {
    for (actual, wanted) in [m.v11, m.v12, m.v21, m.v22].into_iter().zip(expected) {
        assert!(
            (actual - wanted).abs() <= 1e-12 * wanted.abs().max(1.0),
            "expected {wanted}, got {actual}"
        );
    }
}

#[test]
fn svd_nearly_singular() {
    let m = Matrix2D::from_elements(1.0_f64, 0.0, 0.0, 1e-14);
    let (mut u, mut s, mut vt) = (Matrix2D::new(), Matrix2D::new(), Matrix2D::new());
    m.svd(&mut u, &mut s, &mut vt);
    assert!((s.v11 - 1.0).abs() < 1e-12);
    assert!((s.v22 / 1e-14 - 1.0).abs() < 1e-12);
    assert_matrix_close(u * s * vt, [1.0, 0.0, 0.0, 1e-14]);
}

#[test]
fn basic_matrix_operations() {
    use smallmatrix4::vector2d::Vector2D;
    let a = Matrix2D::from_elements(1.0_f64, 2.0, 3.0, 4.0);
    let b = Matrix2D::from_elements(5.0, 6.0, 7.0, 8.0);
    assert_matrix_close(a + b, [6.0, 8.0, 10.0, 12.0]);
    assert_matrix_close(a - b, [-4.0, -4.0, -4.0, -4.0]);
    assert_matrix_close(-a, [-1.0, -2.0, -3.0, -4.0]);
    assert_matrix_close(a * b, [19.0, 22.0, 43.0, 50.0]);
    assert_matrix_close(a.transpose(), [1.0, 3.0, 2.0, 4.0]);
    assert_matrix_close(a * a.inverse(), [1.0, 0.0, 0.0, 1.0]);
    assert_eq!(a.det(), -2.0);
    assert_matrix_close(a.mul_elementwise(&b), [5.0, 12.0, 21.0, 32.0]);
    assert_matrix_close(a / a, [1.0, 1.0, 1.0, 1.0]);
    let v = a * Vector2D::new(2.0, 3.0);
    assert_eq!((v.element1, v.element2), (8.0, 18.0));
    let mut m = a;
    m += b;
    m -= b;
    m *= b;
    assert_matrix_close(m, [19.0, 22.0, 43.0, 50.0]);
}
