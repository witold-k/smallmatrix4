use smallmatrix4::{complex::Complex, quaternion::Quaternion, scalar::SvdScalar, CosSin};

#[test]
fn angles_preserve_quadrants() {
    for angle in [-7.0_f64, -4.0, -2.0, -0.5, 0.0, 0.5, 2.0, 4.0, 7.0] {
        let fast = CosSin::from_angle_fast(angle);
        let slow = CosSin::from_angle_slow(angle);
        assert!((fast.sin - slow.sin).abs() < 1e-14);
        assert!((fast.cos - slow.cos).abs() < 1e-14);
        let expected = angle.sin().atan2(angle.cos());
        assert!((fast.to_rad() - expected).abs() < 1e-14);
        assert!((fast.to_deg() - expected.to_degrees()).abs() < 1e-12);
    }
}

#[test]
fn real_part_is_not_the_norm() {
    assert_eq!((-3.0_f64).real_part(), -3.0);
    assert_eq!(Complex::new(-3.0_f64, 4.0).real_part(), -3.0);
    assert_eq!(Quaternion::new(-3.0_f64, 4.0, 5.0, 6.0).real_part(), -3.0);
}
