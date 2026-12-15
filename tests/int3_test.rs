// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use smallmatrix4::*;

#[cfg(test)]
mod tests {
    // Note this useful idiom: importing names from outer (for mod tests) scope.
    use super::*;

    #[test]
    fn is_identity() {
        let mat = Matrix22SignedMod8::new(1, 2, -1, 1);
        assert_eq!(mat.is_identity(), false);

        let mat = Matrix22SignedMod8::new(2, 0, 0, 2);
        assert_eq!(mat.is_identity(), false);

        let mat = Matrix22SignedMod8::new(1, 0, 0, 1);
        assert_eq!(mat.is_identity(), true);
    }

    #[test]
    fn is_all_equal() {
        let mat = Matrix22SignedMod8::new(1, 2, -1, 1);
        assert_eq!(mat.is_all_equal(), false);

        let mat = Matrix22SignedMod8::new(1, 1, 1, 1);
        assert_eq!(mat.is_all_equal(), true);
    }
}

fn signed8(x: i8) -> i8 {
    (x + 4).rem_euclid(8) - 4
}

#[test]
fn exhaustive_int3() {
    assert_eq!(Int3::POSSIBILITIES, 8);
    for a in -4i8..4 {
        let x = Int3::from(a);
        assert_eq!(i8::from(x), a);
        assert_eq!(Int3::new_from_u8(x.to_u8(3), 3), x);
        assert_eq!(Int3::new_from_u16(x.to_u16(9), 9), x);
        for b in -4i8..4 {
            let y = Int3::from(b);
            assert_eq!(x + y, Int3::new(signed8(a + b)));
            assert_eq!(x - y, Int3::new(signed8(a - b)));
            assert_eq!(x * y, Int3::new(signed8(a * b)));
        }
    }
}

#[test]
fn exhaustive_binary_operations() {
    for a in 0u8..4 {
        let v = Vector2bool::from(a);
        assert_eq!(v.is_all_equal(), a == 0 || a == 3);
        assert_eq!(v, Vector2bool::from(a | 0xfc));
        assert_eq!(
            Matrix22bool::new_diag_from(a),
            Matrix22bool::new(a & 1, 0, 0, a >> 1)
        );
        for b in 0u8..4 {
            assert_eq!(v * Vector2bool::from(b), Vector2bool::from(a & b));
        }
    }
    for a in 0u16..16 {
        let m = Matrix22bool::from(a);
        assert_eq!(m, Matrix22bool::from(a | 0xfff0));
        let (p, q, r, s) = (m.get00(), m.get01(), m.get10(), m.get11());
        assert_eq!(
            m.transpose_sqr(),
            Matrix22bool::new(p ^ r, (p & q) ^ (r & s), (p & q) ^ (r & s), q ^ s)
        );
        for b in 0u8..4 {
            let v = Vector2bool::from(b);
            let (x, y) = (v.get0(), v.get1());
            assert_eq!(
                m * v,
                Vector2bool::new((p & x) ^ (q & y), (r & x) ^ (s & y))
            );
        }
    }
}

#[test]
fn exhaustive_mod8_matrix_vector_and_gram() {
    for a in 0u16..4096 {
        let m = Matrix22SignedMod8::from(a);
        assert_eq!(m, Matrix22SignedMod8::from(a | 0xf000));
        let (p, q, r, s) = (m.get00(), m.get01(), m.get10(), m.get11());
        let cross = signed8(p * q + r * s);
        assert_eq!(
            m.transpose_sqr(),
            Matrix22SignedMod8::new(signed8(p * p + r * r), cross, cross, signed8(q * q + s * s))
        );
        for b in 0u8..64 {
            let v = Vector2SignedMod8::from(b);
            assert_eq!(v, Vector2SignedMod8::from(b | 0xc0));
            let (x, y) = (v.get0(), v.get1());
            assert_eq!(
                m * v,
                Vector2SignedMod8::new(signed8(p * x + q * y), signed8(r * x + s * y))
            );
        }
    }
}

#[test]
fn exhaustive_binary_matrix_arithmetic() {
    for a in 0u16..16 {
        let m = Matrix22bool::from(a);
        let (p, q, r, s) = (m.get00(), m.get01(), m.get10(), m.get11());
        assert_eq!(m.transpose().transpose(), m);
        assert_eq!(m.is_orthogonal(), m.transpose_sqr().is_identity());
        for b in 0u16..16 {
            let n = Matrix22bool::from(b);
            let (w, x, y, z) = (n.get00(), n.get01(), n.get10(), n.get11());
            assert_eq!(m + n, Matrix22bool::from(a ^ b));
            assert_eq!(m - n, Matrix22bool::from(a ^ b));
            assert_eq!(
                m * n,
                Matrix22bool::new(
                    (p & w) ^ (q & y),
                    (p & x) ^ (q & z),
                    (r & w) ^ (s & y),
                    (r & x) ^ (s & z)
                )
            );
        }
    }
}

#[test]
fn exhaustive_mod8_vector_arithmetic() {
    for a in 0u8..64 {
        let v = Vector2SignedMod8::from(a);
        let (p, q) = (v.get0(), v.get1());
        assert_eq!(v.is_zero(), p == 0 && q == 0);
        assert_eq!(v.is_all_equal(), p == q);
        for b in 0u8..64 {
            let w = Vector2SignedMod8::from(b);
            let (x, y) = (w.get0(), w.get1());
            assert_eq!(
                v + w,
                Vector2SignedMod8::new(signed8(p + x), signed8(q + y))
            );
            assert_eq!(
                v - w,
                Vector2SignedMod8::new(signed8(p - x), signed8(q - y))
            );
            assert_eq!(
                v * w,
                Vector2SignedMod8::new(signed8(p * x), signed8(q * y))
            );
        }
    }
}

#[test]
fn exhaustive_mod8_matrix_arithmetic() {
    for a in 0u16..4096 {
        let m = Matrix22SignedMod8::from(a);
        let (p, q, r, s) = (m.get00(), m.get01(), m.get10(), m.get11());
        assert_eq!(m.transpose().transpose(), m);
        for b in 0u16..4096 {
            let n = Matrix22SignedMod8::from(b);
            let (w, x, y, z) = (n.get00(), n.get01(), n.get10(), n.get11());
            assert_eq!(
                m + n,
                Matrix22SignedMod8::new(
                    signed8(p + w),
                    signed8(q + x),
                    signed8(r + y),
                    signed8(s + z)
                )
            );
            assert_eq!(
                m - n,
                Matrix22SignedMod8::new(
                    signed8(p - w),
                    signed8(q - x),
                    signed8(r - y),
                    signed8(s - z)
                )
            );
            assert_eq!(
                m * n,
                Matrix22SignedMod8::new(
                    signed8(p * w + q * y),
                    signed8(p * x + q * z),
                    signed8(r * w + s * y),
                    signed8(r * x + s * z)
                )
            );
        }
    }
}

#[test]
fn exhaustive_packed_decoding() {
    for a in i8::MIN..=i8::MAX {
        let expected = ((i16::from(a) + 4).rem_euclid(8) - 4) as i8;
        assert_eq!(Int3::from(a).get(), expected);
    }
    for a in 0u16..4096 {
        let m = Matrix22SignedMod8::from(a);
        let decode = |offset: u32| signed8(((a >> offset) & 7) as i8);
        assert_eq!(
            [m.get00(), m.get01(), m.get10(), m.get11()],
            [decode(0), decode(3), decode(6), decode(9)]
        );
    }
}
