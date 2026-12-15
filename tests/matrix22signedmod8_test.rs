// SPDX-License-Identifier: Apache-2.0
// Copyright (c) 2026 Witold Kaminski

use smallmatrix4::*;

#[cfg(test)]
mod tests {
    // Note this useful idiom: importing names from outer (for mod tests) scope.
    use super::*;

    #[test]
    fn is_equal() {
        let mat1 = Matrix22SignedMod8::new(1, 2, -1, 1);
        let mat2 = Matrix22SignedMod8::new(2, 0, 0, 2);
        let mat3 = Matrix22SignedMod8::new(2, 0, 0, 2);
        assert_ne!(mat1, mat2);
        assert_eq!(mat3, mat2);
    }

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
