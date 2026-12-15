# Algebra and algorithm notes

## Scalars and vectors

Real scalars use f32 or f64. Complex multiplication follows i²=-1;
Hamilton multiplication follows i²=j²=k²=ijk=-1. Conjugation reverses
products. The Euclidean scalar norm is multiplicative in exact arithmetic.
Floating-point arithmetic only approximates these identities.
Complex division scales the divisor before squaring but may still overflow
when scaling the numerator. The real_part method returns the stored real
coordinate for built-in scalar types.

Vectors in matrix products are columns, except Matrix2D::mul_arrays,
which explicitly applies a row-vector transformation. Discrete vector
multiplication is the Hadamard product, not an inner product.

## Analytical 2×2 SVD

For the generic algorithm let x,y be the columns of the scaled input.
The Hermitian Gram matrix has diagonal p=||x||², q=||y||² and upper
off-diagonal z=x*y. Put r=|z| and t=z*/r when r is nonzero.
A real plane rotation with angle atan2(2r,p-q)/2, preceded by
the diagonal phase diag(1,t), diagonalizes the Gram matrix.
The transformed input columns are orthogonal. Their normalized
directions give left singular vectors. Orthogonal completion uses
right-module projection; a coefficient v*w multiplies v on the right.
The implementation recovers the smaller singular value by projecting
onto the completed direction, with a relative truncation threshold.
No commutative determinant is needed.

The specialized real algorithm instead uses two proper rotations.
A signed second diagonal value permits negative determinant inputs.
The specialized complex algorithm uses a determinant phase and
a determinant-based smaller singular value. These constructions exploit
commutativity and must not be copied directly to quaternion matrices.

## Analytical 3×3 SVD

See [generic-svd33.md](generic-svd33.md) for the cubic and projector
derivation. The specialized complex kernel uses row cross products
to construct a null vector, which relies on commutative multiplication.
The generic kernel uses a polynomial in the Hermitian matrix instead.
Both isolate an extreme eigenvalue and solve the complement directly.
The algorithms have fixed dimension and no convergence loop.
The generic kernel performs arithmetic in the scalar's own precision;
the specialized complex kernel promotes its input to f64.

## Packed discrete arithmetic

For n=2 or 3, entry (i,j), with zero-based indices, occupies bits
starting at w(ni+j), where w=1 for GF(2) and w=3 for Z/8Z.
There are 2^(w n²) possible matrices. Addition and multiplication
are reduced modulo 2^w; signed decoding for w=3 maps residues
4 through 7 to -4 through -1. This is not saturating integer arithmetic.
GF(2) addition is XOR and scalar multiplication is AND.
Orthogonality means A^T A=I in the corresponding ring. It does not
imply a real Euclidean norm or a conventional SVD.
The executable enumerates candidate orthogonal factors and diagonals
for a particular modulo-eight matrix; it excludes diagonal factors,
so it is not a complete existence test.

## Review findings and outstanding work

- CosSin angle reconstruction uses atan2 and sin_cos to preserve
  quadrants. AddAssign/SubAssign operate on coordinates, not angles.
- Matrix2D::from_arrays and calc_v_core contain a radicand of the form
  psi²-4phi², which can be negative for real inputs. Their intended
  contract is unresolved; do not treat them as verified rotation solvers.
- Matrix2D::inverse does not check singularity.
- The generic SVDs use residual checks, not a forward-error guarantee.
  Extreme scaling, clustered spectra and rank thresholds need further
  tests. The new 3×3 implementation has not yet been executed locally.
- Packed implementations retain explicit bit operations for comparison
  with the unpacked 3×3 versions. No performance claim is made.
- A complete line-by-line audit and independent reference comparison
  of all legacy implementations remain outstanding.

## Further reading

- F. Zhang, Quaternions and matrices of quaternions, Linear Algebra
  and its Applications 251 (1997), 21–57.
- G. H. Golub and C. F. Van Loan, Matrix Computations, 4th edition,
  Johns Hopkins University Press, 2013.

These are background references, not claims that the code reproduces
a particular published implementation.
