# Analytical 3×3 SVD over associative scalars

## Scope

The implementation supports real, complex and Hamilton quaternion scalars.
Vectors are right modules: the inner product is x* y and a projection
subtracts v (v* x), not (v* x) v. Multiplication must be associative.
The goal is A = U diag(s) V*, with both factors unitary and s real,
nonnegative and descending.

## 1. Hermitian cubic

Scale A by its largest entry norm. Form G = A* A, with real diagonal
(a,b,c) and upper triangular entries (x,y,z) in positions (12,13,23).

The three real eigenvalues satisfy

    lambda^3 - p lambda^2 + q lambda - r = 0

where

    p = a+b+c
    q = ab+ac+bc - |x|² - |y|² - |z|²
    r = abc - a|z|² - b|y|² - c|x|² + 2 Re(x z y*)

Here r is the Moore determinant, not a commutative determinant expansion.
The quaternion Hermitian spectral theorem guarantees real eigenvalues.
For a reference, see F. Zhang, Quaternions and matrices of quaternions,
Linear Algebra and its Applications 251 (1997), 21–57.

Center G by its mean eigenvalue m = p/3 and scale the centered matrix
by t = ||G-mI||_F / sqrt(6). For t nonzero, B = (G-mI)/t has
trace zero and squared Frobenius norm six. Its cubic is

    mu^3 - 3 mu - det_M(B) = 0.

Substituting mu = 2 cos(theta) gives cos(3 theta) = det_M(B)/2.
The implementation obtains the extreme roots trigonometrically and
the middle root from the trace.

## 2. Isolate an eigenvector

Choose the extreme eigenvalue separated from its neighbor by the
larger gap. If its index is i and the other indices are j,k, then

    N = (G-lambda_j I)(G-lambda_k I)

is a nonzero scalar multiple of the orthogonal projector onto the
isolated eigenspace. This follows by applying N to each eigenvector.
Select the largest-norm column and normalize it. The denominator of
the projector is unnecessary. Scaling the factors by t avoids
unnecessarily small products.

Unlike constructing three separate projectors, this method remains
applicable when the other two eigenvalues coincide. For a scalar
Gram matrix any unit vector is an eigenvector.

## 3. Solve the complement

Complete the isolated vector v0 to an orthonormal basis (v0,e,f)
by projecting coordinate vectors and selecting the largest residual.
Let x=Ae, y=Af, p=||x||², q=||y||² and z=x*y.

    theta = atan2(2|z|, p-q)/2
    phase = z*/|z| (or 1 when z=0)
    v1 = e cos(theta) + f phase sin(theta)
    v2 = f cos(theta) - e phase* sin(theta)

The transformed columns are orthogonal by the same Hermitian plane
rotation identity used for the generic 2×2 SVD. Associativity and
central real scalars are essential.

## 4. Recover left vectors

Sort v by ||Av||, use these norms as singular values, and normalize
Av for nonzero values. Complete missing vectors by right-module
Gram–Schmidt. The implementation also reorthogonalizes the left
vectors to reduce rounding errors. In exact arithmetic this does
not change nonzero singular vectors.

## 5. Numerical limitations

This is a fixed-size analytical algorithm, not an iterative eigensolver.
Forming the Gram matrix squares the condition number. The cubic can
lose relative accuracy near multiple roots; isolating the larger gap
and solving the complement directly mitigates that issue. Singular
values are recovered from Av rather than square roots of cubic roots.

The real part is obtained directly from the scalar interface for real,
complex and quaternion inputs, avoiding cancellation in norm differences.
The cubic uses bounded inputs.

Values below 32 machine epsilons relative to the largest singular
value are truncated. The final scaled reconstruction and both
unitarity identities for each factor are checked at 512 epsilons.
Nonfinite results or failed checks return None. These checks do not
guarantee high relative accuracy of tiny singular values.
The norm of a finite input entry may itself overflow.

The specialized real and complex 3×3 implementations remain unchanged.
