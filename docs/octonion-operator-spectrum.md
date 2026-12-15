# Real operator spectrum of a 2×2 octonionic matrix

This is a separate theorem from PF-SVD. Let L_x denote real left
multiplication on O, and let M=[[L_a,L_b],[L_c,L_d]].
Norm composition gives L_x^T L_x=L_x L_x^T=|x|² I.
Consequently G=M^T M=[[p I,C],[C^T,q I]], where
p=|a|²+|c|², q=|b|²+|d|² and C=L_a^T L_b+L_c^T L_d.

## Clifford reduction

Define Gamma(x)=[[0,L_x^T],[L_x,0]]. Polarization of both norm identities
gives Gamma(x)Gamma(y)+Gamma(y)Gamma(x)=2<x,y>I.
Thus Gamma extends to a representation of the Euclidean Clifford algebra.

Let H be the real Gram matrix of (a,b,c,d), and define

    k = |a|²|b|² + |c|²|d|²
    s = <b,a><c,d> - <b,c><a,d> + <b,d><a,c>
    alpha = k+2s
    beta = 4 det(H).

The upper block of Gamma(b)Gamma(a)Gamma(c)Gamma(d) is
T=L_b^T L_a L_c^T L_d. Expanding C^T C gives k I+T+T^T.
Clifford reversion changes the sign of grade two but preserves grades
zero and four. The scalar component is s, and the grade-four component
is the simple blade b wedge a wedge c wedge d. Its square is det(H),
since the Euclidean grade-four sign is (-1)^6=+1.
Hence E=C^T C-alpha I satisfies E²=beta I.

If beta>0, choose orthogonal unit vectors inside and perpendicular to
the four-plane of the blade. Conjugation by their Clifford product
reverses the blade and preserves the upper block (the product is even).
Therefore E has eigenvalues ±sqrt(beta), each of multiplicity four.
If beta=0 the blade vanishes and E=0.

## Characteristic polynomial

A block Schur complement, initially for lambda != p and then by
polynomial identity for all lambda, yields

    det(lambda I-G) = [((lambda-p)(lambda-q)-alpha)^2-beta]^4.

Thus the squared real operator singular values are

    mu± = alpha ± sqrt(beta)
    lambda = (p+q ± sqrt((p-q)^2+4 mu±))/2.

Each of the four roots is counted four times, including coincidences.
The operator singular values are their nonnegative square roots.
No polynomial of degree greater than four needs to be solved.

## Exact separating example

Take a=1, b=i, c=j, d=2l with i,j,l distinct orthogonal imaginary units.
Then p=2, q=5, alpha=5, beta=16. The four squared operator values are
(7±sqrt(45))/2 and (7±sqrt(13))/2, all distinct.
The PF Gram off-diagonal is i-2(jl), of squared norm 5.
The two squared PF values are (7±sqrt(29))/2.

In particular no factorization of M into real orthogonal factors and
diag(sigma1 I8,sigma2 I8) exists for this example. This does not disprove
a purely algebraic octonionic three-factor SVD, because left
multiplication is not a multiplicative matrix representation.

## Status and prior work

The derivation above is a mathematical argument, not a priority claim.
Tian, Matrix representations of octonions and their applications,
https://arxiv.org/abs/math/0003166, provides background on real
representations. Dray and Manogue, The Geometry of the Octonions,
https://sites.science.oregonstate.edu/coursewikis/GO/book/go/22real,
discuss the Hermitian 2×2 eigenproblem. Shen and Wang, A New Singular
Value Decomposition Algorithm for Octonion Signal (ICPR 2018),
https://doi.org/10.1109/ICPR.2018.8546307, describe a real representation
of signals in their abstract; the full text was not inspected.
Loring, Factorization of matrices of quaternions,
https://doi.org/10.1016/j.exmath.2012.08.006, reviews quaternion SVD.
None of these inspected descriptions establishes priority for the
specific quartic formula or PF factorization; further literature review
is required.

## Implementation and independent experiment

`OctonionMatrix22::operator_singular_values()` returns four descending
values, each counted four times. For both singular frames, use the separate
[full operator SVD](octonion-operator-svd.md).
The Rust implementation computes the four-volume by fixed two-pass
Gram-Schmidt and uses the product of quadratic roots to avoid direct
subtraction of the two eigenvalues. Cancellation in p*q-mu remains a
limitation near rank deficiency. No iterative solver is used.

The Rust integration test constructs the real 16×16 operator directly by
applying A to each coordinate basis vector of O², then forms its Gram
matrix G=M^T M. It calls the production Rust API for the four candidate
singular values. With lambda_i equal to their squares, it checks

    product_{i=1}^4 (G-lambda_i I) = 0,
    tr(G^k) = 4 sum_{i=1}^4 lambda_i^k,  k=1,2,3,4.

In exact arithmetic the first identity forces the spectrum of the real
symmetric G to lie among the candidate roots. For r distinct roots
(r≤4), the dimension and the first r-1 trace moments form a nonsingular
Vandermonde system for their multiplicities, proving the claimed
multiplicities including coinciding roots. The tests evaluate these
identities after common scaling by tr(G)/8, with absolute tolerance
1e-12. This is a numerical residual check, not an independent
floating-point SVD or a uniform bound on the error of small singular
values, especially close to multiple roots.

The exact separating example and degenerate cases have explicit expected
values. The dense test uses 1024 reproducible samples (seed 42), plus
structured cases. The entire check uses Rust, with no external numerical
library or iterative eigensolver.

Run:

    cargo test --test octonion_operator_test

The test is also included in the ordinary `cargo test` suite.
