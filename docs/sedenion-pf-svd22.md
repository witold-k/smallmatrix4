# Closed-form phase-factored decomposition of 2×2 sedenionic matrices

This note gives a universal algebraic reconstruction theorem with six
factors, or seven factors whose multiplications are isometries on the
space of matrix entries. PF-SVD is a working name. Neither result is the
ordinary SVD of the real 32×32 operator; no minimality or novelty claim
is made.

## Conventions and phase lemma

Write S = O × O with the same Cayley-Dickson convention as the octonion
module:

    (a,b)(c,d) = (ac - conjugate(d)b, da + b conjugate(c))
    conjugate(a,b) = (conjugate(a), -b)
    |(a,b)|² = |a|² + |b|².

The Euclidean norm is not multiplicative in S and nonzero zero
divisors exist. A scalar of norm one satisfies both binary identities
p* p = p p* = 1, but these do not in general imply the inverse property
of multiplication operators. No associativity is assumed.

There are two useful classes of phases:

1. p = (u,0), where u is a unit octonion. Left multiplication sends
   (c,d) to (uc,du). Both components preserve norms, and applying
   p* restores the input by the inverse property in O.
2. q = (r,v), where r is real and r² + |v|² = 1. Expanding
   q*(q(c,d)) without reassociating octonion products of arbitrary
   triples gives

       (r² c + (c conjugate(v))v, r² d + v(conjugate(v)d))
       = (c,d).

   The analogous q(q*(c,d)) identity follows by replacing v with -v.
   These maps preserve the Euclidean norm: the cross terms in the
   squared norm of (rc - conjugate(d)v, rd + v conjugate(c))
   cancel since the two real inner products
   <c, conjugate(d)v> and <d, v conjugate(c)> both equal <dc,v>.
   The remaining terms sum to (r² + |v|²)(|c|² + |d|²).

Conjugation reverses products and is itself an isometry, so the
corresponding right multiplication maps also are isometries with
inverse given by conjugated phases.

For x=(a,b) != 0, let u = a/|a| (or 1 when a=0). Set

    p = (u,0)
    q = (|a|, b conjugate(u))/|x|.

Then q is of type 2, and

    q* (p* x) = |x|,    x = p(q |x|).

For right normalization use the same p and q = (|a|,bu)/|x|:

    (x p*) q* = |x|,    x = (|x| q)p.

For zero input use identity phases. This proves the phase lemma also
for zero divisors: it uses no inverse of a general sedenion.

## Real bidiagonal reduction

Let A = [[a,b],[c,d]]. All stars on matrices mean conjugate transpose.
Apply the left phase lemma independently to the two first-column
entries, collecting the phases in diagonal matrices D1 and D2:

    B = D2* (D1* A) = [[r1,x],[r2,y]],
    r1 = |a|, r2 = |c|.

With r = hypot(r1,r2), apply a real Givens rotation

    G = [[r1/r, r2/r],[-r2/r,r1/r]],
    T = G B = [[r,z],[0,w]].

Choose G=I if r=0. Apply the right phase lemma to z and put its
two phases in the second diagonal positions of E1 and E2 (their first
diagonal entries are 1). Then

    C = (T E1*) E2* = [[r,h],[0,t]],   h = |z|.

Finally apply the left phase lemma to t, collecting its phases in the
second diagonal positions of F1 and F2:

    H = F2* (F1* C) = [[r,h],[0,k]],   k = |t|.

Every step is an isometry of the real 64-dimensional space of matrix
entries. The real bidiagonal matrix H has an ordinary analytical SVD

    H = (U Sigma) V^T,    Sigma = diag(s1,s2),    s1 >= s2 >= 0.

The construction therefore covers zero first columns, repeated values,
singular real cores and arbitrary sedenionic zero-divisor entries.
For zero pivots the respective phases or rotation are identities.

## Seven-factor theorem and compression to six factors

Reversing the transformations exactly, with the indicated parentheses,

    A = D1 (D2 (G^T (((F1 (F2 H)) E2) E1))).

Whenever any one of three matrix factors is real, the matrix
associator vanishes: expand the matrix products in indices and use
central real scalar multiplication in each summand. In particular
one can collect real factors without assuming that multiplication of
general sedenionic matrices is associative.

Define

    J = D2 G^T
    K = F2 U
    L = V^T E2.

This yields the seven-factor theorem

    A = D1 (J (((F1 (K Sigma)) L) E1)).

Left multiplication by D1, J, F1, K and right multiplication by L, E1
preserve the norm on the space of matrix entries. For example J and K
are compositions of a diagonal phase operator and a real rotation;
the real factor makes this composition equal to the corresponding
matrix action. All six factors other than Sigma separately satisfy both
algebraic unitarity identities W*W=WW*=I.

For the compact version observe that Sigma is real, and hence

    F1 (K Sigma) = (F1 K) Sigma.

Put K6 = F1 K = (F1 F2) U. The product F1 F2 is diagonal and its
nontrivial entry is t/|t| (or 1 for t=0), a unit sedenion by the phase
lemma. Hence K6 is algebraically unitary: reassociate with the real
orthogonal U, and use the binary unit identities for the diagonal phase.
The six-factor theorem is

    A = D1 (J (((K6 Sigma) L) E1)).

The compact K6 need not act isometrically on arbitrary matrix entries.
The compression is valid for these constructed factors, not arbitrary
pairs of algebraically unitary matrices.

## Meaning of the diagonal values

In exact arithmetic the squared values of the real kernel H are

    lambda± = (r²+h²+k² ± hypot(r²-h²-k², 2rh))/2,
    s1² + s2² = ||A||_F²,
    s1 s2 = r k.

The implementation reuses the existing real analytical SVD rather
than subtracting nearly equal eigenvalues to obtain the smaller value.
The prescribed phase choices are deterministic. These diagonal values
are not asserted to be invariant under all possible phase reductions
or matrix transformations.

In particular, take x=e1+e10 and y=e4-e15 in the module's coordinate
basis. Then x y=0 although both are nonzero. The matrix diag(x,0) has
PF values (sqrt(2),0), but its real left-action operator additionally
annihilates the nonzero vector (y,0); the phase factorization does not
give the real operator SVD, its rank or condition number. Multiplication
of sedenionic matrices does not map to composition of the corresponding
real left-action operators. Do not interpret PF values as that spectrum.

A generic five-factor construction can instead solve linear equations
for inverse scalar actions when the required pivots are not zero
divisors, at the cost of losing norm preservation. It is not implemented
here, and the minimal universally sufficient number of factors remains
open. At the next Cayley-Dickson doubling, the proof of the phase lemma
no longer applies to arbitrary lower-dimensional components: multiplication
in S is not norm-composing. A further reduction would require additional
structured isometries. The result here does not establish that recursion.

## Rust API and numerical contract

Both representations use f64 and no additional dependencies.

```rust
use smallmatrix4::{
    sedenion::Sedenion as S,
    sedenion_pf_svd22::SedenionMatrix22 as M,
};
let x = S::from_components(core::array::from_fn(|i| {
    if i == 1 || i == 10 { 1.0 } else { 0.0 }
}));
let a = M::new([[x, S::from_real(2.0)],
                [S::from_real(3.0), S::from_real(4.0)]]);
let six = a.pf_svd().expect("verified six-factor decomposition");
let seven = a.pf_svd_isometric().expect("verified seven-factor decomposition");
let reconstructed = six.reconstruct();
assert_eq!(six.singular_values, seven.singular_values);
assert!((reconstructed.rows[0][0] - x).norm() < 1e-10);
```

The implementation scales by the largest absolute real input component
before taking norms. Phase directions are separately scaled to avoid
unnecessary overflow or underflow. The real 2×2 solver truncates very
small values at its precision-dependent threshold. All factors are
checked for both algebraic unitarity identities, and the reconstruction
and the Frobenius norm are checked in scaled coordinates with tolerance
2048 f64 machine epsilons. This is floating-point validation, not a
formal proof or a bound on the relative error of small singular values.
Nonfinite inputs or output, and failures of these checks (including
severe underflow after rescaling), return None. Very large or
subnormal input can still be beyond the representable output precision.

Run

    cargo test --test sedenion_pf_svd22_test

The tests cover coordinate-basis arithmetic, an explicit zero-divisor
pair, complete real basis checks for scalar and matrix-action
isometries, reconstruction for structured and deterministic dense
samples, comparison with real and octonion reference decompositions,
rank deficiency, and extreme scales. No external numerical library is
needed for the Rust tests.

## Background

- D. K. Biss, J. D. Christensen, D. Dugger, D. C. Isaksen,
  *Eigentheory of Cayley-Dickson algebras*, arXiv:0905.2987 (2009).
  https://arxiv.org/abs/0905.2987
  Describes the adjoints and eigenspaces of scalar multiplication
  operators, including sedenions. The matrix phase-factored
  construction above is not a priority claim.
- J. C. Baez, *The Octonions*, Bulletin of the AMS 39 (2002), 145–205.
