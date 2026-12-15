# Closed-form phase-factored SVD of 2×2 octonionic matrices

PF-SVD is a working name, not a claim of established terminology or novelty.
The decomposition is algebraic, not the SVD of the real 16×16 operator.

## Algebra and conventions

Use the Cayley-Dickson convention (a,b)(c,d) = (ac - conjugate(d)b,
da + b conjugate(c)), with quaternion components. Conjugation is
(conjugate(a),-b). The Euclidean norm is multiplicative. Octonions are
alternative, not associative; Artin's theorem implies that any two
elements generate an associative subalgebra. We deliberately do not
implement the associative Ring or SvdScalar traits for octonions.

## Existence theorem and construction

For A = [[a,b],[c,d]], set alpha = a/|a| and gamma = c/|c|, using 1
when the respective entry is zero. Define D = diag(alpha,gamma).

The inverse property of the octonions gives, entry by entry,

    B = D* A = [[|a|, conjugate(alpha)b],
                [|c|, conjugate(gamma)d]]
    A = D B.

The first column is real. Write x and y for the second-column entries.
By Artin's theorem x and y belong to an associative subalgebra of O.
More explicitly, take i along a nonzero imaginary part, take j along
the component of the other imaginary part orthogonal to i, and put
k = ij. If the imaginary parts are dependent, complete with any
orthogonal imaginary unit; if both vanish, choose any quaternion frame.
The span of 1,i,j,k is a copy of H. In particular, i²=j²=k²=-1 and ij=k.
Encode B in this frame, using real Euclidean inner products.

Apply the existing analytical quaternion 2×2 SVD to the encoded B.
For its columns X,Y define p=||X||², q=||Y||², z=X*Y, r=|z|.
The squared singular values are

    lambda± = (p+q ± sqrt((p-q)²+4r²))/2.

The phase conjugate(z)/r (or 1 if r=0) and angle
atan2(2r,p-q)/2 define a single plane rotation. The implementation
recovers the singular values from rotated column norms and projections
rather than subtracting nearly equal eigenvalues. Orthogonal completion
handles rank deficiency. Decode the quaternion factors into O.

Consequently, in exact arithmetic,

    A = D ((U Sigma) VH),

where Sigma is real, diagonal, nonnegative and descending.
D, U and VH each satisfy both algebraic unitarity identities.
U and VH belong to the same associative subalgebra. The parentheses
are essential: in general D U cannot be combined into one unitary factor.
The proof also covers zero matrices, zero first-column entries, repeated
values and rank deficiency, using the corresponding quaternion SVD.

## Meaning of the diagonal values

These are the singular values of B, not the real operator defined by A.
Their squared sum is the squared Frobenius norm of A. With the specified
phase convention the construction is deterministic; invariance under
arbitrary alternative phase reductions or matrix transformations is not
claimed. In particular the real operator may have four distinct singular
values, whereas this decomposition has only two diagonal values.

## Gram identity and uniqueness

Put p=|a|²+|c|², q=|b|²+|d|² and z=conjugate(a)b+conjugate(c)d.
The diagonal entries of B*B equal p and q by norm composition.
For a nonzero a, the first-row contribution to its off-diagonal entry is
|a|(conjugate(alpha)b)=conjugate(a)b, since |a| is real.
For a=0 both contributions vanish. The second row is identical.
Thus B*B=A*A exactly, without reassociating any three octonions.

Consequently the ordered nonnegative PF values are uniquely determined
by A*A, with squared sum p+q and squared product pq-|z|².
This is a uniqueness statement for the prescribed reduction, not for
arbitrary four-factor decompositions or arbitrary row phase changes.

## Numerical implementation

The separate Octonion and OctonionMatrix22 types use f64. Input is scaled
by its largest entry norm. The frame uses a second orthogonal projection
and a deterministic coordinate completion for nearly collinear imaginary
parts. The existing quaternion solver truncates very small singular
values. Reconstruction and both unitarity identities of every factor
are checked at scaled tolerance 1024 machine epsilons. Nonfinite norms,
nonfinite output or failed checks return None. Extreme norms can overflow
and tiny values can underflow. This is a fixed finite algorithm, with no
convergence loop or iterative fallback. Floating-point verification is
not an exact arithmetic proof.

## Usage

```rust
use smallmatrix4::{octonion::Octonion as O, pf_svd22::OctonionMatrix22};
let a = OctonionMatrix22::new([
    [O::from_real(1.0), O::from_components([0.,1.,0.,0.,0.,0.,0.,0.])],
    [O::from_components([0.,0.,0.,0.,1.,0.,0.,0.]), O::from_real(2.0)],
]);
let factors = a.pf_svd().expect("verified PF-SVD");
let reconstructed = factors.reconstruct();
```

## References

- J. C. Baez, The Octonions, Bulletin of the AMS 39 (2002), 145–205.
- F. Zhang, Quaternions and matrices of quaternions, Linear Algebra and
  its Applications 251 (1997), 21–57.
- The construction above follows directly from the inverse property,
  Artin's theorem and the quaternion SVD. No priority claim is made.
