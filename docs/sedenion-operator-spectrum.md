# What changes for a 2×2 matrix of sedenions?

See the [German step-by-step derivation](operator-svd-tutorial-de.md)
for worked examples and the exact criterion for two sedenion diagonal blocks.

Left multiplication on a pair of sedenions is a real 32×32 operator M.
Its Gram matrix G = M^T M determines the squared singular values.
The [octonion solver](octonion-operator-svd.md) relies on norm composition
and fourfold spectral multiplicities. Both properties can fail here.

## A small exact counterexample

Use zero-based indices in the library's Cayley-Dickson basis. Take

    a = 2 e2 + 2 e14,    b = 2 e8 + 2 e12,
    c = 2 e1 +   e8,     d = 3 e4 +   e12.

Each entry has just two nonzero components. For this single matrix,

    det(M) = 11267997696000,    trace(G) = 496.

All 32 singular values are positive and distinct. The smallest is about
0.06788237 and the largest about 5.90834325. The proof uses exact
integer and finite-field arithmetic so that even a close pair of values
cannot be mistaken for a repeated value.

### A short proof that no multiplicity survives

Let v be the first coordinate vector. The 32 columns v, Gv, ..., G^31 v
are independent modulo 107, as checked by elimination in
[the Rust test](../tests/sedenion_operator_spectrum_test.rs).
Their integer determinant is therefore nonzero over the rationals.
A polynomial annihilating G must have degree at least 32. Since G is
real symmetric its minimal polynomial has only simple roots, hence
there must be 32 different eigenvalues. The nonzero determinant of M
excludes zero.

In particular no fixed repeated scalar blocks of size greater than
one can represent the spectrum of every such matrix. Even using
two ordinary sedenion diagonal multipliers cannot cover this example.
For a nonzero sedenion x, L_x^T = L_conj(x) by the signed basis
identities. The Gram operator L_x^T L_x has eigenvalue |x|² on 1
and x, since conj(x)x = |x|² and x² lies in span(1,x). These two
directions are independent unless x is real, in which case every
direction has that eigenvalue. A zero multiplier is also repeated.
Orthogonal outer factors preserve these repetitions.

### Stronger result for formulas in radicals

Let f(X) = det(X I - G). The [Rust integration test](../tests/sedenion_operator_spectrum_test.rs)
constructs M by the integer basis multiplication rule and checks the
following square-free modular factor degrees. It computes the
characteristic polynomial directly over each prime field by similarity
to upper Hessenberg form and a determinant recurrence. This avoids
division by polynomial degrees, which is essential modulo 23.

The [finite-field helper](../tests/support/modular_polynomial.rs)
uses the Euclidean algorithm to verify square-freeness. For each k
from 1 through 32 the degree of gcd(f, X^(p^k)-X) is the sum of the
degrees of all irreducible factors whose degrees divide k. Subtract
the already counted proper divisors and divide by k to obtain the
number of irreducibles of degree k. This certifies the factor degrees
without computing the explicit factor coefficients. The calculation
uses only exact small-integer modular arithmetic; it does not depend
on a symbolic algebra package.

| Prime | Degrees of distinct irreducible factors |
|---:|:---|
| 107 | 32 |
| 37 | 1, 31 |
| 23 | 2, 13, 17 |

Irreducibility modulo 107 proves irreducibility over the rationals
because f is monic. Its Galois group acts transitively on the roots.
By [Dedekind's cycle theorem](https://kconrad.math.uconn.edu/blurbs/gradnumthy/galois-Q-factor-mod-p.pdf),
each square-free modular factorization supplies a permutation of the
listed cycle type in the Galois group.

1. The 31-cycle fixes one point and acts transitively on all other
   points. Together with transitivity this proves double transitivity.
2. Raising the permutation of type (2,13,17) to the odd power 221
   leaves a single transposition.
3. Double transitivity conjugates that transposition to every other
   transposition. They generate the full symmetric group S32.

This group is not solvable. Thus even for this one integer input no
formula using rational arithmetic and radicals alone can give the
entire spectrum. Squaring any radical expressions for all singular
values would provide such expressions for all roots of f. This also
excludes an algorithm using only those operations and fixed-size
analytical 2×2 SVD kernels expressible in radicals. It does not exclude
numerical SVD, arbitrary special functions or the existing PF-SVD
of the matrix coefficients. No general limitation on all uses of
inverse trigonometric functions is inferred here.

## An exact reduction that does survive

Suppose all four entries are embedded octonions (a,0). For sedenion
input (x,y) the product rule gives

    (a,0)(x,y) = (a x, y a).

Group the two lower octonions of the input pair first, then the two
upper ones, and permute the output coordinates the same way. The
operator splits into two independent real 16×16 blocks. Write B for
the 2×2 octonion matrix and J for componentwise octonion conjugation
on two octonions. Then the two blocks are

    M(B),    J M(conj(B)) J,

where conj(B) is entrywise conjugation without transposition. This
follows from y a = conj(conj(a) conj(y)). Both blocks can therefore
be handled by the new octonion operator SVD. Apply J to both frames
of the second block, combine, undo the grouping permutation and sort
the singular triples. The certificate checks the block identity on
the separating octonion example. For general entries (a,b), the
terms involving b couple the two blocks again.

## Reproducing the results

From the repository root, run

    cargo test --test sedenion_operator_spectrum_test
    cargo test --test sedenion_operator_spectrum_test exact_galois_certificate -- --nocapture

The same Rust test suite verifies the determinant by fraction-free
integer elimination, the cyclic vector, agreement with the library's
sedenion product, the embedded octonion block identity and the
single-multiplier spectrum through exact Gram identities. No new
dependencies or external scripts are needed. The general
32×32 numerical SVD is outside the scope of this investigation.

For background on the spectrum of a **single** Cayley-Dickson left
multiplier see Biss, Christensen, Dugger and Isaksen,
[Eigentheory of Cayley-Dickson algebras](https://arxiv.org/abs/0905.2987).
The integer witness and modular calculations above concern the coupled
2×2 problem and are provided here with no claim of historical priority.
