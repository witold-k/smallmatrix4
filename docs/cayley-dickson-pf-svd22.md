# A finite phase-factored 2×2 diagonalization for all Cayley-Dickson algebras

For an introductory explanation, full intermediate derivations, and a
worked example from scalar normalization to matrix reconstruction, see
[the step-by-step tutorial (Deutsch)](cayley-dickson-pf-svd22-tutorial-de.md).

This construction generalizes the coefficient-space isometric variant of
the octonionic and sedenionic PF decompositions. It is not a classical
SVD of the real linear operator associated with the matrix. No associative,
alternative or division-algebra property of higher Cayley-Dickson algebras
is assumed.

## 1. Scalar arithmetic

Write A_N for the real Cayley-Dickson algebra of dimension N = 2^n, and
h = N/2. Our convention is

    (a,b)(c,d) = (ac - conj(d)b, da + b conj(c))
    conj(a,b) = (conj(a), -b).

The recursive canonical basis is e_0 = 1, e_i = (e_i,0) for i < h,
and e_(h+i) = (0,e_i). Each product of basis elements is a signed basis
element with index i XOR j. The Euclidean coordinate norm is used
throughout; it need not be multiplicative.

Let L_i and R_i denote left and right multiplication by e_i, i > 0.
They are signed permutation matrices and satisfy L_i² = R_i² = -I.
For example, the induction for L_i uses

    L_(u,0)(a,b) = (u a, b u)
    L_(0,u)(a,b) = (-conj(b)u, u conj(a)).

For a lower imaginary basis element u, the first identity reduces the
square to the two lower basis squares. Squaring the second gives
(-(a conj(u))u, -u(conj(u)b)) = -(a,b), using the lower basis inverse
identities; this also works for u = 1. Right multiplication follows
by conjugation. This proves the identities at every doubling, not
just in alternative algebras.

Consequently L_i is skew-symmetric, and

    R_m(theta) = cos(theta) I + sin(theta) L_m
               = L_(cos(theta) + sin(theta)e_m)

is an orthogonal real rotation on A_N (notation R_m(theta) here refers
to a rotation, not right multiplication). Its inverse is the same
rotation with negative angle. Its scalar multiplier is a unit with
an isometric left and right action. This conclusion is **not** valid
for arbitrary unit scalars when N >= 16.

## 2. A four-coordinate sign filter

For 1 <= i < h define the operator

    D_i = L_i L_h L_(h+i)

(composition, rightmost first). Using the doubling formula,

    D_i(a,b) = (u(a u), (u b)u),  u = e_i in A_h.

The two maps negate precisely the real and u basis coordinates, and
fix every other basis coordinate: distinct imaginary basis elements
anticommute, and basis left and right squares are -I. Thus D_i is a
diagonal sign matrix, negative on Q_i = {0,i,h,h+i} and positive
elsewhere. In particular D_i² = I and every pair of D's commutes.

Fix 1 <= k < h. For N >= 16 we can choose i,j in [1,h) such that

    i != k, j != k, j != i, j != (i XOR k).

The matching x <-> x XOR k in [0,h) has at least four edges;
we select i and j on two different non-target edges.

Take m = k or m = h XOR k and X = L_m. X exchanges (with signs)
basis coordinates whose indices differ by XOR m. Conjugating X by
D_i changes the sign of X on precisely the edges with one endpoint
in Q_i. D_j does the same for Q_j. Both sign changes occur
simultaneously exactly on the edges within Q_k: modulo h these are
the target edge {0,k}. Outside that edge, the non-target affected
edges for i and j are disjoint.

All four operators X, D_i X D_i, D_j X D_j,
D_i D_j X D_j D_i commute: they are scalar multiples of the same
skew 2×2 block on each coordinate pair. Therefore

    Y = (X - D_i X D_i - D_j X D_j + D_i D_j X D_j D_i)/4

equals X restricted to Q_k, and is zero on its complement. For t = theta/4,

    exp(theta Y) =
      R_m(t) D_i R_m(-t) D_j R_m(t) D_i R_m(-t) D_j.

Every R_m and every basis multiplier in a D is an orthogonal scalar
multiplication on the full algebra. The expression uses 16 elementary
scalar phases (four rotations and four triples). It is exactly a
rotation on the four target coordinates and identity elsewhere.
No matrix exponential is computed in the implementation.

## 3. Local quaternion phases and scalar normalization

The quartet Q_k spans a quaternion subalgebra, with ordered basis

    (1, e_k, e_(h XOR k), -e_h).

In fact the two anticommuting imaginary generators have product -e_h,
and the basis square identities give the quaternion table. The two
filtered rotations from section 2 act there as quaternionic left
multiplications exp(theta i) and exp(theta j).

Every unit quaternion q=(a,b,c,d) has an Euler representation

    q = exp(alpha i) exp(beta j) exp(gamma i)
    p = atan2(b,a), z = atan2(d,c)
    beta = atan2(hypot(c,d), hypot(a,b))
    alpha = (p+z)/2, gamma = (p-z)/2.

Either argument can be arbitrary when its corresponding coordinate
pair vanishes. Hence a local quaternion multiplication can be
expanded into 3 × 16 = 48 elementary scalar phases. This bound is a
constructive upper bound, not a minimal factor count.

For any vector x in A_N, proceed through k=1,...,h-1. Let v be its
current quaternion coordinates on Q_k. If v is nonzero, left
multiply the quartet by conj(v/|v|), leaving other coordinates
unchanged. This replaces v by (|v|,0,0,0).
An already nonnegative real quartet needs no step. Subsequent
quartets overlap the previous quartet only in the common indices
0,h, so the eliminated coordinates k and h+k are never reintroduced.
After the last quartet, only the nonnegative real coordinate remains.

This proves a **finite isometric left phase normalization** for every
N >= 16, with at most h-1 local quaternion actions or 48(h-1)
elementary scalar factors. The right phase normalization follows by
conjugation, since conj(p x) = conj(x) conj(p).
For N = 1,2,4,8 the norm-composing algebra permits the usual single
unit scalar phase (the zero vector needs none).

The implementation stores the index and four real quaternion
coordinates per local step; the compact action touches only four
coordinates per step. Normalization, storage and application are
O(N) in dimension. Explicit dense expansion is optional and costs
O(N²) storage; general dense Cayley-Dickson multiplication uses
the recursive XOR signs and is not required by the compact path.
The bound counts scalar multiplications, not arithmetic FLOPs.

## 4. Reduction of a 2×2 matrix

For A = [[a,b],[c,d]], let P0 and P1 be left phase sequences that
normalize a and c separately. Apply each sequence to **both** entries
in its corresponding row. This gives a first column (|a|,|c|).
An ordinary real row rotation G turns that column into (r,0)
where r = hypot(|a|,|c|). The result is upper triangular.

Construct a right phase sequence E normalizing the upper-right
entry, and apply E to the entire second column.
Construct a left phase sequence F normalizing the lower-right
entry and apply F to the entire second row. Both operations preserve
the already established real first column and zero below its pivot.
We have reduced A to a nonnegative real bidiagonal matrix H:

    H = [[r,s],[0,t]],    r,s,t >= 0.

Use the existing analytical real kernel H = (U Sigma) VH.
The stored decomposition reconstructs A in the exact reverse order:

    H = (U Sigma) VH
    undo F on the second row
    undo E on the second column
    apply transpose(G) on the rows
    undo P0 on the first row and P1 on the second row.

Each undo operation itself reverses a sequence of orthogonal
actions. An expanded left or right phase list is returned in
**application order**. Its inverse applies the conjugated factors
in reverse order. Combining factors into an ordinary unparenthesized
Cayley-Dickson product changes the operator in general.

There are at most four scalar-normalization sequences, three real
orthogonal matrix operations (row rotation G, U and VH), and the
real diagonal Sigma. For N >= 16 that is at most 4 × 48(h-1)
elementary scalar phases before any simplification. Compact storage
and execution take O(N), with no iterative convergence loop, no
inverse of an arbitrary scalar and no eigensolver of dimension N.
Existing specialized octonion and sedenion implementations can
use fewer scalar phases; they are left unchanged.

## 5. Rust API

    use smallmatrix4::{
        cayley_dickson::CayleyDickson,
        cayley_dickson_pf_svd22::CayleyDicksonMatrix22,
    };

    type Cd = CayleyDickson<32>;
    let a = CayleyDicksonMatrix22::new(
        Cd::basis(3) + Cd::basis(10), Cd::basis(7),
        Cd::basis(17), Cd::from_real(2.0),
    );
    let f = a.pf_svd().unwrap();
    let reconstructed = f.reconstruct();
    let values = f.singular_values;
    let factors_in_application_order = f.initial_left[0].expanded_left_factors();

The same API covers N=1,2,4,8,16,32,64,... without specializations
for individual large dimensions. Invalid dimensions panic at scalar
construction; arbitrary finite input is supported in exact arithmetic.

## 6. Meaning and numerical limitations

- The entire factorization acts by orthogonal transformations on
  the 4N-dimensional real coefficient space of the matrix. In
  exact arithmetic the Frobenius norm is preserved:
  sigma_1² + sigma_2² = sum of the squared entry norms.
- The two PF values describe the real core selected by this
  construction. They are **not in general** the invariant singular
  values of the associated real 2N × 2N matrix of left multiplication
  operators. We claim neither uniqueness under different phase
  choices nor an ordinary rank characterization, nor an SVD
  algorithm for arbitrary real matrices.
- From N >= 16, zero divisors are allowed: all inverses required here
  are inverses of orthogonal maps, not division by a general scalar.
- Compact quartet operations use normalized quaternion coefficients,
  without trigonometry; atan2 and sin_cos occur only when expanding
  the sequence (in addition to the preexisting real SVD kernel).
- The f64 implementation scales the input and validates the actual
  real reduction and scaled reconstruction. Relative tolerance grows
  with the number of quartet steps. The existing real SVD kernel
  truncates a sufficiently small second singular value. Extreme
  output values may overflow (returning None) or round in the
  subnormal regime. No guarantee of high relative accuracy for tiny
  PF values is made.
- The factor bound and O(N) compact cost do not assert optimality
  or measured performance superiority. This is a constructive
  derivation, not a claim of research priority.

Regression tests: cargo test --test cayley_dickson_pf_svd22_test.
