# Full operator SVD for a 2×2 octonion matrix

See the [German step-by-step derivation](operator-svd-tutorial-de.md)
for worked examples and the exact criterion for two sedenion diagonal blocks.

For two input octonions x,y we want the action

    (x,y) -> (a x + b y, c x + d y).

Stack their real coordinates, first x then y, in Octonion::components
order. The real matrix M has four 8×8 blocks of left multiplication.
The new solver returns real orthogonal U,V and a nonnegative descending
diagonal such that M = U diag(s) V^T, including the null spaces.
Each of the four values from the [spectrum derivation](octonion-operator-spectrum.md)
occurs four times, counting coincidences. This diagonal can be grouped
into four scalar blocks of size four. Two ordinary octonion multipliers
could only give two stretches, because octonion norms compose.

## Using the API

```rust
use smallmatrix4::{octonion::Octonion as O, pf_svd22::OctonionMatrix22};

let e = |i: usize| O::from_components(core::array::from_fn(
    |j| if i == j { 1.0 } else { 0.0 }
));
let a = OctonionMatrix22::new([[e(0), e(1)], [e(2), e(4).scale(2.0)]]);
let svd = a.operator_svd().expect("verified real operator SVD");
let m = a.real_operator();
let r = svd.reconstruct();
for (x, y) in m.iter().flatten().zip(r.iter().flatten()) {
    assert!((x - y).abs() < 1e-12);
}
for (k, s) in svd.singular_values.iter().enumerate() {
    // Right vector k is svd.vt[k]. Left vector k is column k of svd.u.
    println!("{k}: {s}");
}
```

All arrays are row-major. The Rust type is
`octonion_operator_svd::OctonionOperatorSvd`. The less expensive
`operator_singular_values()` still returns just four values.
The algebraic `pf_svd()` has a different reconstruction contract.

## 1. Move three rotations out of the matrix

Write each entry as its length r times a unit direction. Use direction
1 for zero. Let A,B,C,D be the left actions of these unit directions.
They are real orthogonal by norm composition, and their transposes are
left actions of the conjugate directions. Products below compose real
operators, with the rightmost acting first. Set

    P = diag(A^T, C^T),     R = diag(I, B^T A).
    P M R = [[ra I, rb I], [rc I, rd Q]],    Q = C^T D B^T A.

The equalities follow by cancellation of adjacent inverse operators.
For example A^T B B^T A = I. Never combine octonion factors first.

## 2. Split the remaining rotation into two four-planes

A direct split via the two eigenvalues of (Q+Q^T)/2 would divide by
their difference. The implementation uses a frame construction to avoid
this division and to cover a repeated eigenvalue without a special solver.

Use the Clifford matrices Gamma(x) defined in the spectrum notes.
Pick four orthonormal octonions f0,...,f3 spanning a real four-plane W
containing the four unit directions. If fewer than four directions are
independent, complete them with projected coordinate axes. The upper block
of Gamma(f0) Gamma(f1) Gamma(f2) Gamma(f3) is

    K = L(f0)^T L(f1) L(f2)^T L(f3).

The four Gamma factors anticommute in pairs and square to I. Reversal
takes six swaps, so K is symmetric and K² = I. Conjugation by the
product of one Gamma inside W and one perpendicular to W flips K and
preserves the two chiral blocks. Hence both eigenspaces have dimension
four. Their orthogonal projectors are (I+K)/2 and (I-K)/2.

The four-factor Clifford product defining Q uses only vectors in W.
The volume element of W anticommutes with each such vector, so it
commutes with the even product. Thus Q preserves both sectors.
Reversal cancels the grade-two part of the product. The remaining
grades zero and four lie in the span of I and K, since W is four
dimensional. Consequently on either sector

    (Q+Q^T)/2 = t I,       (Q-t I)^2 = -(1-t²) I.

The second identity follows by multiplying Q+Q^T = 2t I by Q.
It holds even if the two sectors have equal t.

## 3. Treat each sector as two complex coordinates

Choose a unit x from the projected coordinate axes, taking the largest
residual. Compute t = <x,Qx>, h = ||Qx-tx||. When h > 0 put

    y = (Qx-tx)/h,     z = t + i h.

Then Qx = tx + hy and Qy = -hx + ty. In the plane (x,y), Q acts as
complex multiplication by z. The perpendicular complement in the sector
is also invariant, so repeat once there. When h = 0, Q is +I or -I on
the entire sector and any orthonormal pairing works. This supplies two
copies of the same complex matrix per sector,

    H = [[ra, rb], [rc, rd z]].

Use Matrix22<Complex<f64>>::svd() once for each sign of K.
The resulting complex singular vectors can be used twice in that
sector. For each pair (x,y), replace a complex coefficient w by
Re(w)x + Im(w)y. The second real vector uses (y,-x), which multiplies
both complex vectors by i. This yields four real singular triples
per complex singular value, counting both pairs. Two sectors times two
values times four copies give all sixteen vectors on each side.

Finally transform each left vector by P^T and each right vector by R.
Sort the triples together. This constructs both frames even for zero
values, without dividing by a vanishing singular value.

## Numerical contract

The solver scales by the largest real input component. Frame construction
uses two orthogonalization passes and pivoting. A residual direction of
length at most 64 machine epsilons is treated as dependent. A projected
rotation sine at most 128 epsilons is treated as zero. The complex kernel
can truncate a second value at 32 epsilons relative to its first value.
No convergence loop or external linear algebra library is used.

The scaled reconstruction and both frame Gram matrices must have maximum
absolute entry error at most 8192 f64 epsilons. Nonfinite input, failed
checks, overflow in the returned values or nonfinite reconstruction
produce None. Underflow may lose small values at extreme scales. Bases in
multiple singular spaces need not vary continuously. The construction
makes no claim about uniqueness of a choice of singular vectors.

Run `cargo test --test octonion_operator_svd_test` for direct checks of
the forward and adjoint actions, orthogonality, reconstruction, spectrum,
zero patterns, nearly deficient spans and extreme scales. The
[16-dimensional investigation](sedenion-operator-spectrum.md) explains
why the sector count does not generalize to all sedenion matrices.
