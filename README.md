# smallmatrix4

One of my first Rust projects, now a personal playground for studying
small-matrix algebra and analytical numerical algorithms. The emphasis is
on readable mathematics, explicit assumptions and reproducible experiments,
rather than production readiness or maximum performance.

## Scope

| Scalar algebra | 2×2 matrices | 3×3 matrices | Analytical SVD |
| --- | --- | --- | --- |
| Real (f32/f64) | Yes | Yes | Specialized and generic |
| Complex (f32/f64) | Yes | Yes | Specialized and generic |
| Hamilton quaternions | Generic | Generic | Generic |
| Octonions (f64) | Experimental | — | PF-SVD and operator values |
| Sedenions (f64) | Experimental | — | Six-/seven-factor PF-SVD |
| GF(2) | Packed | Packed | Not claimed |
| Z/8Z | Packed | Packed | Discrete experiment only |

No external numerical library is required. The crate uses serde.

## Build and reproduce

```sh
cargo build
cargo test
cargo clippy
cargo doc --no-deps
```

Alternatively, run `just`. Use `cargo test --release` for the larger
exhaustive discrete tests. Randomized regression cases use deterministic
seeds. Tests are evidence of numerical behavior, not mathematical proofs.

## Generic analytical SVD

```rust
use smallmatrix4::{matrix33generic::Matrix33, quaternion::Quaternion};
use smallmatrix4::scalar::SvdScalar;

type Q = Quaternion<f64>;
let a = Matrix33::new([
    [Q::new(1., 2., 0., 0.), Q::new(0., 0., 1., 0.), Q::from_real(2.)],
    [Q::from_real(0.), Q::from_real(3.), Q::new(0., 0., 0., 1.)],
    [Q::from_real(2.), Q::from_real(1.), Q::from_real(4.)],
]);
let s = a.svd().expect("verified numerical decomposition");
let reconstructed = s.u * Matrix33::diagonal(s.singular_values.map(Q::from_real)) * s.vh;
```

The generic API returns an optional decomposition A = U diag(s) V*.
Singular values are real, nonnegative and descending; V* is already
the adjoint. The 2×2 algorithm uses one analytical Hermitian rotation.
The 3×3 algorithm solves a Hermitian cubic using the Moore determinant,
isolates one eigenvector with a spectral projector and solves its
two-dimensional complement analytically. Neither uses an iterative
eigensolver. See [the 3×3 derivation](docs/generic-svd33.md).

The scalar traits distinguish associative rings, normed rings, adjoints
and the stronger central real action required by SVD. Multiplication
need not commute. Quaternion vectors are right modules; projection
coefficients multiply on the right.

## Specialized algorithms

The original real and complex APIs remain available for comparison.
`Matrix2D::svd_scalar` uses two proper rotations and a signed second
diagonal value; its sign encodes the determinant sign. The ordinary
SVD instead returns nonnegative singular values. The complex 2×2
algorithm uses a phase-adjusted Gram rotation and determinant phase.
The specialized 3×3 real and complex algorithms share a cubic kernel
using complex cross products and an analytical plane rotation.
They are retained as independent implementations, not aliases of the
generic algorithms. See [algorithm notes](docs/algebra-and-algorithms.md).

## Discrete algebra

GF(2) arithmetic uses addition modulo two, not Boolean OR.
Signed modulo-eight entries represent residue classes by integers
from -4 through 3. Packed storage is row-major, with one or three bits
per entry. Vector multiplication is componentwise; matrix multiplication
is row-by-column. The executable explores orthogonal diagonal
factorizations over Z/8Z; it does not implement a general discrete SVD.

## Numerical limitations and open questions

- Gram matrices square the condition number. Small singular values may
  lose relative accuracy; generic algorithms truncate values below
  32 machine epsilons relative to the dominant value.
- Generic algorithms check scaled reconstruction and both unitarity
  identities, returning None on failure. Specialized 3×3 APIs return
  false on detected failure. Specialized 2×2 APIs have different contracts.
- Extreme input norms or output singular values may overflow or underflow.
- Legacy Matrix2D::from_arrays and calc_v_core contain unresolved
  square-root expressions; their intended mathematical contract needs
  clarification before changing them. Inversion is unchecked.
- No performance superiority is claimed without benchmarks.

## Project status

Experimental, educational and research-oriented. There is no release
schedule or production guarantee. New generic 3×3 and scholarly-review
changes require local build, test and Clippy verification.

## Octonionic phase-factored SVD (experimental)

The separate f64 API implements A = D ((U Sigma) VH), not a classical
three-factor SVD. See [the full derivation and limitations](README-PF-SVD.md).
No iterative solver is used.

The distinct real-operator spectrum is available via
`OctonionMatrix22::operator_singular_values()` and is derived in
[the operator spectrum notes](docs/octonion-operator-spectrum.md).
Its Rust-only regression tests run with
`cargo test --test octonion_operator_test` (or ordinary `cargo test`).

## Sedenionic phase-factored decomposition (experimental)

The separate f64 `SedenionMatrix22` API implements a universal six-factor
decomposition via `pf_svd()` and a seven-factor decomposition with
entry-space isometries via `pf_svd_isometric()`, including zero divisors.
Both reduce to the existing analytical real 2×2 SVD; neither is the
classical SVD of the associated real 32×32 operator. The new scalar
and matrix types do not implement the associative Ring traits.

See [the derivation, exact reconstruction parentheses and limitations](docs/sedenion-pf-svd22.md).
Run `cargo test --test sedenion_pf_svd22_test` for arithmetic, phase,
reconstruction, isometry and extreme-scale regression tests.

## General Cayley-Dickson phase-factored decomposition (experimental)

`CayleyDickson<N>` and `CayleyDicksonMatrix22<N>::pf_svd()` generalize
the coefficient-space isometric PF-SVD to every power-of-two dimension
(`N = 1, 2, 4, 8, 16, 32, 64, ...`). A constructive sign-filter
identity isolates local quaternion rotations, each expressible as a
finite sequence of isometric Cayley-Dickson scalar multiplications.
Compact phase construction, storage and reconstruction cost O(N);
explicit scalar phase expansion is optional. No iterative solver or
division by a general scalar is required.

See [the general derivation, API and limitations](docs/cayley-dickson-pf-svd22.md).
For a detailed, beginner-friendly German walkthrough, including the complete
sign-filter proof and a worked 16-dimensional example, see
[the step-by-step tutorial (Deutsch)](docs/cayley-dickson-pf-svd22-tutorial-de.md).
As with the specialized PF methods, the two real core values are not in
general the classical singular values of the associated real operator.
Run `cargo test --test cayley_dickson_pf_svd22_test` for regression tests.

## Full octonion operator SVD and the 16-dimensional case

[Deutsch: Schritt für Schritt zur Operator-SVD](docs/operator-svd-tutorial-de.md) erklärt
beide Herleitungen und zeigt, wann zwei beliebige Sedenionen auf der
Diagonale ausreichen.

`OctonionMatrix22::operator_svd()` returns the full real 16×16 SVD of
the left action on two octonions. It constructs both singular frames
using two analytical complex 2×2 SVDs. See the [derivation, Rust example
and numerical checks](docs/octonion-operator-svd.md).

For sedenions the real operator has size 32×32. An [exact integer
example](docs/sedenion-operator-spectrum.md) has 32 distinct singular
values and Galois group S32 for its Gram polynomial. The notes include
a reproducible Rust-only certificate (`cargo test --test
sedenion_operator_spectrum_test`) and a reduction for embedded octonion
entries. No additional dependencies are required.
The separate phase-factored decompositions remain available.

## Recursive matrix sign (experimental, Rust only)

[German introduction with worked examples and test results](docs/block-sign-de.md).
Use `block_sign::BlockSign` for analytical signs of nested real
`Matrix22` blocks with exchange symmetry. For general symmetric inputs
with known spectral bounds, `block_sign::rational_sign` evaluates a
fixed rational approximation using real QR and recursive triangular
solves. Neither routine computes a full SVD. Run `cargo test --doc block_sign`
and `cargo test --test block_sign_test -- --nocapture`.
