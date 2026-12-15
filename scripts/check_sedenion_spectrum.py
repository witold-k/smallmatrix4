"""Exact certificate for docs/sedenion-operator-spectrum.md. Requires SymPy."""
from functools import lru_cache

from sympy import Matrix, eye, zeros


@lru_cache(None)
def basis_product(n, i, j):
    """Return sign and index using the pair law, independently of Rust."""
    if n == 1:
        return 1, 0
    h = n // 2
    if i < h and j < h:
        return basis_product(h, i, j)
    if i < h:
        s, k = basis_product(h, j-h, i)
        return s, h+k
    if j < h:
        s, k = basis_product(h, i-h, j)
        return (s if j == 0 else -s), h+k
    s, k = basis_product(h, j-h, i-h)
    return (-s if j == h else s), k


def left(n, terms):
    result = zeros(n)
    for i, coefficient in terms.items():
        for j in range(n):
            sign, k = basis_product(n, i, j)
            result[k, j] += sign * coefficient
    return result


def operator(n, entries):
    a, b, c, d = [left(n, terms) for terms in entries]
    return a.row_join(b).col_join(c.row_join(d))


def main():
    entries = [{2: 2, 14: 2}, {8: 2, 12: 2}, {1: 2, 8: 1}, {4: 3, 12: 1}]
    m = operator(16, entries)
    g = m.T * m
    f = g.charpoly().as_poly()
    assert m.det() == 11267997696000 and g.trace() == 496
    assert f.degree() == 32 and f.gcd(f.diff()).degree() == 0
    print("det(M) =", m.det(), "trace(G) =", g.trace())
    for prime, target in [(107, [32]), (37, [1, 31]), (23, [2, 13, 17])]:
        reduced = f.set_modulus(prime)
        assert reduced.gcd(reduced.diff()).degree() == 0
        coefficient, factors = reduced.factor_list()
        reconstructed = reduced.one * coefficient
        for factor, exponent in factors:
            assert exponent == 1 and factor.is_irreducible
            reconstructed *= factor
        degrees = sorted(factor.degree() for factor, _ in factors)
        assert reconstructed == reduced and degrees == target
        print("mod", prime, "irreducible degrees", degrees)

    # Embedded octonionic entries give independent left and right actions.
    embedded = [{0: 1}, {1: 1}, {2: 1}, {4: 2}]
    big = operator(16, embedded)
    order = [16*r + 8*h + i for h in range(2) for r in range(2) for i in range(8)]
    grouped = big.extract(order, order)
    small = operator(8, embedded)
    conjugated = [{i: (-v if i else v) for i, v in term.items()} for term in embedded]
    j = -eye(16)
    j[0, 0] = j[8, 8] = 1
    assert grouped == Matrix.diag(small, j * operator(8, conjugated) * j)
    print("Embedded octonion block identity verified.")


if __name__ == "__main__":
    main()
