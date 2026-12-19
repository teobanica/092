#!/usr/bin/env python3
"""Additional exact checks for the two rows of the final size table."""

from math import comb
from arf import matrix, identity, mul, sphere


def check_polynomial(f, s, m, p):
    """Recover the binomial coefficients by finite differences at zero."""
    values = [f(d) for d in range(s)]
    coefficients = []
    while values:
        coefficients.append(values[0])
        values = [b-a for a, b in zip(values, values[1:])]

    # Build t = diag(1,H,1) and the two strictly upper triangular marks.
    k = s + 2
    t, inv = identity(k), identity(k)
    for i in range(1, s):
        t[i][i + 1] = 1
        for j in range(i + 1, s + 1):
            v = (-1)**(j - i)
            inv[i][j] = v % p if p else v
    A = matrix(k)
    for j, v in enumerate(coefficients):
        v = v % p if p else v
        if v:
            A[0][s-j] = v
    B = matrix(k, [(s, k-1, 1)])
    x = {1: t, 2: mul(A, t, p), 3: mul(B, t, p)}
    y = {1: inv, 2: matrix(k), 3: matrix(k)}
    sphere(x, y, p)
    assert all(i <= j for U in [*x.values(), *y.values()]
               for i, row in enumerate(U) for j in row)

    for u, w, sign in ((t, inv, 1), (inv, t, -1)):
        C = B
        for d in range(m + 1):
            v = f(sign*d)
            v = v % p if p else v
            expected = matrix(k, [(0, k-1, v)] if v else [])
            assert mul(A, C, p) == expected
            assert mul(C, A, p) == matrix(k)
            C = mul(mul(u, C, p), w, p)


def check_triangular(m):
    # f(d) = binom(d+m-1,2m-1) has 2m-1 consecutive roots and f(m) = 1.
    def f(d):
        a = d + m - 1
        return comb(a, 2*m-1) if a >= 0 else -comb(2*m-2-a, 2*m-1)

    assert all(f(d) == 0 for d in range(1-m, m)) and f(m) == 1
    for p in (0, 2, 3, 5, 7):
        check_polynomial(f, 2*m, m, p)

    # Over Q the second row has roots +1,-1,...,+(m-1),-(m-1).
    def g(d):
        answer = 1
        for r in range(1, m):
            answer *= d*d-r*r
        return answer

    assert all(g(d) == 0 for d in range(1, m)) and g(0) != 0
    check_polynomial(g, 2*m-1, m, 0)


def check_adjoints(m):
    # Check the orbit of the projection P up to the first noncommuting
    # translate. Scaling each orbit vector does not change its line.
    # The last two columns of the unitary are shown before normalization.
    k = m+1
    cols = [{j+1: 1} for j in range(m-1)] + [{0: 1, m: 1}, {0: 1, m: -1}]
    for i, a in enumerate(cols):
        for j, b in enumerate(cols):
            dot = sum(v * b.get(h, 0) for h, v in a.items())
            assert dot == (len(a) if i == j else 0)
    P = matrix(k, [(0, 0, 1)])
    for d, vector in enumerate(cols[:m], 1):
        Q = matrix(k, [(i, j, a*b) for i, a in vector.items()
                       for j, b in vector.items()])
        assert (mul(P, Q, 0) == mul(Q, P, 0)) == (d < m)

    # Two local unitary marks on m sites for the zero-distance example.
    U, V = identity(2*m), identity(2*m)
    U[0], U[1] = U[1], U[0]
    V[1][1] = -1
    assert mul(U, U, 0) == mul(V, V, 0) == identity(2*m)
    for d in range(m):
        assert (mul(U, V, 0) != mul(V, U, 0)) == (d == 0)
        V = V[-2:] + V[:-2]
        V = [{(j+2) % (2*m): v for j, v in row.items()} for row in V]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O so that all checks are active.")
    for m in range(1, 13):
        check_triangular(m)
        check_adjoints(m)
    print("Triangular and adjoint examples passed for m = 1,...,12.")
