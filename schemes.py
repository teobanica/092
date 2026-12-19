"""Check the first separating size of the schemes, including p dividing m.

Arithmetic in K[h]/(h^q) uses tuples, with K a small finite extension
of the prime field. Verify the unit orbits, matrix units and moments
independently of the lower bound. No external packages.
"""
from itertools import product
from math import isqrt


def field(p, n):
    # Coefficients in ascending order, with monic term omitted.
    modulus = {(2, 2): (1, 1), (2, 3): (1, 1, 0), (2, 4): (1, 1, 0, 0),
               (3, 2): (1, 0)}.get((p, n), (0,))
    size = p**n
    digits = [tuple(x//p**j % p for j in range(n)) for x in range(size)]

    def pack(a):
        return sum((c % p)*p**j for j, c in enumerate(a[:n]))

    def times(a, b):
        v = [0]*(2*n-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                v[i+j] += x*y
        for i in range(2*n-2, n-1, -1):
            for j, x in enumerate(modulus):
                v[i-n+j] -= v[i]*x
        return pack(v)

    add = [[pack([x+y for x, y in zip(a, b)]) for b in digits] for a in digits]
    mul = [[times(a, b) for b in digits] for a in digits]
    assert all(len(set(row)) == size for row in mul[1:])
    return add, mul


def check(m, p, n):
    r = m
    while r % p == 0:
        r //= p
    q = m//r
    add, mul = field(p, n)
    neg = [a.index(0) for a in add]
    zero, one = (0,)*q, (1,)+(0,)*(q-1)

    def const(a):
        return (a,)+(0,)*(q-1)

    def plus(a, b):
        return tuple(add[x][y] for x, y in zip(a, b))

    def minus(a):
        return tuple(neg[x] for x in a)

    def times(a, b):
        v = [0]*q
        for i, x in enumerate(a):
            for j in range(q-i):
                v[i+j] = add[v[i+j]][mul[x][b[j]]]
        return tuple(v)

    def invert(a):
        v = [mul[a[0]].index(1)]
        for i in range(1, q):
            s = 0
            for j in range(1, i+1):
                s = add[s][mul[a[j]][v[i-j]]]
            v.append(mul[neg[s]][v[0]])
        assert times(a, v) == one
        return tuple(v)

    def power(a, k):
        v = one
        for _ in range(k):
            v = times(v, a)
        return v

    zeta = next(const(x) for x in range(1, p**n) if
                power(const(x), r) == one and
                all(power(const(x), i) != one for i in range(1, r)))
    h = (0, 1)+(0,)*(q-2) if q > 1 else zero
    u = times(zeta, plus(one, h))
    assert u != one and power(u, m) == one

    def partner(a):
        return times(u, invert(a))

    # Use a q-element set of first-order coefficients stable under c -> 1-c.
    coeffs = {0} if q == 1 else set(range(q))
    roots = {}
    for s, c in product(range(r), sorted(coeffs)):
        if (s, c) in roots:
            continue
        j = ((1-s) % r, add[1][neg[c]] if q > 1 else 0)
        a = times(power(zeta, s), plus(one, times(h, const(c))))
        if (s, c) == j:
            a = power(u, (m+1)//2)
        roots[s, c], roots[j] = a, partner(a)
    assert len(set(roots.values())) == len(roots) == m
    assert one in roots.values() and u in roots.values()

    # Lagrange formula for the moments, with the factor h^(q-1) cleared.
    weights = {}
    for s in range(r):
        group = [roots[s, c] for c in sorted(coeffs)]
        C = [times(a, invert(power(zeta, s)))[1:]+(0,) for a in group]
        for i, a in enumerate(group):
            alpha = one
            for j, c in enumerate(C):
                if i != j:
                    numerator = minus(plus(one, times(h, c)))
                    den_inv = invert(plus(C[i], minus(c)))
                    alpha = times(alpha, times(numerator, den_inv))
            weights[a] = alpha

    kept = [one, u]
    for a in weights:
        if a not in kept and partner(a) not in kept:
            kept.append(a)
    assert len(kept) == (m+3)//2

    # Only matched products of the two marks survive, in the w component.
    # Record matrix units by their row and column (the corresponding labels).
    for d in range(-m, m+1):
        total = zero
        for a, alpha in weights.items():
            if a in kept:
                P, Q, sign = (u, a), (a, one), 1
            else:
                s = partner(a)
                assert s in kept
                P, Q, sign = (s, one), (u, s), -1
            PQ = (P[0], Q[1]) if P[1] == Q[0] else None
            QP = (Q[0], P[1]) if Q[1] == P[0] else None
            assert (PQ, QP) == (((u, one), None) if sign == 1 else (None, (u, one)))
            ratio = times(Q[0], invert(Q[1]))
            assert ratio == a
            v = power(ratio, d) if d >= 0 else power(invert(ratio), -d)
            total = plus(total, times(alpha, v))
        expected = times(const(r % p), power(h, q-1)) if d % m == 0 else zero
        assert total == expected and (total != zero) == (d % m == 0)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    for m in range(2, 13):
        # A splitting prime for the ordinary roots-of-unity test.
        l = next(k for k in range(m+1, 300, m)
                 if all(k % i for i in range(2, isqrt(k)+1)))
        check(m, l, 1)
        bad = []
        for p in (2, 3, 5, 7, 11):
            if m % p:
                continue
            r = m
            while r % p == 0:
                r //= p
            n = next(i for i in range(1, 5)
                     if p**i >= m//r and (p**i-1) % r == 0)
            check(m, p, n)
            bad.append(p)
        print(f'm={m}, first size={(m+3)//2}, tested p={bad+[l]}')

