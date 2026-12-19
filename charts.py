#!/usr/bin/env python3
"""Low-order checks of the two commutator charts and a scheme witness."""

from fractions import Fraction
from itertools import product
from math import comb

from arf import matrix, mul, identity
from models import binomial


def check_ring(m):
    # Over F[u,v]/(u^2,v^2), track only the coefficient of uv.
    # Products with the same mark vanish since u^2=v^2=0.
    A = matrix(m, [(1, 0, 1)])
    B = matrix(m, [(0, 1, 1)])
    step = matrix(m, [((j+1) % m, j, 1) for j in range(m)])
    inv = matrix(m, [(j, (j+1) % m, 1) for j in range(m)])
    assert mul(step, inv, 0) == mul(inv, step, 0) == identity(m)
    for a, b, j in [(A, B, 1), (B, A, 0)]:
        initial = b
        for d in range(m):
            ab, ba = mul(a, b, 0), mul(b, a, 0)
            if d == 0:
                assert ab == matrix(m, [(j, j, 1)])
                assert ba == matrix(m, [(1-j, 1-j, 1)])
            else:
                assert ab == ba == matrix(m)
            b = mul(mul(step, b, 0), inv, 0)
        assert b == initial


def series(q, degree, all_shifts):
    # q = 2N-2. Multiply by the denominator in the first case.
    if not all_shifts:
        den = [(-1)**j * comb(q, j) - int(j == 1) for j in range(degree+1)]
        h = [1]
        for k in range(1, degree+1):
            h.append(-sum(den[j]*h[k-j] for j in range(1, k+1)))
        return h
    # In the infinite product start with 1/(1-t), then divide by
    # (1-t^j)^q, one geometric series at a time.
    h = [1]*(degree+1)
    for j in range(1, degree+1):
        for _ in range(q):
            for k in range(j, degree+1):
                h[k] += h[k-j]
    return h


def relations(q, degree, all_shifts):
    # 0 denotes s = t-1, and 1,...,q denote the chart variables.
    # Generate every left/right word multiple of
    #   [a, (1+s)^d b (1+s)^(-d)]
    # truncated after degree 'degree'. In the second chart use
    # consecutive d, enough by binomial interpolation over Z.
    for extra in range(degree-1):
        order = degree-2-extra
        for d in range(order+1 if all_shifts else 1):
            for a, b in product(range(1, q+1), repeat=2):
                terms = {}
                for i in range(order+1):
                    for j in range(order-i+1):
                        z = binomial(d, i)*binomial(-d, j)
                        if not z:
                            continue
                        w = (0,)*i + (b,) + (0,)*j
                        for word, c in [((a,)+w, z), (w+(a,), -z)]:
                            terms[word] = terms.get(word, 0) + c
                if not any(terms.values()):
                    continue
                for letters in product(range(q+1), repeat=extra):
                    for l in range(extra+1):
                        yield {letters[:l]+w+letters[l:]: z
                               for w, z in terms.items() if z}


def dimension(q, degree, all_shifts, p):
    # Use sparse elimination on the finite vector space of truncated words.
    # Shortest terms first so the pivots also record the filtration.
    pivots = {}
    for relation in relations(q, degree, all_shifts):
        row = {w: (z % p if p else Fraction(z)) for w, z in relation.items()
               if not p or z % p}
        while row:
            first = min(row, key=lambda w: (len(w), w))
            x = row[first]
            if first not in pivots:
                if p:
                    inv = pow(x, -1, p)
                    pivots[first] = {w: (inv*z) % p for w, z in row.items()}
                else:
                    pivots[first] = {w: z/x for w, z in row.items()}
                break
            for w, z in pivots[first].items():
                v = row.get(w, 0) - x*z
                if p:
                    v %= p
                if v:
                    row[w] = v
                else:
                    row.pop(w, None)
    h = [(q+1)**k for k in range(degree+1)]
    for w in pivots:
        h[len(w)] -= 1
    return h


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run Python without -O so that all checks are active.")
    for m in range(2, 13):
        check_ring(m)
    print("Square-zero marks passed for m=2,...,12.")
    for n, bound in [(2, 6), (3, 5)]:
        for all_shifts in (False, True):
            q = 2*n-2
            expected = series(q, bound, all_shifts)
            for p in (0, 2, 3, 5, 7):
                h = dimension(q, bound, all_shifts, p)
                assert h == expected, (n, all_shifts, p, h, expected)
            print(f"N={n}, all shifts={all_shifts}: {expected}")
