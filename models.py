#!/usr/bin/env python3
"""Normal words, binomial shifts and matrix models for Arf spheres."""

from functools import lru_cache
from itertools import product
from math import comb

from arf import identity, matrix, mul, value


def add(*matrices):
    out = matrix(len(matrices[0]))
    for M in matrices:
        for i, row in enumerate(M):
            for j, v in row.items():
                w = out[i].get(j, 0) + v
                if w:
                    out[i][j] = w
                else:
                    out[i].pop(j, None)
    return out


def hilbert(n, limit):
    # Count by weight and last letter. The letter z has weight 2.
    letters = 'abcz' + 'defghijklmnopqrstuvw'[:2*(n-2)]
    assert len(letters) == len(set(letters)) == 2*n
    counts = [dict()] + [dict.fromkeys(letters, 0) for _ in range(limit)]
    counts[0][''] = 1
    for degree, row in enumerate(counts):
        for last, count in row.items():
            for new in letters:
                w = degree + (2 if new == 'z' else 1)
                if w <= limit and last + new not in ('ac', 'ab'):
                    counts[w][new] += count
    h = [sum(row.values()) for row in counts]
    # Multiply by 1 - (2n-1)t + t^2.
    assert h[:2] == [1, 2*n-1]
    assert all(v - (2*n-1)*h[k-1] + h[k-2] == 0
               for k, v in enumerate(h) if k >= 2)
    return h


def truncated(n, limit):
    """Matrices for left multiplication on the quotient by I^(limit+1)."""
    assert n in (2, 3)
    letters = 'abcz' if n == 2 else 'abczxy'
    # Here x,y denote x_3,y_3. Replace each leading word by the NEGATIVE
    # sum of its listed terms.
    rules = {'ac': ['z', 'az', 'ba', 'bc'], 'ab': ['z', 'za', 'ca', 'cb']}
    if n == 3:
        rules['ac'].append('xy')
        rules['ab'].append('yx')

    def weight(word):
        return len(word) + word.count('z')

    @lru_cache(None)
    def reduce_word(word):
        if weight(word) > limit:
            return {}
        for pair, terms in rules.items():
            if pair in word:
                result = {}
                for term in terms:
                    for w, v in reduce_word(word.replace(pair, term, 1)).items():
                        result[w] = result.get(w, 0) - v
                return {w: v for w, v in result.items() if v}
        return {word: 1}

    words = ['']
    for w in words:
        for s in letters:
            if weight(w+s) <= limit and (w+s)[-2:] not in rules:
                words.append(w+s)
    words.sort(key=weight, reverse=True)
    index = {w: i for i, w in enumerate(words)}
    assert len(index) == len(words) == sum(hilbert(n, limit))

    def operator(s, sign=1):
        entries = [(index[u], j, sign*v) for j, w in enumerate(words)
                   for u, v in reduce_word(s+w).items()]
        assert all(i < j for i, j, v in entries)
        return matrix(len(words), entries)

    I = identity(len(words))
    a = operator('a')
    X = [add(I, a), add(operator('b'), a)]
    Y = [add(I, operator('z'), operator('a', -1)), add(operator('c'), a)]
    if n == 3:
        X.append(operator('x'))
        Y.append(operator('y'))
    assert add(*(mul(x, y, 0) for x, y in zip(X, Y))) == I
    assert add(*(mul(y, x, 0) for x, y in zip(X, Y))) == I
    return len(words)


def binomial(h, j):
    return comb(h, j) if h >= 0 else (-1)**j * comb(j-h-1, j)


def translations():
    # The Pascal rows shift by T(X_j) = X_j + X_(j+1).
    # All consecutive determinants are computed over Z before reduction.
    for size in range(1, 17):
        for h in range(-24, 25):
            rows = [[binomial(i, j) for j in range(size)]
                    for i in range(h, h+size+1)]
            for a, b in zip(rows, rows[1:]):
                assert b == [a[0]] + [x+y for x, y in zip(a, a[1:])]
            rows.pop()
            for j in range(size):
                # Integer elimination with unit pivots.
                assert rows[j][j] == 1
                for i in range(j+1, size):
                    scale = rows[i][j]
                    rows[i] = [x-scale*y for x, y in zip(rows[i], rows[j])]


def half_models(p):
    # Enumerate the split scalar quadric in dimension N=2.
    count = 0
    for a, b, c, d in product(range(p), repeat=4):
        if (a*c + b*d) % p != 1:
            continue
        count += 1
        V = [matrix(2, [(0, 1, a), (1, 0, c)]),
             matrix(2, [(0, 1, b), (1, 0, d)])]
        squares = [mul(v, v, p) for v in V]
        assert mul(add(*squares), identity(2), p) == identity(2)
        for x, y, z in product(V, repeat=3):
            assert mul(mul(x, y, p), z, p) == mul(mul(z, y, p), x, p)
        # xy=yx exactly at a symmetric rank-one matrix (a,b)^t (c,d).
        assert (mul(*V, p) == mul(*V[::-1], p)) == ((a*d-b*c) % p == 0)
    assert count == p*(p*p-1)
    return count


def periodic(d):
    # z_(j+1) = E_(j,j+1 mod d). These are examples with N=d, or N>d
    # after padding with zeros. A nonzero word follows a cyclic path.
    edge = {j+1: matrix(d, [(j, (j+1) % d, 1)]) for j in range(d)}
    star = {j+1: matrix(d, [((j+1) % d, j, 1)]) for j in range(d)}
    assert add(*(mul(edge[i], star[i], 0) for i in edge)) == identity(d)
    assert add(*(mul(star[i], edge[i], 0) for i in edge)) == identity(d)
    for period in range(1, 25):
        for j in range(d):
            word = [(j+i) % d + 1 for i in range(period+1)]
            rotated = [word[-1]] + word[1:-1] + [word[0]]
            left = value(word, edge, star, 0)
            assert left == matrix(d, [(j, (j+period+1) % d, 1)])
            assert (left == value(rotated, edge, star, 0)) == (period % d == 0)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run Python without -O so that all checks are active.")
    for n in range(2, 9):
        hilbert(n, 24)
    print("Hilbert coefficients through weight 24 passed for N=2,...,8.")
    for n, bound in [(2, 6), (3, 4)]:
        print(f"N={n}, dimension modulo I^{bound+1}: {truncated(n, bound)}")
    translations()
    print("Consecutive binomial matrices through size 16 passed.")
    print("Two by two models over F_2, F_3, F_5, F_7:",
          [half_models(p) for p in (2, 3, 5, 7)])
    for d in range(1, 13):
        periodic(d)
    print("Periods 1,...,24 passed for cyclic models of size 1,...,12.")
