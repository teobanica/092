#!/usr/bin/env python3
"""Exact checks for Noncommutative Arf spheres and their matrix points."""

from itertools import groupby


# Sparse rows. All entries come from Z, so p = 0 computes exactly over Q.
def matrix(k, entries=()):
    A = [{} for _ in range(k)]
    for i, j, a in entries:
        A[i][j] = a
    return A


def identity(k):
    return matrix(k, ((i, i, 1) for i in range(k)))


def mul(A, B, p):
    C = matrix(len(A))
    for row, out in zip(A, C):
        for j, a in row.items():
            for h, b in B[j].items():
                c = out.get(h, 0) + a * b
                if p:
                    c %= p
                if c:
                    out[h] = c
                else:
                    out.pop(h, None)
    return C


def value(word, x, y, p):
    # A positive letter i means x_i, a negative letter -i means y_i.
    A = identity(len(x[1]))
    for i in word:
        A = mul(A, x[i] if i > 0 else y[-i], p)
    return A


def sphere(x, y, p):
    # Only the i = 1 summand survives in each sphere equation.
    I = identity(len(x[1]))
    assert all(not any(y[i]) for i in x if i != 1)
    assert mul(x[1], y[1], p) == mul(y[1], x[1], p) == I


def point(m, p, shear):
    """Cycle e_0,...,e_{m-1}. The extra vector e_* has index m."""
    k = m + 1
    t = matrix(k, [((j + 1) % m, j, 1) for j in range(m)] + [(m, m, 1)])
    s = matrix(k, [(j, (j + 1) % m, 1) for j in range(m)] + [(m, m, 1)])
    A = matrix(k, [(0, 0, 1)])
    if shear:
        t[0][m] = 1               # t e_* = e_* + e_0
        s[m - 1][m] = p - 1      # t^{-1} e_* = e_* - e_{m-1}
    x, y = {1: t, 2: mul(A, t, p)}, {1: s, 2: matrix(k)}
    if not shear:
        C = matrix(k, [(0, m, 1)])
        x[3], y[3] = mul(C, t, p), matrix(k)
    sphere(x, y, p)
    return x, y


def check_zero(m, p):
    x, y = point(m, p, shear=False)
    A, C = (mul(x[i], y[1], p) for i in (2, 3))
    assert value([2, -1, 3], x, y, p) == C
    assert value([3, -1, 2], x, y, p) == matrix(m + 1)
    bad = set()
    for B in (A, C):
        for r in range(m):
            if any(mul(H, B, p) != mul(B, H, p) for H in (A, C)):
                bad.add(r)
            B = mul(mul(x[1], B, p), y[1], p)
    assert bad == {0}


def check_positive(d, p):
    x, y = point(d, p, shear=True)
    t, s = x[1], y[1]
    loop = [2, -1]
    A = value(loop, x, y, p)
    # Check the conjugate formula on both sides of zero.
    for u, v, sign in ((t, s, 1), (s, t, -1)):
        B = A
        for r in range(2 * d + 1):
            q, j = divmod(sign * r, d)
            c = (-q) % p if p else -q
            expected = matrix(d + 1, [(j, j, 1)])
            if c:
                expected[j][d] = c
            assert B == expected
            assert (mul(A, B, p) != mul(B, A, p)) == (j == 0 and c != 0)
            B = mul(mul(u, B, p), v, p)

    # For D = {d, d+1, ...} the first failing loop swap is at d.
    for r in range(d + 1):
        other = [1] * r + loop + [-1] * r
        left = value(loop + other, x, y, p)
        right = value(other + loop, x, y, p)
        assert (left == right) == (r < d)
    assert left == matrix(d + 1, [(0, 0, 1), (0, d, p - 1)])
    assert right == A
    return x, y


def component(d, E):
    """Component of 0 on [0,d] with edges at distances in E."""
    seen, todo = {0}, [0]
    while todo:
        i = todo.pop()
        for r in E:
            for j in (i - r, i + r):
                if 0 <= j <= d and j not in seen:
                    seen.add(j)
                    todo.append(j)
    return seen


def excursions(d, E, color):
    """Compress color runs, walk out and back, then expand each crossed run."""
    cuts = [0]
    for _, run in groupby(range(d + 1), key=color.__contains__):
        cuts.append(cuts[-1] + len(list(run)))
    n = len(cuts) - 1
    assert n % 2 == 0
    mid = n // 2
    start = cuts[mid]

    def walk(direction):
        steps = []
        for j in range(1, n + 1):
            depth = min(j, n + 1 - j)
            end = cuts[mid + direction * depth]
            edges = range(min(start, end), max(start, end))
            up = [(h, 2 if h in (0, d) else 1) for h in edges]
            down = [(h, -1) for h in reversed(edges)]
            steps.extend(up + down if direction == 1 else down + up)
            direction *= -1
        return steps

    a, b = walk(1), walk(-1)
    assert len(a) == len(b) <= 2 * ((d + 2)**2 // 4)
    # Match the two color subwords in order, preserving height, sign and index.
    match = [None] * len(a)
    for c in (True, False):
        src = [i for i, (h, _) in enumerate(a) if (h in color) == c]
        dst = [i for i, (h, _) in enumerate(b) if (h in color) == c]
        assert [a[i] for i in src] == [b[i] for i in dst]
        for i, j in zip(src, dst):
            match[i] = j
    distances = {abs(a[i][0] - a[j][0]) for j in range(len(a))
                 for i in range(j) if match[i] > match[j]}
    assert d in distances and 0 not in distances and distances.isdisjoint(E)
    return [i for _, i in a], [i for _, i in b], start


def check_field(p, limit):
    count = 0
    for d in range(1, limit + 1):
        check_zero(d, p)
        x, y = check_positive(d, p)
        for mask in range(1 << (d - 1)):
            E = {i for i in range(1, d) if mask & (1 << (i - 1))}
            color = component(d, E)
            if d not in color:
                a, b, start = excursions(d, E, color)
                left, right = value(a, x, y, p), value(b, x, y, p)
                i = d - start
                assert left != right
                assert matrix(d + 1, [(i, i, 1)]) in (left, right)
                assert matrix(d + 1, [(i, i, 1), (i, d, 1)]) in (left, right)
                count += 1
    F = f"F_{p}" if p else "Q"
    print(f"{F:>4}   {limit:>5}   {limit:>5}   {limit:>8}   {count:>10}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run Python without -O so that all checks are active.")
    print("   F   tails    zero   positive   excursions")
    for prime in (0, 2, 3, 5, 7):
        check_field(prime, 12)
    print("All checks passed.")
