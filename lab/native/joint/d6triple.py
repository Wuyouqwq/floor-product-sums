"""Finite checks for the two choices of c and for the three reflections.

Run with Python 3.9 or newer, without -O. No third-party packages.
"""
from itertools import combinations_with_replacement, product
from math import gcd

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def offsets(d, j, h):
    j = min(j, d - j)
    if d == 3:
        return [(11, 3), (11, 19)][j]
    if d == 5:
        return [(11, 19), (11, 19), (-29, -21)][j]
    if d == 6:
        return [(17, 9), (14, 22), (13, 9 if h % 3 == 1 else -3), (14, -6)][j]
    return [(19, 59), (11, 19), (3, 11), (3, 19)][j]


def label(d, j, t):
    g = 2 if d == 6 else 1
    r = [(g * x + d) // 2 % d for x in t]
    if sum(r) % d != j:
        return None
    pairs = sum(x * y % d for i, x in enumerate(r) for y in r[:i])
    C = 3 * d * d - 4 * j * (d - j) - 8 * pairs
    assert C % (g * g) == 0
    return C // (g * g)


def orbit(t, a):
    return tuple(sorted(min(x % a, -x % a) for x in t))


def check_table():
    checked = set()
    for d in (3, 5, 6, 7):
        g = 2 if d == 6 else 1
        a, B = 2 * d // g, 8 * d // (g * g)
        values = range(a) if d == 6 else range(1, a, 2)
        vectors = list(combinations_with_replacement(values, 3))
        for j, h in product(range(d), range(3)):
            c1, c2 = offsets(d, j, h)
            assert 0 < abs(c1 - c2) <= 40
            for c in (c1, c2):
                assert -29 <= c <= 59
                assert c % 4 in (1, 2) if d == 6 else c % 8 == 3
                if d in (5, 7):
                    assert c % d
                elif (d, j, c) not in {(3, 0, 3), (6, 0, 9), (6, 3, -6)}:
                    assert (B * h + c) % 9
                if (d, j, c) in checked:
                    continue
                checked.add((d, j, c))
                good = {t for t in vectors if label(d, j, t) == c}
                assert good
                for t in good:
                    assert (sum(x * x for x in t) - c) % B == 0
                if d in (3, 6):
                    orbits = {orbit(t, a) for t in good}
                    for t in vectors:
                        if (sum(x * x for x in t) - c) % B or gcd(3, *t) != 1:
                            continue
                        assert orbit(t, a) in orbits
                        if (d, j, c) in {(3, 0, 3), (6, 0, 9), (6, 3, -6)}:
                            if t[0] % 3 == t[1] % 3 == t[2] % 3 != 0:
                                assert t in good
    print("offsets", len(checked))


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def scale(v, k):
    return tuple(k * x for x in v)


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def compose(A, B):
    return tuple(tuple(dot(r, c) for c in zip(*B)) for r in A)


I = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
vectors = [(1, b, c) for b, c in product((1, -1), repeat=2)]
R = [tuple(add(scale(r, 3), scale(e, -2 * dot(r, e))) for r in I)
     for e in vectors]
matrices = [compose(A, compose(B, C)) for A, B, C in product(R, repeat=3)]


def options(t):
    result = []
    for M in matrices:
        p = [(dot(r, t) + 1) % 3 - 1 for r in M]
        if 0 in p:
            continue
        for s in (1, -1):
            result.append(tuple(scale(r, s * j) for r, j in zip(M, p)))
    return result


def cover(T, choices, depth):
    # Vertices have common denominator 2**depth, omitted here.
    if any(all(dot(v, r) > 0 for v in T for r in H) for H in choices):
        return depth, 1
    assert depth < 2, T
    a, b, c = T
    u, v, w = add(a, b), add(a, c), add(b, c)
    parts = [(scale(a, 2), u, v), (scale(b, 2), u, w),
             (scale(c, 2), v, w), (u, v, w)]
    depths, counts = zip(*(cover(t, choices, depth + 1) for t in parts))
    return max(depths), sum(counts)


def check_reflections():
    T = ((1, 0, 0), (1, 1, 0), (1, 1, 1))
    roots = [t for t in product((-1, 0, 1), repeat=3) if t != (0, 0, 0)]
    depths, counts = zip(*(cover(T, options(t), 0) for t in roots))
    print("reflections", len(roots), max(depths), sum(counts))
    assert (len(roots), max(depths), sum(counts)) == (26, 2, 38)


if __name__ == "__main__":
    check_table()
    check_reflections()
