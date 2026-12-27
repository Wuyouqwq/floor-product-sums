"""Small checks for the explicit three-numerator bound. Python 3.9+, no -O.

Run in the same directory as d3triple.py.
"""
from fractions import Fraction
from itertools import product
from math import isqrt, prod
from d3triple import P3, matrices, lows, avoid

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def check_squares():
    for p in (19, 49, 91, 169):
        L = p * (2 if p % 3 == 2 else 4)
        for goal in ((1, 6), (2, 5), (3, 4)):
            remaining = [P3]
            for M in matrices(L):
                tests = list(lows(M, goal, 3))
                remaining = [r for P in remaining for r in avoid(P, tests)]
                if not remaining:
                    break
            assert not remaining
    print("C squares", 19, 49, 91, 169)


def check3():
    counts = [0]*10
    for v in product(range(25), range(25), range(-24, 25)):
        if max(map(abs, v)) != 24:
            continue
        L = [v]
        for i in range(10):
            m = 3**(i+1)
            Q = []
            for x, y, z in L:
                a, b, c = 2*x+y+2*z, x+2*y-2*z, -2*x+2*y+z
                for u, v1, w in ((a, b, c), (c, -b, a), (a, c, b)):
                    if not (min(u, v1) < -m and max(u, v1) > m):
                        Q.append((u, v1, w))
            counts[i] = max(counts[i], len(Q))
            L = Q
    print("F", counts)
    assert counts == [3, 6, 14, 28, 56, 108, 213, 434, 879, 1777]
    return counts


def can(x, y, z, r):
    # Check both the original direction and its companion (I-2J/3)u.
    hi, lo = max(x, y, z), min(x, y, z)
    s = 2*(x+y+z)
    return lo <= r and hi >= -r and 3*lo-s <= 3*r and 3*hi-s >= -3*r


def moves5(x, y, z):
    # The inverse of move i has index i xor 1.
    return ((5*x, -4*y+3*z, -3*y-4*z), (5*x, -4*y-3*z, 3*y-4*z),
            (-3*z-4*x, 5*y, -4*z+3*x), (3*z-4*x, 5*y, -4*z-3*x),
            (-4*x+3*y, -3*x-4*y, 5*z), (-4*x-3*y, 3*x-4*y, 5*z))


def count5(x, y, z, last, r, depth, result):
    result[depth] += 1
    if depth == 7:
        return
    for j, (a, b, c) in enumerate(moves5(x, y, z)):
        if j != (last ^ 1) and can(a, b, c, r*5):
            count5(a, b, c, j, r*5, depth+1, result)


def check5():
    counts = [0]*8
    for x in range(-24, 25):
        for y in range(-abs(x), abs(x)+1):
            if not can(24, x, y, 1):
                continue
            branches = []
            for i, (a, b, c) in enumerate(moves5(24, x, y)):
                if can(a, b, c, 5):
                    row = [0]*8
                    count5(a, b, c, i, 5, 0, row)
                    branches.append(row)
            # The true reverse branch has passed at depth 1. Delete the
            # smallest contribution, separately at each requested length.
            for j, vals in enumerate(zip(*branches)):
                counts[j] = max(counts[j], sum(vals)-min(vals))
    print("C", counts)
    assert counts == [5, 17, 53, 168, 547, 1740, 5472, 17350]
    return counts


def check_bounds(F, C):
    for p, counts in ((3, F[:4]), (5, C)):
        for k, b in enumerate(counts, 1):
            assert (Fraction(b) if k == len(counts) else Fraction(2*b, 3))**25 <= p**(19*k)
    for k, b in enumerate(F, 1):
        assert (Fraction(b) if k == len(F) else Fraction(2*b, 3))**22 <= 3**(15*k)
    primes = [p for p in range(3, 1000, 2)
              if all(p % j for j in range(2, isqrt(p)+1))]
    assert prod(1+Fraction(28, 9*p) for p in primes) < 128
    print("bounds ok")


if __name__ == "__main__":
    check_squares()
    check_bounds(check3(), check5())
