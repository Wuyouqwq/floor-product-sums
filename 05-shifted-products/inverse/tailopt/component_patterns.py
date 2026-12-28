"""Exact integer covers for three-cores.md and stable-components.md.

The default checks only the five growing families. With --catalogue, verify
the complete stable classification over six parameter intervals.
This program uses the Python standard library and no input data.
"""

import argparse
from itertools import product


def cost(j):
    return j * (j - 1) // 2


def candidates(J, P, R):
    for a, b, c, d, e in product(range(3), range(5), range(5), range(7), range(3)):
        if b + c > 4:
            continue
        w = (0,) * a + (1,) * b + (2,) * c + (3,) * d + (4,) * e + (J,)
        upper = R*R - 490**2 - 980000*J
        upper += sum(1000*x*(1000 + 2*R - 1000*x) for x in w)
        if upper >= 2_000_000*P:
            yield w


def compressed(P, R):
    for counts in product(range(6), range(6), range(7), range(7), range(4), range(2)):
        n0, n1, n2, *_ = counts
        if n1 + n2 > 6 or sum(counts) < 2:
            continue
        w = tuple(j for j, n in enumerate(counts) for _ in range(n))
        M = w[-1]
        if n0 > M or n1 > max(M, 2) or n1 + n2 > 1 + max(M, 4):
            continue
        upper = R*R + sum(1000*x*(1000 + 2*R - 1000*x) for x in w)
        if upper >= 2_000_000*P:
            yield w


def survives(w, P, R, D=128, *, delta=None, covers=()):
    """A survivor with --catalogue would be an uncovered integer box."""
    n = len(w)
    H = n-1 if delta is None else n
    d = 0 if delta is None else delta
    target = P + sum(map(cost, w))
    need = [max(1, x, cost(x)) for x in w]
    cap = (D*R-1)//1000
    last = [max(j for j in range(H) if w[j] == x) for x in w[:H]]
    if delta is None:
        lower = [0]*H + [49*D//100]
        last.append(H)
        need[H] = cost(w[H])
    else:
        lower = [D//(w[-1]+1) if x == 0 else D*d*(x-1)//1000 for x in w]
        if 2 in w:
            need[w.index(2)] = 1
    pairs = []
    for i, x in enumerate(w):
        for j, y in enumerate(w[:i]):
            limit = max(x, y) - int(x != y)
            if delta is not None and P == 0 and x == y == 1:
                limit = 0
            pairs.append((i, j, x*y, limit))
    denominator = (1000+d)*D*D
    shift = d*D*D-1

    def visit(lo, hi):
        for i in range(1, H):
            if w[i] == w[i-1]:
                lo[i] = max(lo[i], lo[i-1])
        free = cap - sum(lo)
        if free < 0:
            return False
        for i in reversed(range(n)):
            if last[i] == i:
                room = free
            else:
                hi[i] = min(hi[i], hi[i+1])
            room += lo[i]
            hi[i] = min(hi[i], room//(last[i]-i+1))
            if hi[i] < lo[i]:
                return False
        top = [D*x + u + 1 for x, u in zip(w, hi)]
        degree, total, upper = [0]*n, 0, []
        for i, j, base, limit in pairs:
            gain = min(limit, (1000*top[i]*top[j]+shift)//denominator - base)
            degree[i] += gain
            degree[j] += gain
            total += gain
            upper.append(gain)
        if total < target or any(d < minimum for d, minimum in zip(degree, need)):
            return False
        if any(all(map(int.__le__, upper, row)) for row in covers):
            return False
        i = max(range(n), key=lambda i: hi[i]-lo[i])
        if hi[i] == lo[i]:
            return True
        mid = (lo[i]+hi[i])//2
        left = hi.copy()
        left[i] = mid
        if visit(lo.copy(), left):
            return True
        lo[i] = mid+1
        return visit(lo, hi)

    return visit(lower, [cap]*n)


def check_families():
    for P, R in ((0, 815), (1, 945)):
        records = [w for J in range(5) for w in candidates(J, P, R)]
        result = [(w[-1], w[:-1]) for w in records if survives(w, P, R)]
        print(P, len(records), result)
        expected = [(0, ()), (1, ()), (2, (1,))] if P == 0 else [(1, (1,)), (2, (1, 1))]
        assert result == expected


# Integer parts in increasing order. The rows contain lower-triangle gains.
LIMITS = (
    {"02": "1", "12": "1", "122": "111", "222": "111", "2223": "111111"},
    {"11": "1", "022": "111", "112": "111", "122": "111", "222": "112",
     "0222": "110101", "1122": "000111", "1123": "011111", "1222": "110101",
     "1223": "110211 111111", "2222": "011112 111111"},
)


def check_catalogue(D=128):
    windows = ((0, 0, 864), (0, 50, 933), (0, 150, 1000),
               (1, 0, 958), (1, 5, 982), (1, 20, 1000))
    for P, d, R in windows:
        records = list(compressed(P, R))
        for w in records:
            key = "".join(map(str, w))
            rows = [tuple(map(int, row)) for row in LIMITS[P].get(key, "").split()]
            if any(len(row) != cost(len(w)) for row in rows):
                raise ValueError(key)
            if survives(w, P, R, D, delta=d, covers=rows):
                raise AssertionError((P, d, R, w))
        print(P, d, R, len(records), "covered")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--catalogue", action="store_true")
    if parser.parse_args().catalogue:
        check_catalogue()
    else:
        check_families()
