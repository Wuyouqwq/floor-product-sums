"""Exact certificate for the three ordinary fifth-root tests in 19-five.md.

The bounds on A and the search ranges are justified there. All interval
endpoints are integral. A surviving box only retains an integer pattern.
"""

from itertools import product
from math import comb

UNIT = 3000
GRID = 256


def base(total):
    w, r = divmod(total, 5)
    return 5 * comb(w, 2) + w * r


def bound(counts, test, cutoff):
    """Return an upper bound on UNIT**2 times A."""
    i, j, k, l, _, u, p, v = counts
    if test == 1 or i or j >= 2:
        g = 0
    elif test == 2:
        g = min(comb(k, 2), max(3, k-1))
    else:
        g = comb(k, 2) if k <= 4 else 7 * comb(k, 2) // 10
    residual = (4*(comb(k, 2)-g) + comb(l, 2) + comb(u, 2)
                + 2*k*l + j*k + (test < 3)*i*u + max(j-1, 0)*3*l)
    result = cutoff**2 - 2 * UNIT**2 * residual
    result += UNIT * sum(n*h*(UNIT*(5-h) + 2*cutoff)
                         for h, n in enumerate(counts, 1))
    if test == 3:
        result -= (1944 * UNIT**2 * g) // (1000 * max(1, k-1))
        result += max(0, 2000*(u-1)-7776) * (UNIT**2//1000)
    return result


def possible(labels, target, cutoff):
    """Bisect intervals of the error indices in each label class."""
    n = len(labels)
    budget = (GRID * cutoff - 1) // UNIT
    nodes = 0

    def branch(lo, hi):
        nonlocal nodes
        nodes += 1
        for i in range(1, n):
            if labels[i] == labels[i-1]:
                lo[i] = max(lo[i], lo[i-1])
        spare = budget - sum(lo)
        if spare < 0:
            return False
        for i in reversed(range(n)):
            r = i+1
            while r < n and labels[r] == labels[i]:
                r += 1
            hi[i] = min(hi[i], (spare + sum(lo[i:r])) // (r-i))
            if i+1 < r:
                hi[i] = min(hi[i], hi[i+1])
            if hi[i] < lo[i]:
                return False
        score = 0
        for i, x in enumerate(labels):
            for j in range(i):
                y = labels[j]
                value = ((GRID*x+hi[i]+1)*(GRID*y+hi[j]+1)-1) // (5*GRID**2)
                if value < 1:
                    return False
                score += value
        if score < target:
            return False
        i = max(range(n), key=lambda j: hi[j]-lo[j])
        if lo[i] == hi[i]:
            return True
        mid = (lo[i] + hi[i]) // 2
        return (branch(lo[:], hi[:i]+[mid]+hi[i+1:]) or
                branch(lo[:i]+[mid+1]+lo[i+1:], hi[:]))

    result = branch([0]*n, [GRID-1]*n)
    return result, nodes


def verify():
    expected = [
        {(1,)+(4,)*n for n in range(2, 6)},
        {(2,)+(4,)*n for n in range(2, 8)} | {(3,)*3, (2,)+(3,)*3},
        {(3,)*4, (2,)+(3,)*4} | {(2,)+(4,)*n+(6,) for n in range(3, 9)},
    ]
    for test, cutoff in enumerate((930, 1680, 2250), 1):
        top = total = nodes = 0
        hits = set()
        for i, j, k, l, u, p, v in product(*map(range, (2, 4, 14, 16, 14, 6, 2))):
            if i*j or (test < 3 and (i*k or v or j == 3)):
                continue
            counts = (i, j, k, l, 0, u, p, v)
            ordinary = bound(counts, test, cutoff)
            top = max(top, ordinary)
            for f in range(2 if test == 3 and p+v else 1):
                # A remaining five costs error at both ends of a carry.
                upper = ordinary + f * (1250 if v else 358) * (UNIT**2//1000)
                full = (i, j, k, l, f, u, p, v)
                numerator = sum(n*h for h, n in enumerate(full, 1))
                r = numerator % 5
                if (test == 1 and r == 0) or upper <= UNIT**2 * (10*test+r*(5-r)):
                    continue
                labels = tuple(h for h, n in enumerate(full, 1) for _ in range(n))
                total += 1
                keep, size = possible(labels, base(numerator)+test, cutoff)
                nodes += size
                if keep:
                    hits.add(labels)
        print(test, top, total, nodes, sorted(hits))
        if hits != expected[test-1] or top != (191304900, 285062400, 393070500)[test-1]:
            raise ArithmeticError("fifth-root ordinary certificate")


if __name__ == "__main__":
    verify()
