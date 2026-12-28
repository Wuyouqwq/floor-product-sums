"""Exact certificate for 19-two.md. Standard library only.

The box search and the additional price and row comparisons use only
integer arithmetic and rational bounds.
"""

from fractions import Fraction as Fr
from functools import lru_cache
from itertools import product
from math import isqrt

SCALE = 256


def I(n):
    return (n-1)**2//4


@lru_cache(None)
def row(b, m, Q, z, d):
    # Upper bound on psi_b(e)-d*e via the two convex pieces.
    slope = Q+z-2*b
    if slope <= 0:
        raise ArithmeticError("nonpositive row slope")
    corner = max(0, min(1, (m-1-b*z)/slope))

    def value(e):
        return (-(b+d)*e + Fr(8, 3)*(b+e)*max(0, e-Fr(1, 8))
                + Fr(1, 2)*min(m-1, b*z+slope*e))

    return max(value(e) for e in (0, corner, 1))


def odd_rows():
    tested = survivors = 0
    low_max = high_max = 0
    for m, n1, n7 in product(range(10, 22), range(3), range(3)):
        if n1+n7 > 2:
            continue
        for n5 in range(m-n1-n7+1):
            tested += 1
            ns = ((1, n1), (3, m-n1-n5-n7), (5, n5), (7, n7))
            a = max(b for b, n in ns if n)
            h = max(6, a)
            Q = sum(n*b for b, n in ns)
            base = 2 - 2*I(m) + sum(n*(2*b-2*I(b)) for b, n in ns)
            C = base + Fr(m*(m-1), 4)
            L = Fr(Q+a, 2) + Fr(5, 4)
            K = 2*h + Fr(11, 2)
            if C + 1 + 2*L < 64:
                continue
            survivors += 1
            low_max = max(low_max, C+K+L+Fr(1, 4))
            for i in range(4, 8):
                f, z = Fr(i, 4), Fr(i+1, 4)
                charge = min(d*z + sum(n*row(b, m, Q, z, d) for b, n in ns if n)
                             for d in (12, 16))
                total = base + (Fr(8*h, 3)+Fr(15, 2))*(2-f) + charge
                high_max = max(high_max, total)
    print("rows:", tested, survivors, low_max, high_max)
    if max(low_max, high_max) >= 64:
        raise ArithmeticError("unresolved row bound")


def patterns(gain):
    limits = (1, 2, 4, 10, 4, 6, 2, 1, 1)
    for counts in product(*(range(h + 1) for h in limits)):
        z, u, v, n, _, f, g, h, j = counts
        if z * u:
            continue
        p = (u + n + f + h) % 2
        upper = (3*u + 4*v + 3*n - n*(n-1) + 6*max(0, n-2)
                 + 2 - p - 5*f - 12*g - 21*h - 32*j)
        if upper <= 4*gain:
            continue
        labels = tuple(i for i, count in enumerate(counts) for _ in range(count))
        if 2*v < 1 + max(4, labels[-1]):
            yield labels


def check(labels, gain):
    d, n, total = SCALE, len(labels), sum(labels)
    threshold = 1000 if gain == 2 else (880 if total % 2 else 800)
    budget = (d*threshold - 1)//1000
    target = (total-1)**2//4 + gain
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
            r = i + 1
            while r < n and labels[r] == labels[i]:
                r += 1
            hi[i] = min(hi[i], (spare + sum(lo[i:r]))//(r-i))
            if i+1 < r:
                hi[i] = min(hi[i], hi[i+1])
            if hi[i] < lo[i]:
                return False
        score, extra = 0, [0]*n
        for i, x in enumerate(labels):
            for j in range(i):
                y = labels[j]
                bound = min(((d*x+hi[i]+1)*(d*y+hi[j]+1)-1)//(2*d*d),
                            (x*y+x-(x != y))//2)
                if bound < 1 or (x == y == 2 and labels[-1] <= 3 and bound < 3):
                    return False
                score += bound
                extra[i] += bound - x*y//2
                extra[j] += bound - x*y//2
        if (score < target or
                any(x % 2 == 0 and 4*extra[i] <= x*(x-2)
                    for i, x in enumerate(labels))):
            return False
        i = max(range(n), key=lambda j: hi[j]-lo[j])
        if lo[i] == hi[i]:
            return True
        mid = (lo[i]+hi[i])//2
        return (branch(lo[:], hi[:i]+[mid]+hi[i+1:]) or
                branch(lo[:i]+[mid+1]+lo[i+1:], hi[:]))

    possible = branch([0]*n, [d-1]*n)
    return possible, nodes


def first_bonus():
    # t-1 > .0037, E >= .800 or .880 according to label parity.
    survivors = []
    for k in range(45, 69):
        P = 2 + isqrt(2*k*(k-1)-1)
        while P*P < 2*(k+1)**2:
            w = 100*P + (88 if P % 2 else 80)
            if (10000*w + 37*(w-800))**2 < 2*((k+1)*1000000)**2:
                survivors.append((k, P))
            P += 1
    print("first bonus:", survivors)
    if survivors != [(45, 64), (50, 71)]:
        raise ArithmeticError("unexpected first bonus rows")


def odd_core():
    # At c=3/500, r^2=997/497.  Test 2+n*r-1/r < k+1.
    survivors = []
    for k in range(45, 145):
        n = 1 + isqrt(k*(k-1)//2 - 1)
        while (997*n - 497)**2 < (k-1)**2 * 997 * 497:
            survivors.append((k, n, n*n+1))
            n += 1
    print("odd core:", survivors)
    if survivors != [(50, 35, 1226), (57, 40, 1601),
                     (74, 52, 2705), (91, 64, 4097)]:
        raise ArithmeticError("unexpected odd core")
    # At c=43/5000, 2+64*r-1/r > 92 and 41*sqrt(a_5) < 92.
    if not ((64*9957-4957)**2 > 90**2*9957*4957 and
            41**2*24957 < 92**2*4957):
        raise ArithmeticError("row 91 prices")


def verify():
    odd_rows()
    for gain, expected in (
        (1, {(3,)*5, (1, 3, 3, 3), (1, 1, 3)}),
        (2, {(3,)*6, (1, 3, 3, 3, 3)}),
    ):
        hits = set()
        nodes = count = 0
        for labels in patterns(gain):
            count += 1
            possible, size = check(labels, gain)
            nodes += size
            if possible:
                hits.add(labels)
        print(gain, count, nodes, sorted(hits))
        if hits != expected:
            raise ArithmeticError("unexpected list of surviving ordinary cores")
    first_bonus()
    odd_core()


if __name__ == "__main__":
    verify()
