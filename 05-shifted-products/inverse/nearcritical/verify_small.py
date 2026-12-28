"""Check the last two rows of small-budgets.md. No files or external packages."""

from fractions import Fraction as F
from math import isqrt

from verify_window import propose  # numerical hints, never a comparison


def grow(G):
    """Add one unit to a sorted upper triangle, omitting trailing zeroes."""
    for i in range(len(G) + 1):
        row = G[i] if i < len(G) else ()
        for j in range(len(row) + 1):
            z = row[j] if j < len(row) else 0
            if i and (len(G[i-1]) <= j+1 or G[i-1][j+1] <= z):
                continue
            if j and row[j-1] <= z:
                continue
            yield G[:i] + (row[:j] + (z+1,) + row[j+1:],) + G[i+1:]


def squared_goal(M, d):
    a, b = 1+d, 1+2*d
    return {11: 8*a+16, 12: 9*a+12+4/a, 13: F(36),
            16: 16*a+8+1/a, 17: 12*a+24,
            18: 9*b+18+9/b, 19: F(49)}[M]


P = 10**8


def verified(G, M):
    if G[0][0] == 1:
        return True  # binary bound
    end = {17: F(13, 12), 18: F(17, 16)}.get(M, F(5, 4))
    left, right = squared_goal(M, F(1)), squared_goal(M, end)
    p, q = end.numerator, end.denominator
    n = len(G[0])+1
    edges = [(i, j, b) for i, row in enumerate(G)
             for j, b in enumerate(row, i+1)]
    mass, weights = propose([(i, j, 4*b) for i, j, b in edges], 0, n)
    avail = [P]*n
    lo = hi = 0
    for (i, j, b), w in zip(edges, weights):
        r = max(0, min(avail[i], int(P*w/mass[i])))
        s = max(0, min(avail[j], int(P*w/mass[j])))
        avail[i] -= r
        avail[j] -= s
        lo += isqrt(4*r*s*b)
        hi += isqrt(4*r*s*(q+p*(b-1))//q)
    if lo**2 >= P**2*left and (left == right or hi**2 > P**2*right):
        return True

    # For ties at d=1, find a matching between groups of identical copies.
    R = {32: 2, 48: 3, 36: 1, 49: 1}.get(left)
    if not R:
        return False
    sizes = [round(12*x/(R**0.5)) for x in mass]
    if min(sizes) <= 0 or R*sum(sizes)**2 != 144*left:
        return False
    adj = [{} for _ in sizes]
    for i, j, b in edges:
        if R*sizes[i]*sizes[j] == 144*b:
            adj[i][j] = adj[j][i] = b
    mates = [[None]*v for v in sizes]

    def assign(i, seen):
        for j in adj[i]:
            if j in seen:
                continue
            seen.add(j)
            for k, old in enumerate(mates[j]):
                if old is None or assign(old, seen):
                    mates[j][k] = i
                    return True
        return False

    for i, count in enumerate(sizes):
        for _ in range(count):
            if not assign(i, set()):
                return False
    used = [0]*n
    hi = 0
    for j, row in enumerate(mates):
        for i in row:
            b = adj[j][i]
            used[i] += 1
            hi += isqrt(P*P*R*(q+p*(b-1))//(q*b))
    return used == sizes and (left == right or hi**2 > 144*P**2*right)


def main():
    matrices = {()}
    for M in range(1, 20):
        matrices = {H for G in matrices for H in grow(G)}
        if M in (11, 12, 13, 16, 17, 18, 19):
            remaining = sorted(G for G in matrices if not verified(G, M))
            print(M, len(matrices), remaining)


if __name__ == "__main__":
    main()
