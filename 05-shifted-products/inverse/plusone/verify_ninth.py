"""Integer certificates for ninth-row.md. Run python -B verify_ninth.py [9 10 11]."""

from fractions import Fraction as F
from math import isqrt, sqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "nearcritical"))
from verify_window import C, high_subarrays, propose

D, P = 1 << 13, 10**8


def patterns(k, h):
    """High boxes, followed by all affordable integer demand patterns."""
    found = set()
    excess = (k+1-h)*D
    need = C(k)-C(h)
    boxes = 0

    def visit(L, R):
        nonlocal boxes
        boxes += 1
        sl = sum(L)
        if sl >= excess:
            return
        for i in range(h):
            R[i] = min(R[i], (excess-sum(L[i+1:])+i)//(i+1))
            if R[i] <= L[i]:
                return
        U = [D+x for x in R]
        H = tuple(tuple((x*y-1)//(D*D)-1 for y in U[i+1:]) for i, x in enumerate(U))
        W = sum(map(sum, H))
        q = max(h*D+sl, (k+1)*D//2)
        limit = (q*((k+1)*D-q)-1)//(D*D)
        if not W or W+limit <= need:
            return
        cap = tuple((x-1)//D for x in U)
        prices = sorted(j*D*D//x for x, b in zip(U, cap) for j in range(1, b+1))
        dp = [0]
        for j in range(1, limit+1):
            cost = min(dp[j-b-1]+z for b, z in enumerate(prices[:j]))
            if cost >= excess-sl:
                break
            dp.append(cost)
        gain = W+len(dp)-1-need
        if gain <= 0:
            return
        widths = [b-a for a, b in zip(L, R)]
        w = max(widths)
        if gain > 1 and w > (D//5 if gain <= 3 else D//10):
            i = widths.index(w)
            mid = (L[i]+R[i])//2
            visit(L, R[:i]+[min(mid, x) for x in R[i:]])
            visit([max(mid, x) for x in L[:i+1]]+L[i+1:], R)
            return

        def low(row=(), price=0):
            i = len(row)
            if i == h:
                if price:
                    yield sum(row), row, price
                return
            for b in range(min(cap[i], row[-1] if row else cap[i])+1):
                yield from low(row+(b,), max(price, b*D*D//U[i]))

        def cross(m, left, prev):
            if m == 0:
                yield ()
                return
            for t, row, cost in types:
                if t > m or dp[m-t]+cost >= left or any(a > b for a, b in zip(row, prev)):
                    continue
                for rest in cross(m-t, left-cost, row):
                    yield (row,)+rest

        types = None
        for A, g in high_subarrays(H, gain):
            if not A[0][0]:
                continue
            lower = L[:]
            for i, row in enumerate(A):
                for j, t in enumerate(row, i+1):
                    if t:
                        lower[i] = max(lower[i], (1+t)*D*D//U[j]-D)
                        lower[j] = max(lower[j], (1+t)*D*D//U[i]-D)
            left = excess-sum(lower)
            for score in range(1, g+1):
                m = len(dp)-1-g+score
                if m >= 0 and dp[m] < left:
                    if types is None:
                        types = list(low())
                    for G in cross(m, left, cap):
                        found.add((A, G, score))

    visit([0]*h, [excess]*h)
    return found, boxes


def regions(k, g):
    """Endpoints in thousandths, squared majorant, matching scale."""
    def price(r, j, n):
        return lambda e: (n+r*(j+(j-1)*e))**2/(j+(j-1)*e)
    if k == 9:
        if g == 1:
            return [(0, 73, lambda e: F(841, 9)+57*e, 29),
                    (73, 250, lambda e: 70+F(40, 3)*(2+e), 0)]
        if g == 2:
            return [(0, 10, lambda e: (24+18*e)**2/(6+5*e), 24),
                    (10, 150, price(4, 3, 5), 0)]
        if g <= 4:
            return [(0, 60, price(5, 3, 2), 17), (60, 100, price(5, 2, 4), 0)]
        if g <= 6:
            return [(0, 65, price(6, 2, 2), 14)]
    if k == 10:
        if g <= 3:
            return [(0, 250, price(6, 2, 3), 15)]
        if g == 4:
            return [(0, 180, price(7, 2, 1), 15)]
        if g in (5, 6):
            return [(0, 20, price(g, 3, 19-3*g), 19)]
    if k == 11:
        if g == 1:
            return [(0, 250, price(7, 2, 2), 16)]
        if g == 2:
            return [(0, 160, price(6, 3, 2), 20)]
        if g == 3:
            return [(0, 60, lambda e: F(1681, 12)+75*e, 41)]
    return [(0, 0, lambda e: F((k+1)**2), k+1)]


def matched(edges, h, x, L, t, R, scale):
    """Exact left equality via a matching. High vertices permit loops."""
    K = 12*scale
    v = [round(z*K/sqrt(L)) for z in x]
    if min(v) < 1 or sum(v) != K:
        return False
    adj = [{} for _ in v]
    for i, j, b in edges+[(i, i, 0) for i in range(h)]:
        if L*v[i]*v[j] == K*K*(1+b):
            adj[i][j] = adj[j][i] = b
    mates = [[None]*w for w in v]

    def assign(i, seen):
        for j in adj[i]:
            if j in seen:
                continue
            seen.add(j)
            for r, old in enumerate(mates[j]):
                if old is None or assign(old, seen):
                    mates[j][r] = i
                    return True
        return False

    if not all(assign(i, set()) for i, w in enumerate(v) for _ in range(w)):
        return False
    used = [0]*len(v)
    high = 0
    for j, row in enumerate(mates):
        for i in row:
            b = adj[i][j]
            used[i] += 1
            high += isqrt(P*P*(1000*(1+b)+t*b)//(1000*(1+b)))
    return used == v and (not t or L*high**2 > R*(P*K)**2)


def residual(k, A, G, g):
    h = len(A)
    edges = [(i, j, b) for i, row in enumerate(A) for j, b in enumerate(row, i+1) if b]
    edges.extend((i, j, b-1) for j, row in enumerate(G, h) for i, b in enumerate(row) if b)
    if C(h)+sum(map(sum, A))+sum(map(sum, G)) != C(k)+g:
        raise ArithmeticError("inconsistent demand")
    mass, weights = propose([(i, j, 4*(1+b)) for i, j, b in edges], h, h+len(G))
    free = [P]*len(mass)
    terms = []
    for (i, j, b), w in zip(edges, weights):
        if w <= 0:
            continue
        a = min(free[i], int(P*w/mass[i]))
        r = min(free[j], int(P*w/mass[j]))
        free[i] -= a
        free[j] -= r
        terms.append((4*a*r, b))
    base = sum(free[:h])

    def bound(e):
        return (base+sum(isqrt(v*(1000*(1+b)+e*b)//1000) for v, b in terms))**2

    if bound(0) > P*P*(k+1)**2 or matched(edges, h, mass, (k+1)**2, 0, 0, k+1):
        return False
    for s, t, f, n in regions(k, g):
        L, R = f(F(s, 1000)), f(F(t, 1000))
        if bound(s) > P*P*L and bound(t) > P*P*R:
            continue
        if s or not matched(edges, h, mass, L, t, R, n):
            return True
    return False


def verify(k):
    if k not in (9, 10, 11):
        raise ValueError("expected row 9, 10 or 11")
    boxes = count = 0
    rows = []
    for h in range(3 if k == 9 else 4, k+1):
        records, visited = patterns(k, h)
        count += len(records)
        boxes += visited
        for A, G, g in records:
            if residual(k, A, G, g):
                rows.append((g, A[:-1], G))
    print(k, "boxes", boxes, "patterns", count, "residuals", len(rows))
    for g, A, G in sorted(rows):
        print(C(k)+g, A, "|", G)


if __name__ == "__main__":
    for row in (list(map(int, sys.argv[1:])) or [9, 10, 11]):
        verify(row)
