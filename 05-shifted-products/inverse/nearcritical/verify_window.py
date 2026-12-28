"""Exact finite reduction for finite-window.md. Run with python -B verify_window.py.

Only the proposal of AM-GM weights uses floating point. Every accepted
inequality is checked with integers. No external packages or output files.
"""

from math import isqrt, sqrt

D = 1 << 16


def C(x):
    return x * (x - 1) // 2


def excess_interval(h, n):
    """Enclose D*r in [lo, hi) using the strict quadratic inequality."""
    a = 3 * h + 2
    b = 5 * h * (n - h) + 4 * h * (h - 1)
    g = 5 * h * (h - 1 - C(n - 1))
    disc = b * b + 4 * a * g
    if disc <= 0:
        return None
    root = isqrt(disc * D * D)
    lo = max(D, (b * D - root) // (2 * a) - 1, 5 * D * (h - n) // 8)
    hi = min(n * D, (b * D + root) // (2 * a) + 1)
    return (lo, hi) if lo < hi else None


def high_subarrays(H, gain):
    """Delete at most gain - 1 units, keeping the triangular array sorted."""
    yield H, gain
    if gain <= 1:
        return
    for i, row in enumerate(H):
        for p, e in enumerate(row):
            j = i + 1 + p
            if e == 0 or (j + 1 < len(H) and row[p + 1] == e):
                continue
            if i + 1 < j and H[i + 1][p - 1] == e:
                continue
            smaller = row[:p] + (e - 1,) + row[p + 1:]
            yield from high_subarrays(H[:i] + (smaller,) + H[i + 1:], gain - 1)


def enumerate_patterns(H, U, budget, dp, gain):
    """Generate high extras and cross rows for strictly positive excess."""
    h = len(U)
    cap = tuple(1 + (4 * x - 4 * D - 1) // (5 * D) for x in U)

    def low_rows(row=(), cost=0):
        i = len(row)
        if i == h:
            if any(row):
                yield sum(row), row, cost
            return
        for b in range(min(cap[i], row[-1] if row else cap[i]) + 1):
            z = ((5 * b - 1) * D * D) // (4 * U[i]) if b else 0
            yield from low_rows(row + (b,), max(cost, z))

    types = list(low_rows())

    def cross_matrices(m, left, previous):
        if m == 0:
            yield ()
            return
        if dp[m] >= left:
            return
        for t, row, cost in types:
            if t > m or dp[m - t] + cost >= left:
                continue
            if any(b > q for b, q in zip(row, previous)):
                continue
            for rest in cross_matrices(m - t, left - cost, row):
                yield (row,) + rest

    for A, g in high_subarrays(H, gain):
        if not A[0][0]:
            continue
        for excess in range(1, g + 1):
            m = len(dp) - 1 - g + excess
            if m >= 0:
                for G in cross_matrices(m, budget, cap):
                    yield A, G, excess


def pattern_set(h, n, lo, hi):
    """Subdivide high-coordinate boxes, switching to integer demands at leaves."""
    need = C(h + n - 1) - C(h)
    patterns = set()
    nodes = 0

    def visit(L, R):
        nonlocal nodes
        nodes += 1
        # L_i <= D*(x_i-1) < R_i. High coordinates are nonincreasing.
        sl = sum(L)
        if sl >= hi or sum(R) <= lo:
            return
        for i in range(h):
            R[i] = min(R[i], (hi - sum(L[i + 1:]) + i) // (i + 1))
            if R[i] <= L[i]:
                return
        U = [D + z for z in R]
        H = tuple(tuple((4 * x * y - 4 * D * D - 1) // (5 * D * D)
                        for y in U[i + 1:]) for i, x in enumerate(U))
        W = sum(map(sum, H))
        if W == 0:
            return
        r_min = max(sl, lo)
        q = h * D + max(r_min, (n - h) * D // 2)
        limit = (q * ((h + n) * D - q) - 1) // (D * D)
        if W + limit <= need:
            return
        # A low vertex earning j points costs at least prices[j-1]/D.
        prices = sorted((a * D) // (4 * x) for x in U
                        for a in range(4 * D, 4 * x, 5 * D))
        budget = n * D - r_min
        dp = [0]
        for j in range(1, limit + 1):
            cost = min(dp[j - b - 1] + z for b, z in enumerate(prices[:j]))
            if cost >= budget:
                break
            dp.append(cost)
        gain = W + len(dp) - 1 - need
        if gain <= 0:
            return
        widths = [b - a for a, b in zip(L, R)]
        width = max(widths)
        if gain == 1 or (gain <= 3 and width <= D // 24) or width <= 8:
            patterns.update(enumerate_patterns(H, U, budget, dp, gain))
            return
        i = widths.index(width)
        mid = (L[i] + R[i]) // 2
        visit(L, R[:i] + [min(mid, x) for x in R[i:]])
        visit([max(mid, x) for x in L[:i + 1]] + L[i + 1:], R)

    visit([0] * h, [hi] * h)
    return patterns, nodes


def propose(edges, h, size):
    """Numerical hints only. The caller certifies or rejects each proposal."""
    edge_weights = [0.0] * len(edges)
    self_weights = [0.0] * h
    mass = [0.0] * size
    for _ in range(100):
        change = 0.0
        for p, (i, j, z) in enumerate(edges):
            x, y = mass[i], mass[j]
            step = max(-edge_weights[p], (sqrt((x - y)**2 + z) - x - y) / 2)
            if step:
                mass[i] += step
                mass[j] += step
                edge_weights[p] += step
                change = max(change, abs(step))
        for i in range(h):
            step = max(-self_weights[i], 1 - mass[i])
            if step:
                mass[i] += step
                self_weights[i] += step
                change = max(change, abs(step))
        if change < 1e-10:
            break
    return mass, edge_weights


def hall_bound(edges, h, q, target):
    """Hall's condition on groups of identical copies with target lengths q_i/6."""
    if min(q) <= 0 or sum(q) < 6 * target:
        return False
    neighbors = [{i} if i < h and x <= 6 else set() for i, x in enumerate(q)]
    for i, j, z in edges:
        if q[i] * q[j] <= 9 * z:
            neighbors[i].add(j)
            neighbors[j].add(i)
    for mask in range(1, 1 << len(q)):
        demand = 0
        seen = set()
        for i, x in enumerate(q):
            if mask & (1 << i):
                demand += x
                seen.update(neighbors[i])
        if demand > sum(q[j] for j in seen):
            return False
    return True


def excluded(H, G, target):
    """Prove sum >= target from pair constraints x_i*x_j >= z/4."""
    h = len(H)
    size = h + len(G)
    edges = [(i, j, 4 + 5 * t) for i, row in enumerate(H)
             for j, t in enumerate(row, i + 1) if t]
    edges.extend((i, j, 5 * t - 1) for j, row in enumerate(G, h)
                 for i, t in enumerate(row) if t)
    mass, weights = propose(edges, h, size)
    P = 10**9
    unused = [P] * size
    bound = 0
    for w, (i, j, z) in zip(weights, edges):
        a = max(0, min(unused[i], int(w * P / mass[i])))
        b = max(0, min(unused[j], int(w * P / mass[j])))
        unused[i] -= a
        unused[j] -= b
        bound += isqrt(z * a * b)
    if bound + sum(unused[:h]) >= P * target:
        return True
    return hall_bound(edges, h, [round(6 * x) for x in mass], target)


def main():
    cases = nodes = count = 0
    survivors = []
    for h in range(2, 27):
        for n in range(2, 18):
            interval = excess_interval(h, n)
            if interval is None:
                continue
            cases += 1
            patterns, visited = pattern_set(h, n, *interval)
            count += len(patterns)
            nodes += visited
            k = h + n - 1
            for H, G, gain in patterns:
                if C(h) + sum(map(sum, H)) + sum(map(sum, G)) != C(k) + gain:
                    raise ArithmeticError("inconsistent score")
                if not excluded(H, G, k + 1):
                    survivors.append((k, h, gain, H, G))
    print(f"{cases} cases, {nodes} boxes, {count} patterns, {len(survivors)} survivors")
    print("k h gain | high extras | cross rows")
    for k, h, gain, H, G in sorted(survivors):
        print(k, h, gain, "|", H[:-1], "|", G)


if __name__ == "__main__":
    main()
