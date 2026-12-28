"""Print the residual demand triangles for early-jumps.md. Run with python -B."""

from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "nearcritical"))
from verify_window import propose  # hints only

P = 10**8
END = {22: F(5, 4), 23: F(5, 4), 25: F(8, 7), 26: F(1),
       29: F(11, 8), 31: F(33, 32), 32: F(1)}


def goal(m, d):
    a, b = 1 + d, 1 + 2*d
    return {22: (4*b+1)**2/b, 23: (4*a+3)**2/a, 25: (5*a+1)**2/a,
            26: 64, 29: (5*a+2)**2/a, 31: 16*(2*a+1), 32: 81}[m]


def matched(edges, mass, left, right, d):
    """Alternative allocation giving the left endpoint exactly."""
    K = 12 * {F(169, 3): 13, F(121, 2): 11, 64: 8, 72: 12, 80: 20, 81: 9}[left]
    v = [round(K*x / left**0.5) for x in mass]
    if min(v) < 1 or sum(v) != K:
        return False
    adj = [{} for _ in v]
    for i, j, z in edges:
        if left*v[i]*v[j] == K*K*z:
            adj[i][j] = adj[j][i] = z
    mates = [[None]*n for n in v]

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

    if not all(assign(i, set()) for i, n in enumerate(v) for _ in range(n)):
        return False
    used = [0]*len(v)
    high = 0
    p, q = d.numerator, d.denominator
    for j, row in enumerate(mates):
        for i in row:
            z = adj[i][j]
            used[i] += 1
            high += isqrt(P*P*(q+p*(z-1))//(q*z))
    return used == v and (d == 1 or left*high**2 > right*(P*K)**2)


def visit(G, m):
    if m >= 21:
        if G[0][0] == 1 or sum(G[0]) >= 21:
            return
        edges = [(i, j, z) for i, row in enumerate(G)
                 for j, z in enumerate(row, i+1)]
        mass, weights = propose([(i, j, 4*z) for i, j, z in edges], 0, len(G[0])+1)
        available = [P]*len(mass)
        terms = []
        for (i, j, z), w in zip(edges, weights):
            x = max(0, min(available[i], int(w*P/mass[i])))
            y = max(0, min(available[j], int(w*P/mass[j])))
            available[i] -= x
            available[j] -= y
            terms.append((4*x*y, z-1))

        def bound(d):
            p, q = d.numerator, d.denominator
            return sum(isqrt(x*(q+p*y)//q) for x, y in terms)**2

        low = bound(1)
        if low > 81*P*P:
            return
        if m in END:
            d = END[m]
            left, right = goal(m, F(1)), goal(m, d)
            key = ".".join("".join(map(str, row)) for row in G)
            if (low <= P*P*left or bound(d) <= P*P*right) and not matched(
                    edges, mass, left, right, d):
                remaining[m].append(key)
            if m == 31 and not matched(edges, mass, 81, 81, 1):
                remaining["31 below 9"].append(key)
                if bound(F(65, 64)) < 81*P*P:
                    remaining["31 below 9 at c=1/65"].append(key)
    if m == 32:
        return
    # Reverse deletion of one unit from the last occupied cell.
    row = G[-1]
    top = G[-2][1:] if len(G) > 1 else ()
    if (len(row) == 1 or row[-1] < row[-2]) and (not top or row[-1] < top[len(row)-1]):
        visit(G[:-1] + (row[:-1] + (row[-1]+1,),), m+1)
    if not top or len(row) < len(top):
        visit(G[:-1] + (row+(1,),), m+1)
    if len(row) > 1:
        visit(G + ((1,),), m+1)


if __name__ == "__main__":
    remaining = {m: [] for m in [*END, "31 below 9", "31 below 9 at c=1/65"]}
    visit(((1,),), 1)
    for label, rows in remaining.items():
        print(label, *rows)
