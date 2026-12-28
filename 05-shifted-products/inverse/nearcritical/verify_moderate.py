"""Integer certificates for moderate-shifts.md. Run python -B verify_moderate.py."""
from math import isqrt
from verify_window import C, D, high_subarrays, propose

# Row -> (pair value d, high multiplicity, reciprocal multiplicity).
TABLE = {
    10: [(2, 6, 3), (2, 7, 1)], 11: [(2, 7, 2), (3, 6, 2)],
    12: [(2, 7, 4)], 13: [(2, 8, 3), (2, 9, 1)], 15: [(2, 9, 4)],
    16: [(2, 11, 1)], 18: [(2, 11, 4), (2, 12, 2)], 20: [(2, 12, 5)]
}
ENDS = [(8, 7), (5, 4)]  # endpoints for 1/(1-c)
JUMP = [isqrt(4*(7+8*w)*D*D//7)-2*D for w in range(26**2+1)]


def emit(U, H, budget, dp, gain):
    """All high subarrays and sorted cross matrices still possible in this box."""
    h = len(U)
    cap = tuple(1+(7*(x-D)-1)//(8*D) for x in U)

    def rows(row=(), cost=0):
        i = len(row)
        if i == h:
            if any(row):
                yield sum(row), row, cost
            return
        for m in range(1+min(cap[i], row[-1] if row else cap[i])):
            z = (8*m-1)*D*D//(7*U[i]) if m else 0
            yield from rows(row+(m,), max(z, cost))

    choices = list(rows())

    def cross(t, b, prev):
        if t == 0:
            yield ()
            return
        if dp[t] >= b:
            return
        for j, row, cost in choices:
            if j <= t and cost+dp[t-j] < b and all(x <= v for x, v in zip(row, prev)):
                for rest in cross(t-j, b-cost, row):
                    yield (row,)+rest

    for M, g in high_subarrays(H, gain):
        if M[0][0]:
            for j in range(1, g+1):
                count = len(dp)-1-g+j
                if count >= 0:
                    for G in cross(count, budget, cap):
                        yield j, M, G


def patterns(k, h):
    """Integer intervals enclose continuous high values. k is the reduced row."""
    cases = set()
    n, need, cells = k+1-h, C(k)-C(h)+1, 0
    A = 16*h-7*(h-1)
    B = 2*h*(8*(n-h)+7*(h-1))
    F = 16*h*(h-1-C(n-1))
    disc = B*B+4*A*F
    if disc <= 0:
        return 0, cases
    root = isqrt(disc*D*D)+1
    lo = max((B*D-root)//(2*A), 4*(h-n)*D//7, JUMP[1])
    hi = min(n*D, 1+(B*D+root)//(2*A))

    def visit(L, R):
        nonlocal cells
        cells += 1
        sl, sr = sum(L), sum(R)
        if sl >= hi or sr <= lo:
            return
        v = hi-sl
        for i in range(h):
            v += L[i]
            R[i] = min(R[i], (v+i)//(i+1))
            if R[i] <= L[i]:
                return
        r = max(sl, lo)
        U = [D+z for z in R]
        # A suffix strictly below sqrt(15/7) is independent on tight edges.
        mass, tail, col = h*D+sl, 0, 0
        for i in range(h-1, -1, -1):
            if 7*U[i]**2 > 15*D*D:
                break
            tail += D+L[i]
            while col < h and 7*U[i]*U[col] > 15*D*D:
                mass -= D+L[col]
                col += 1
            if mass+tail >= (k+1)*D:
                return
        H = tuple(tuple((7*(x*y-D*D)-1)//(8*D*D) for y in U[i+1:])
                  for i, x in enumerate(U))
        W = sum(map(sum, H))
        q = h*D+max(r, (n-h)*D//2)
        cap = (q*((h+n)*D-q)-1)//(D*D)
        if not W or W+cap < need:
            return
        budget = n*D-r
        loss = pairs = 0
        near = [False]*h
        for i, row in enumerate(H):
            for j, w in enumerate(row, i+1):
                z = (D+L[i])*(D+L[j])-D*D
                loss += max(0, 7*z-8*w*D*D)
                pairs += max(JUMP[w], L[i]+L[j])
                if w and 4*z <= 5*w*D*D:
                    near[i] = near[j] = True
        if sum(D+L[i] for i in range(h) if not near[i] and 7*U[i] <= 15*D) >= budget:
            return
        x = min(sr, max(r, (B*D)//(2*A)))
        if 2*h*loss >= F*D**2+B*x*D-A*x*x+A:
            return
        prices = sorted((j*D)//(7*x) for x in U for j in range(7*D, 7*x, 8*D))
        dp = [0]
        for t in range(1, cap+1):
            cost = min(dp[t-v]+z for v, z in enumerate(prices[:t], 1))
            if cost >= budget:
                break
            dp.append(cost)
        excess = W+len(dp)-1-need
        if excess < 0:
            return
        if all(pairs+(h-1)*dp[t]-(JUMP[1]+1)*(W+t-need) >= (h-1)*n*D
               for t in range(max(0, need-W), len(dp))):
            return
        # Branching choices affect time only. At a leaf keep all possible demands.
        _, i = max(((b-a)*(4*h-abs(h-2*i)), i) for i, (a,b) in enumerate(zip(L,R)))
        width = R[i]-L[i]
        if (not excess or (excess <= 3 and width <= D//12)
                or (excess <= 6 and width <= D//24) or width <= D//128):
            cases.update(emit(U, H, budget, dp, 1+excess))
            return
        mid = (R[i]+L[i])//2
        mid = next((x for x in (D//2, 4*D//5, D, D//4) if abs(mid-x)*4 < width), mid)
        visit(L, R[:i]+[min(mid,x) for x in R[i:]])
        visit([max(mid,x) for x in L[:i+1]]+L[i+1:], R)

    if lo < hi:
        visit([0]*h, [hi]*h)
    return cells, cases


def excluded(k, h, size, E, anchors=()):
    """AM-GM bound at c=1/8. Only propose() and its hints use floats."""
    edges = [(i,j,7*(7+8*w)) for i,j,w in E]
    edges.extend((i,i,(7+8*w)**2) for i,w in enumerate(anchors))
    y, mul = propose([(i,j,4*z/49) for i,j,z in edges], h, size)
    P = 10**8
    left = [P]*size
    cost = 0
    for (i,j,z), w in zip(edges, mul):
        a = min(left[i], max(0, int(w*P/y[i])))
        left[i] -= a
        b = min(left[j], max(0, int(w*P/y[j])))
        left[j] -= b
        cost += isqrt(4*z*a*b)//7
    return cost+sum(left[:h]) >= P*(k+1)


def parts(t, cap, h):
    if t == 0:
        yield ()
    if h:
        for i in range(1, min(t, cap)+1):
            for rest in parts(t-i, i, h-1):
                yield (i,)+rest


def match(V, E):
    """Match left copies in groups to individual right copies."""
    links = [[] for _ in V]
    slots = [range(sum(V[:i]), sum(V[:i+1])) for i in range(len(V))]
    for i,j in E:
        links[i].extend(slots[j])
        links[j].extend(slots[i])
    mate = [None]*sum(V)

    def fill(i, seen):
        if i in seen:
            return False
        seen.add(i)
        for j in links[i]:
            if mate[j] is None or fill(mate[j], seen):
                mate[j] = i
                return True
        return False

    return all(fill(i, set()) for i,v in enumerate(V) for _ in range(v))


def certified(k, g, h, ell, E):
    for d, m, t in TABLE.get(k, []):
        if d*C(m)+m*t < C(k)+g:
            continue
        b = d-1
        for r in range(3):
            ranks = [b+r]+[b]*(h-1)+[0]*ell
            if any((h+ell-m-t)*q+(sum(ranks)-m*b)*p < 0 for p,q in ENDS):
                continue
            links = [(i,j) for i,j,w in E if all(
                (q+p*ranks[i])*(q+p*ranks[j]) <= (q+p*b)*(q+p*w) for p,q in ENDS)]
            if all(match([q+p*z for z in ranks], links) for p,q in ENDS):
                return True
    return False


def main():
    total = count = alive = 0
    for k in range(7, 26):
        survivors = 0
        for h in range(2, k+1):
            cells, cases = patterns(k, h)
            total += cells
            count += len(cases)
            for g,H,G in cases:
                E = [(i,j,w) for i,row in enumerate(H) for j,w in enumerate(row,i+1) if w]
                E.extend((i,j,w-1) for j,row in enumerate(G,h) for i,w in enumerate(row) if w)
                n = h+len(G)
                if C(h)+sum(w+(j >= h) for i,j,w in E) != C(k)+g:
                    raise ArithmeticError("inconsistent score")
                if excluded(k, h, n, E):
                    continue
                survivors += 1
                if k >= 9 and not certified(k, g, h, len(G), E):
                    raise ArithmeticError("price", k, g, H, G)
                if g >= 2:
                    z = max(1, k-h-g+1)
                    if g > 2*(k-h) or not all(excluded(k,h,n,E,I) for I in parts(z,z,h)):
                        raise ArithmeticError("ones", k, g, H, G)
        print(k, survivors, flush=True)
        alive += survivors
    print(total, "boxes,", count, "records,", alive, "survivors")


if __name__ == "__main__":
    main()
