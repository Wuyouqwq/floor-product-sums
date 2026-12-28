"""Exact checks for 03-graph-onset.md. Run with python -B graph_last.py."""

from fractions import Fraction
from itertools import combinations
from math import ceil, floor, isqrt


import two_value as tv
from finite_moments import root, clip


def target(k, j):
    z = 2 * k * (k - 1) + 4 * j
    m = isqrt(z - 1) + 1
    a = isqrt(m * m - z)
    a -= (m + a) % 2
    return (m - a) // 2, a + 1


EXTRA = {
    62: (43, 2, 63),
    91: (64, 1, 92),
    103: (67, 5, 99),
    190: (130, 2, 186),
    359: (249, 3, 355),
}

# Each triple is N,L,B for the upper endpoint N*r+L/r=B.
END = {
    35: (23, 4, 36), 33: (23, 1, 34), 30: (19, 5, 31),
    28: (19, 2, 29), 23: (15, 3, 24), 21: (12, 2, 19),
    18: (11, 4, 19), 16: (2, 0, 3), 11: (7, 2, 12),
    10: (5, 5, 11), 9: (6, 1, 10), 8: (4, 4, 9), 7: (3, 5, 8),
}


def edge(k):
    return END[min(i for i in END if i >= min(k, 35))]


def nonnegative(price, base):
    """Test A*r + B/r >= C at the larger root of a*r + b/r = d."""
    A, B, C = price
    a, b, d = base
    D = d*d - 4*a*b
    y = A*d - a*C
    x = y*d + 2*a*(a*B - A*b)
    if y >= 0:
        return x >= 0 or y*y*D >= x*x
    return x >= 0 and x*x >= y*y*D


def check_endpoints():
    grid = [tv.cut(e) for e in END.values()]
    assert all(x < y for x, y in zip(grid, grid[1:]))
    for k in range(16, 44):
        for j in (0, 1):
            for n in range(1, k+1):
                l = tv.minimum(k, n, j)
                price = (n, l, k+1) if j else (n-2, l, k-2)
                assert nonnegative(price, edge(k))


def has_two(k, p, q):
    n, l = target(k, 2)
    return tv.affordable((n, l, k + 1), p, q)


def graph_onset(c):
    """Exact graph onset for a rational shift 0 < c < 1."""
    if isinstance(c, float):
        raise TypeError("Use an exact fraction or a string for c.")
    p, q = Fraction(c).as_integer_ratio()
    if not 0 < p < q:
        raise ValueError("Expected 0 < c < 1.")
    if not tv.affordable(END[35], p, q):
        return next((k+1 for k, e in END.items() if tv.affordable(e, p, q)), 7)
    start = tv.onset(Fraction(p, q))
    for k, price in EXTRA.items():
        if k >= start and tv.affordable(price, p, q):
            start = k + 1
    if 100*p <= q:
        return max([start] + [k+1 for k, _, _ in tv._pell_candidates(p, q)
                             if k >= start and has_two(k, p, q)])
    for k in range((7 * q - 1) // (2 * p), start - 1, -1):
        if has_two(k, p, q):
            return k + 1
    return start


def medium(k):
    """Part IV, appendix A, at the exact lower endpoint of each row."""
    end = tv.cut(edge(k))
    t, c = Fraction(end - (k != 16), tv.D), Fraction(end, tv.D)
    r0 = root((2-t)/(1-t))
    r = root((2-c)/(1-c)) + Fraction(1, 10**7)
    a2 = (2-c)/(1-c)
    xmax = a2/root((4-c)/(1-c))
    low = root(2*(2-t)/(1-t)) - 2
    u = (3-2*t)/(4-2*t)
    slopes = (0,1,Fraction(9,5))
    bounds = {s:1000 for s in slopes}
    records = 0
    hmax = floor(u*(k+1))
    for j,T in [(0,k+2*r-2), (1,k+1)]:
        for n in range(1+k//2):
            m,V = k-n,T-n
            target = m*(m-1)+2*j+2*n
            for h in range(1,floor(u*V)+1):
                if V**2/(1+t+(1-t)/h)+t*h*(h-1) < target:
                    continue
                top = (u*V-h)/(2*u-1)
                base = 3*h+t*(V**2-h*h)-V**2+target
                def N(q,B=top):
                    a = Fraction(9,10)
                    vals = []
                    for s in (0,1):
                        C = 1+t-2*t*a*s
                        L = (q-2*t*V+Fraction(5,2)*(1-t)-2*t*a*h
                             +s*(t-3-Fraction(25,16)*(1-t)+2*t*a*V))
                        S = clip(-L/(2*C),0,B)
                        vals.append(base+S*(C*S+L))
                    return min(vals)
                R = u*V-N(2*u)
                if R<0:
                    continue
                records += 1
                assert N(0)>max(2,R/4)
                for q in slopes:
                    bounds[q] = min(bounds[q],N(q))
                if n:
                    assert N(2)>4+h*(3-2*r0)
                elif h*r0<=T:
                    b = ceil(N(0,min(top,T-h*r0)))
                    p = t/(2-t)
                    assert T*T-target-2*T/r-p*T*T+(1/r+p*T)**2/(1+p)<b

    # A single selected group bounds the contribution of all groups.
    groups = 0
    for i in range(1,hmax):
        for j in range(1,hmax-i+1):
            I,J,m = i*(i-1),j*(j-1),min(i,j)
            for l in (2,3,4):
                L = (l-t)/(2-t)
                U = min((l+1-c)/(2-c),(2-c)/(1-c))
                v = clip(Fraction(i,j),L,U)
                cap = min(i*(1+1/v),j*(1+v))
                U0 = min((l+1-t)/(2-t),(2-t)/(1-t))
                if I<=J*L*L:
                    w = I/L+J*L
                elif I>=J*U0*U0:
                    w = I/U0+J*U0
                else:
                    w = 2*root(I*J)
                loss = (2-t)*w-(1-t)*I-(l-t)*J
                G = cap-loss
                if m==1:
                    G = max(G,2*G-2)
                if G < bounds[slopes[l-2]]:
                    continue
                q = k-i-2*j
                assert l == 4 and (q < min(i,2*j) or (k,i,j)==(24,8,4))
                if q < 0:
                    continue
                groups += 1
                sigma = min(i,2*j)*low
                assert sigma + 1/xmax + xmax/a2 - 1 > 2*r-2
                assert sigma + Fraction(81,100) - 10*(xmax-1) > 1
    return records, groups


def small_boxes(k):
    """Part IV, appendix B, with a graph target and an independent set bound."""
    def C(h):
        return h*(h-1)//2

    D = 1024
    Z = D*D
    a, b, d = edge(k)
    A = ((D*d + isqrt(Z*(d*d-4*a*b)))//(2*a))**2 - Z
    patterns = {(7,3):5,(8,4):4,(9,6):1,(10,5):5,
                (11,7):2,(12,6):6,(13,8):3}
    nodes = pure = 0

    def visit(L,U,V):
        """Exclude all targets in one ordered box, or split it."""
        nonlocal nodes,pure
        nodes+=1
        q=rest=sum(L)
        if q>=V: return
        for i in range(h):
            rest-=L[i]
            U[i]=min(U[i],(V-rest+i)//(i+1))
            if L[i]>U[i]: return
        V=min(V,T-sum(x for x,u in zip(L,U) if U[0]*u<Z+A))
        if q>=V: return
        # Required score beyond the one-point high clique.
        label=sum(1+(u*D-Z)//A for u in U)
        goal=C(p)+m*max(1,p-label)-C(h)
        if U[0]*U[1] < Z+A:
            return
        for i in range(h-1):
            if U[i]*U[i+1] < Z+A:
                if 2*sum(L[i:]) >= T:
                    return
                break
        w=loss=0
        for i,j in pairs:
            v=(U[i]*U[j]-Z)//A
            w+=v
            loss+=max(0,L[i]-U[j])**2+2*h*max(0,L[i]*L[j]-Z-v*A)
        need=goal-w
        b=max(q,T//2)
        if need*Z>=b*(T-b): return
        # Maximize 2*r*x-a*x*x over x >= q.
        a=2*h*A-(h-1)*Z
        r=h*A*T
        e=2*h*A*goal+(h-1)*h*h*Z+loss
        v=max(r,a*q)
        if v*(2*r-v)<=a*Z*e: return
        if not m and l is not None and U[0]**2<Z+2*A and (T-q)*U[0]<(l+1)*Z:
            pure+=1
            return
        # Optimistic cost of the required low-high score.
        if need>0:
            prices=sorted((Z+j*A)//u for u in U for j in range(1+(u*D-Z)//A))
            dp=[0]
            for n in range(1,need+1):
                cost=min(dp[n-j]+c for j,c in enumerate(prices[:n],1))
                if q+cost>=T: return
                dp.append(cost)
            V=min(V,T-cost)
        d,i=max((U[i]-L[i],i) for i in range(h))
        if d<=1: raise ValueError(k,m,h,L,U,q,need)
        b=(U[i]+L[i])//2
        visit(L,U[:i]+[min(u,b) for u in U[i:]],V)
        visit([max(x,b) for x in L[:i+1]]+L[i+1:],U,V)

    for m in range(1+k//2):
        p = k-m
        T = (p+1)*D
        for h in range(2,p):
            l = patterns.get((k,h))
            pairs = list(combinations(range(h),2))
            visit([D]*h,[T]*h,T)
    return nodes, pure


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check_endpoints()
    boxes = tuple(map(sum, zip(*(small_boxes(k) for k in range(7, 16)))))
    counts = tuple(map(sum, zip(*(medium(k) for k in range(16, 35)))))
    assert boxes == (58344, 36) and counts == (523, 140)
    print("boxes", boxes, "counts", counts)
    survivors = []
    for k in range(35, 302):
        a = next(row[-1] for row in tv.RECORDS if row[0] >= k)
        for j in (0, 1):
            n, l = target(k, j)
            if tv.score(k, n, l) != j:
                continue
            tests = ([(n - 2, l, k - 2)] if j == 0 else
                     [(n, l, k + 1), (n - 4, l + 1, k - 4)])
            assert all(2 * u > v for u, v, _ in tests)
            if all(tv.affordable(v, a) for v in tests):
                survivors.append((k, n, l, j))
    assert survivors == [(62, 43, 2, 1), (91, 64, 1, 1),
                         (103, 71, 4, 1), (190, 134, 1, 1)]
    small = []
    for k in range(302, 528):
        m = isqrt(2 * k * (k - 1) - 1) + 1
        r = m * m - 2 * k * (k - 1)
        if r < 8:
            small.append((k, m, r))
    assert small == [(359, 507, 5)]
    for k, price in EXTRA.items():
        n, l = target(k, 1)
        assert tv.score(k, n, l) == 1
        a = tv.cut(price) - 1
        if k in (62, 91):
            assert a >= 31000 and price == (n, l, k + 1)
            c = 31000
        else:
            assert 3000 <= a < 30761 and price == (n - 4, l + 1, k - 4)
            c = 3000
        assert tv.affordable((100 * n, 100 * l, 100 * k + 94), c)
        assert tv.onset(Fraction(a, tv.D)) <= k
        assert not any(has_two(i, a, tv.D)
                       for i in range(k, (7 * tv.D - 1) // (2 * a) + 1))
        assert all(i <= k or not tv.affordable(v, a) for i, v in EXTRA.items())
        assert graph_onset(Fraction(a, tv.D)) == k + 1
        print(k, a)
    assert graph_onset("1/65") == 203
    assert graph_onset("1/5") == 12
    assert graph_onset("7/16") == 7
    for k, price in list(END.items())[1:]:
        assert graph_onset(Fraction(tv.cut(price)-1, tv.D)) == k+1
    for c in map(Fraction, ("1/100", ".0099", "1/101", "1/135", "1/154",
                            "1/170", "1/187", "1/225", "1/300", "1/555",
                            "1/1001", "1/5000")):
        p, q = c.as_integer_ratio()
        start = tv.onset(c)
        hits = [k+1 for k in range(start, (7*q-1)//(2*p)+1) if has_two(k, p, q)]
        hits += [i+1 for i, e in EXTRA.items() if tv.affordable(e, p, q)]
        assert graph_onset(c) == max([start]+hits)
    print("PASS")


if __name__ == "__main__":
    main()
