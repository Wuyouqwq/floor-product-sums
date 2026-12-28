"""Integer checks for Part XIX. No floating point or external data."""
from fractions import Fraction as Q
from math import isqrt


def root(x):
    return isqrt(x.numerator // x.denominator)


def basic(p, d):
    n, j = divmod(p, d)
    return d*n*(n-1)//2 + n*j


def phase(k):
    """Lower-bound the score by its left limit at each cut in X=Y^2."""
    b = Q(1, 2)
    A = (k+1)**2
    points = {Q(A)}
    coeff = {d: Q(d-1, d)/b for d in (2, 3, 5, 6, 7)}
    floors = {50: [('0.814', 10)], 62: [('0.85', 2), ('0.897', 5)]}
    cuts = [((k+Q(u))**2, k*(k-1)//2+j) for u, j in floors.get(k, [])]
    points.update(x for x, _ in cuts)
    for d, r in coeff.items():
        left = d*A/(1+r*(Q(A, k*k)-1))
        for p in range(root(left)+1, root(d*A)+1):
            X = A*r*p*p/(d*A+(r-1)*p*p)
            assert k*k < X <= A
            points.add(X)
    x0 = k*k
    for X in sorted(points):
        score = k*(k-1)//2
        for x, value in cuts:
            if x0 >= x:
                score = max(score, value)
        for d, r in coeff.items():
            q2 = d*A/(1+r*(A/X-1))
            p = isqrt((q2.numerator-1)//q2.denominator)
            assert p*p < q2 <= (p+1)**2
            assert p*p <= d*A/(1+r*(Q(A)/x0-1))
            score = max(score, basic(p, d))
        yield x0, X, X-2*(score+1)
        x0 = X


def lower(x):
    x = Q(x)
    return Q(root(x*10**24), 10**12)


def upper(x):
    return lower(x)+Q(1, 10**12)


def check_phases():
    slope = Q("30.1")
    limits = {3: Q(1), 4: Q(".874"), 5: Q(".75"), 6: Q(".5")}
    best = (Q(100),)
    count = 0
    for k in range(45, 450):
        for _, X, D in phase(k):
            count += 1
            Y = lower(X)
            # Lower bound each possible h at the right endpoint.
            H = {0: Q(3)}
            for d, e in limits.items():
                p = int(upper(d*X)-e)
                assert (p+e)**2 <= d*X < (p+1+e)**2
                h = lower(d) + 2*Y - 2*p/lower(d)
                H[d] = h
                h_upper = upper(d) + 2*upper(X) - 2*p/upper(d)
                assert 0 < h <= h_upper < 2*slope
            for d, h in H.items():
                margin = (Y-slope)*h - D - Q("15.1") + slope*lower(8)
                assert margin > Q(".066"), (k, X, d, margin)
                best = min(best, (margin, k, d))
    return count, best[1:]


def check_sevens():
    exceptions = []
    for P in range(120, 6500):
        A = (4*P+1)**2
        k0 = isqrt(A//7)//4
        p2 = isqrt(2*A//7)//4
        p3 = (isqrt(3*A//7)-1)//4
        small = max(k0*(k0-1)//2, basic(p2, 2), basic(p3, 3))+1
        large = (P*P-7*P+113)//14
        if small <= large:
            exceptions.append((P, k0, small, large))
    assert exceptions == [(166, 62, 1893, 1893)]
    return exceptions

def check_tilt():
    # Rows are h, s, bound on beta, bound on A_j*sqrt(j),
    # bound on A_i*A_j/(2 f_ij), and the latter for i,j != 1.
    for record in [('2.2', '0', '2.4', '1.6', '1.7', '1.7'),
                   ('2.65', '.72', '3.37', '2.5', '5.1', '5.1'),
                   ('3.45', '2.08', '5.53', '4.53', '16', '6'),
                   ('3.2', '1', '4.3', '4', '12', '12')]:
        h, s, B, L, Q0, Q1 = map(Q, record)
        def g(m):
            return h + s*(1 if m == 1 else -Q(49, 50)*(1-Q(2, m)))
        end = 7 if s == 1 else 5
        assert g(end) < lower(end)
        for m in range(1, end):
            assert m*g(m)-(m-Q(1,m))*lower(m) <= B
        # Compatible type II pairs for the retained products.
        # An ordered pair is specified by smaller endpoint squares.
        edges = set()
        for m in range(1, end):
            for n in range(1, end):
                for u in range(1, isqrt(m*n)+1):
                    if m*n % u:
                        continue
                    for v in range(u, m*n//u+1):
                        if m*n % v:
                            continue
                        a, b = Q(u*v, n), Q(u*n, v)
                        if (a%1 or (m*m/a)%1) and (b%1 or (n*n/b)%1):
                            if end == 5 or (lower(a)+lower(m*m/a) <= 2*g(m) and
                                    lower(b)+lower(n*n/b) <= 2*g(n)):
                                edges.add(((m, a), (n, b)))
        assert len(edges) == (8 if end == 5 else 14)
        def weight(e, f):
            if e == (3, Q(3,2)):
                return Q(1,2) if f[1] == Q(2,3) else Q(1)
            if f == (3, Q(3,2)):
                return Q(2) if e[1] == Q(2,3) else Q(1)
            return Q(1)
        for e, f in edges:
            assert e != f and weight(e,f)*weight(f,e) == 1
            d = sum(weight(e,v) for u,v in edges if u == e)
            m, a = e
            b = m*m/a
            assert m*m*((a%1)/a+(b%1)/b) >= 1+d
            beta = m*g(m)-m*(lower(a)+lower(b))/2
            beta += (1+d)*sum(upper(x) for x in (a,b) if x%1)/(2*m)
            assert beta < B, (h,s,e,beta)
        cap = {j:g(j)*(Q(isqrt(j)) if isqrt(j)**2==j else upper(j))-j
               for j in range(1, end)}
        for j, A in cap.items():
            assert A > 0 and A*(Q(isqrt(j)) if isqrt(j)**2==j else upper(j)) <= L
            for i in range(1, j):
                if isqrt(i*j)**2 == i*j:
                    continue
                assert cap[i]*A < 2*(lower(i*j)-isqrt(i*j))*(Q0 if i==1 else Q1)
    print("four weighted tests verified")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    check_tilt()
    print("seventh root", check_sevens())
    print("phase intervals and minimum (row, root)", check_phases())
