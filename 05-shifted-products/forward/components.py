"""Rigorous enclosures for Parts XXIV and XXV. No external packages."""

from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations
from math import isqrt, gcd, comb, prod
from jump_mean import I, S, sqrt, angle

if not __debug__:
    raise SystemExit("Run without -O")

P = 10**72
base = {i: (isqrt(i*P*P)-P)//2 for i in range(1, 8)}
width = {i: isqrt(P*P//i) for i in base}
slope = {i: 420*(i-1)//i for i in base}  # 840 times the slope
D = (2, 3, 5, 6, 7)
mult = {2: 1, 3: 2, 5: 3, 6: 4, 7: 4}
PI = 16*angle(I(1)/5, -1)-4*angle(I(1)/239, -1)


def iv(a):
    if not a:
        return I(0)
    x = S*a.numerator
    return I(x//a.denominator, -((-x)//a.denominator))


@lru_cache(None)
def moments(a, b, lo, hi):
    """Integrate u^(2j)*sqrt(a+b*u^2) between sqrt(lo) and sqrt(hi)."""
    l, r = sqrt(iv(lo)), sqrt(iv(hi))
    y, z = sqrt(iv(a+b*lo)), sqrt(iv(a+b*hi))
    if b == 0:
        return tuple(y*(r*iv(hi**j) - l*iv(lo**j))/(2*j+1) for j in range(5))
    assert a+b*lo > 0 and a+b*hi > 0
    sign = 1 if b > 0 else -1
    h = sqrt(iv(abs(b)))
    v = h*(r-l)/(z+y)
    scale = 2
    while 2*v.hi >= S:
        v = v/(1+sqrt(1-sign*v*v))
        scale *= 2
    value = scale*angle(v, sign)/h
    out = [(r*z-l*y+iv(a)*value)/2]
    for j in range(1, 5):
        end = r*iv(hi**(j-1))*z*z*z-l*iv(lo**(j-1))*y*y*y
        out.append((end-(2*j-1)*iv(a)*out[-1])/((2*j+2)*iv(b)))
    return tuple(out)


def line_power(a, b, n):
    return [comb(n, i)*a**(n-i)*b**i for i in range(n+1)]


def edge(f, g, h, a, b, lo, hi):
    # The v-primitive of (f + g*u^2 + h*v^2)^4 at v=sqrt(a+b*u^2).
    c = [Q(0)]*5
    for j in range(5):
        factor = Q(comb(4, j)*h**j, 2*j+1)
        for m, x in enumerate(line_power(f, g, 4-j)):
            for n, y in enumerate(line_power(a, b, j)):
                c[m+n] += factor*x*y
    return sum(iv(x)*y for x, y in zip(c, moments(a, b, lo, hi)))


def integrate(poly, coeff):
    # Counterclockwise polygon in P*u^2, P*v^2.
    f, g, h = coeff
    total = I(0)
    for (x, y), (xx, yy) in zip(poly, poly[1:]+poly[:1]):
        if x == xx or y == yy == 0:
            continue
        b = (yy-y)/(xx-x)
        a = (y-b*x)/P
        lo, hi = sorted((x/P, xx/P))
        term = edge(Q(f, P), g, h, a, b, lo, hi)
        total += term if xx < x else -term
    return total


def clip(poly, f, g, h):
    if not g and not h:
        return poly if f >= 0 else []
    vals = [f+g*x+h*y for x, y in poly]
    if min(vals) >= 0:
        return poly
    if max(vals) <= 0:
        return []
    new = []
    for i, w in enumerate(vals):
        z = vals[i-1]
        if z*w < 0:
            new.append(tuple((z*v-w*u)/(z-w)
                             for u, v in zip(poly[i-1], poly[i])))
        if w >= 0:
            new.append(poly[i])
    return new


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


@lru_cache(None)
def cross(a, b, c):
    def minor(i, j, k):
        return (a[i]*(b[j]*c[k]-b[k]*c[j]) +
                a[j]*(b[k]*c[i]-b[i]*c[k]) +
                a[k]*(b[i]*c[j]-b[j]*c[i]))
    return (minor(1, 2, 3), -minor(0, 2, 3),
            minor(0, 1, 3), -minor(0, 1, 2))


def combine(c, vectors):
    return tuple(dot(c, v) for v in zip(*vectors))


def volume(free, tests, w1, w2):
    # Each row means a.x + t(1,s,t) >= 0, with four unknown intercepts x.
    start = [(Q(0), Q(0)), (Q(w1), Q(0)),
             (Q(w1), Q(w2)), (Q(0), Q(w2))]
    rows = []
    for r in tests:
        if any(r[:4]):
            rows.append(r)
        else:
            start = clip(start, *r[4:])
            if not start:
                return I(0)
    total = I(0)
    direction = (1, 37, 37**2, 37**3)
    for idx in combinations(range(len(rows)), 4):
        mat = tuple(rows[j][:4] for j in idx)
        rhs = tuple(rows[j][4:] for j in idx)
        det = dot(mat[0], cross(*mat[1:]))
        if not det:
            continue
        # Columns of |det| times the inverse. Inward edge directions.
        cols = [tuple(x*(-1)**i*(1 if det > 0 else -1)
                      for x in cross(*(mat[:i]+mat[i+1:]))) for i in range(4)]
        det = abs(det)
        poly = start
        for j, row in enumerate(rows):
            if j in idx:
                continue
            k = [dot(row, v) for v in cols]
            f = [det*a-b for a, b in zip(row[4:], combine(k, rhs))]
            if any(f):
                poly = clip(poly, *f)
                if not poly:
                    break
            elif any(k):
                # Lexicographically infinitesimal relaxation of all facets.
                first = min([(j, det)]+[(i, -x) for i, x in zip(idx, k) if x])
                if first[1] < 0:
                    break
        else:
            c = [dot(direction, v) for v in cols]
            assert all(c)
            total += integrate(poly, combine(c, rhs))/iv(24*det*prod(c))
    return total*iv(Q(P**4, prod(width[i] for i in free)))


def probability(d, e, adjacent=False, end=False):
    # With e=4 the two fixed lines are 4 and 1. "end" imposes 4 -> 1.
    special = e == 4
    labels = tuple(base) if special else (1, *D)
    free = tuple(i for i in labels if i not in ((d, 4, 1) if special else (d, e)))
    const = lambda c: (0, 0, 0, 0, c, 0, 0)
    y = {i: tuple(int(i == k) for k in free)+(0, 0, 0) for i in free}
    y[d] = (0, 0, 0, 0, base[d], 1, 0)
    if special:
        y[4] = const(5*P//6)
        y[1] = const(isqrt(80*P*P)-8*P)
    else:
        y[e] = (0, 0, 0, 0, base[e], 0, 1)
    tests = []

    def add(row):
        g = gcd(*row)
        tests.append(tuple(i//g for i in row) if g else row)

    def ge(a, b):
        add(combine((1, -1), (a, b)))

    def above(i, a, b):
        assert a > b
        add(combine((slope[a]-slope[b], slope[b]-slope[i], slope[i]-slope[a]),
                    (y[i], y[a], y[b])))

    for i in free:
        ge(y[i], const(base[i]))
        ge(const(base[i]+width[i]), y[i])
    ge(y[e], y[d])
    high = [i for i in labels if i > d]
    low = [i for i in labels if i < e]
    if end:
        assert special
        for i in low:
            if i > 1:
                above(i, e, 1)
        low = [1]
    for i in high+low:
        above(i, d, e)
    for i in labels:
        if e < i < d:
            if adjacent:
                above(i, d, e)
            else:
                ge(y[i], y[d])
                for j in high:
                    above(i, j, d)
                for j in low:
                    above(i, e, j)
    return volume(free, tests, width[d], P if special else width[e])


def bounds(t, digits=16):
    a = t.lo*10**digits//S
    b = -((-t.hi*10**digits)//S)
    return a, b


def verify():
    all_pairs = separate = three = I(0)
    slack = I(-S//10**28, S//10**28)
    for d in D:
        for e in D:
            if d <= e:
                continue
            pair = probability(d, e)
            adj = probability(d, e, adjacent=True)
            weight = (3 if d % 2 == e % 2 == 0 else 2)*mult[e]*sqrt(2)/(PI*PI)
            print(d, e, bounds(pair*weight+slack), bounds((pair-adj)*weight+slack), flush=True)
            all_pairs += pair*weight
            separate += (pair-adj)*weight
    for d in (6, 7):
        integral = sum((-1)**(i+j)*probability(d, 4, i, j)
                       for i in (0, 1) for j in (0, 1))
        print(d, 4, bounds(integral+slack, 20), flush=True)
        three += 4*sqrt(sqrt(8))*integral/(PI*PI)
    for name, t in [('all', all_pairs), ('two', separate),
                     ('sum', all_pairs+separate), ('second target', three)]:
        # Global bound for changing the original endpoints by at most 2/P.
        lower = {'all': 762451383437272975, 'two': 5628742576684535,
                 'sum': 768080126013957510, 'second target': 176246919965992}
        a, b = bounds(t+slack, 20)
        assert (a, b) == (lower[name], lower[name]+1)
        print(name, (a, b), '/ 10^20')


if __name__ == "__main__":
    verify()
