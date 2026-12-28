"""Rigorous enclosures for the two limits in length-limits.md. Standard library."""

from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

D = (1, 2, 3, 5, 6, 7)
MULT = {2: 1, 3: 1, 5: 2, 6: 3, 7: 3}
SCALE = 1 << 100


def root(x, upper):
    """A dyadic bound in the indicated direction, including at a square."""
    q = x*SCALE*SCALE
    t = isqrt(q.numerator//q.denominator)
    return F(t+int(upper and t*t < q), SCALE)


ROOTS = {d: (root(F(d), False), root(F(d), True)) for d in D}


def primitive(poly, v, upper):
    """Integral from 0 to sqrt(v) of poly(t*t), with outward rounding."""
    z = sum(b*v**i/(2*i+1) for i, b in enumerate(poly))
    return z*root(v, upper if z >= 0 else not upper)


@lru_cache(maxsize=None)
def bound(d, s, length, upper):
    """Enclose J_d(s*sqrt(d)) for length, J_d(s) for a fixed main count."""
    lam = s*ROOTS[d][upper] if length else s
    end = 1/ROOTS[d][not upper]
    factors = []
    for e in D:
        if e == d:
            continue
        slope = F(e-d, 2*e*d)
        arg = s*ROOTS[d][upper == (slope > 0)] if length else s
        v = (ROOTS[e][upper]-ROOTS[d][not upper])/2+slope*arg
        w = ROOTS[e][not upper]
        # min(1,max(0,1+w*(v-t*t))) increases in v and decreases in w.
        factors.append((v,w))
        end = min(end, v+1/w)
    if end <= 0:
        return F(0)
    cuts = sorted({F(0), end, *(v for v,w in factors if 0 < v < end)})
    total = F(0)
    for lo,hi in zip(cuts,cuts[1:]):
        poly = [F(1)]
        for v,w in factors:
            if v < hi:
                poly = [(1+w*v)*x-w*y for x,y in zip(poly+[0],[0]+poly)]
        total += primitive(poly, hi, upper)-primitive(poly, lo, not upper)
    result = max(0,total)*root(2*d*lam, upper)
    rounded = -((-result*SCALE)//1) if upper else (result*SCALE)//1
    return F(rounded, SCALE)


def peak(rows, length, tolerance=F(1,10**13)):
    """Interval [a,a+h] uses log concavity from a-h to a, then convexity."""
    # At 0<s<=2^-40, all ten contributions together are <=10 sqrt(14s).
    best = F(0)
    high = F(0)
    pos = None
    work = []
    for k in range(-40,2):
        a = F(2)**k
        work.extend(((a,a/2),(3*a/2,a/2)))
    while work:
        a,h = work.pop()
        lower = sum(m*bound(d,a,length,False) for d,m in rows.items())
        if lower > best:
            best, pos = lower,a
        left = right = F(0)
        for d,m in rows.items():
            x = bound(d,a,length,True)
            if not x:
                continue
            y = bound(d,a-h,length,False)
            if y <= 0:
                raise ArithmeticError("Increase precision at the edge of the support")
            left += m*x
            right += m*x*x/y
        cap = max(left,right)
        if cap <= best+tolerance:
            high = max(high,cap)
        else:
            work.extend(((a,h/2),(a+h/2,h/2)))
    if best <= 40*F(1,2**20):
        raise ArithmeticError("The initial interval was not excluded")
    return best, high, pos


def bracket(x, lower, upper):
    a,b = x
    if not F(lower) < a <= b < F(upper):
        raise ArithmeticError((float(a),float(b)))


def main():
    low,high,s = peak(MULT,True)
    bracket((low,high),"0.7000077770898","0.7000077770900")
    print("Length:",float(low),float(high),"sample at",float(s))
    lower = upper = F(0)
    for d,m in MULT.items():
        lo,hi,t = peak({d:1},False)
        lower += m*lo
        upper += m*hi
        print(d,float(lo),float(hi),"sample at",float(t))
    bracket((lower,upper),"0.793835241052","0.793835241054")
    print("Multiplicity:",float(lower),float(upper))


if __name__ == "__main__":
    main()
