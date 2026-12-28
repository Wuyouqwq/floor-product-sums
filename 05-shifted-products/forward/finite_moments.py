"""Rational moment checks for the finite rows. Run python finite_moments.py."""
from fractions import Fraction as F
from math import ceil, floor, isqrt

# Endpoint numerators in millionths. The high endpoint is inclusive.
low_groups = ((13, 161002), (16, 153286), (18, 129189), (20, 123821),
              (23, 102230), (28, 93217), (30, 80536))
splits = {13: (170000, 180000, 190000, 195000), 14: (166000, 180000),
          15: (180000,), 18: (150000,), 19: (150000,), 23: (150000,),
          24: (150000,), 25: (150000,), 30: (100000,), 31: (100000,),
          32: (100000,)}
boundary = ((35, 72127, 80537), (47, 54948, 58654), (59, 43841, 45449))
PICKS = ((6, 4, 1), (11, 7, 2), (16, 11, 1), (33, 23, 1))
CUTS = (0, 1, 2, 4, 8, 12, 16, 20, 24, 32, 48, 64)  # units of 1/320
D = 10**7

def root(x):
    return F(isqrt(floor(x*D**2)),D)

def clip(x,l,r):
    return max(l,min(x,r))

def check(k, lo, hi, early=False):
    scale = 320 if early else 10**6
    t, c = F(lo, scale), F(hi, scale)
    r0,r = root((2-t)/(1-t)),root((2-c)/(1-c))+F(1,D)
    u = (3-2*t)/(4-2*t)
    slopes = (0,1,F(9,5))
    bounds = {s:1000 for s in slopes}
    records = 0
    hmax = floor(u*(k+1))
    b1 = 8*r+3/r if k==13 else k+2*r-2
    tests = [(1, b1), (3 if k == 13 else 2, k+1)]
    if early:
        price = F(829, 1000) if lo == hi == 64 else min(
            n*r + l/r - j for j, n, l in PICKS
        )
        tests = [(1, k+price)]
    for j,T in tests:
        for n in range(1+k//2):
            m,V = k-n,T-n
            target = m*(m-1)+2*j+2*n
            for h in range(1,floor(u*V)+1):
                if V**2/(1+t+(1-t)/h)+t*h*(h-1) < target:
                    continue
                top = (u*V-h)/(2*u-1)
                base = 3*h+t*(V**2-h*h)-V**2+target
                def N(q,B=top):
                    a = F(9,10)
                    vals = []
                    for s in (0,1):
                        C = 1+t-2*t*a*s
                        L = (q-2*t*V+F(5,2)*(1-t)-2*t*a*h
                             +s*(t-3-F(25,16)*(1-t)+2*t*a*V))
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
    margin = 1000
    for i in range(1,hmax):
        for j in range(1,hmax-i+1):
            I,J,m = i*(i-1),j*(j-1),min(i,j)
            for l in (2,3,4):
                if l==4 and i+2*j+min(i,2*j)>=k+1:
                    continue
                L = (l-t)/(2-t)
                U = min((l+1-c)/(2-c),(2-c)/(1-c))
                v = clip(F(i,j),L,U)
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
                margin = min(margin,bounds[slopes[l-2]]-G)
    assert margin>0
    return records, margin

def late_rows():
    for k in range(13, 35):
        low = next(a for first, a in reversed(low_groups) if k >= first)
        ends = (low, *splits.get(k, ()), 200000)
        for lo, hi in zip(ends, ends[1:]):
            yield k, lo, hi
    yield from boundary


def early_rows():
    for k in range(17, 30):
        for lo, hi in zip(CUTS, CUTS[1:]):
            yield k, lo, hi
        yield k, 64, 64


def check_short_table():
    """Reproduce the ten extra options, with exact exclusion at k=13."""
    options = []
    for k in range(13, 35):
        a = next(v for first, v in reversed(low_groups) if k >= first)
        x, y = 2000000 - a, 1000000 - a
        for n in range(1, k+1):
            for l in range(2*n):
                g = n*(n+l-1) - k*(k-1)//2
                if g < 1 or (n*x+l*y)**2 >= (k+1)**2*x*y:
                    continue
                if (g == 1 and 2*(n-2) > l
                        and ((n-2)*x+l*y)**2 >= (k-2)**2*x*y):
                    continue
                if (k, n, l) == (13, 9, 1):
                    continue  # 9r + 1/r = 14 at the true endpoint
                options.append((k, n, l, g))
    assert options == [(13,8,3,2), (16,11,1,1), (18,11,4,1), (18,12,2,3),
                       (20,12,5,2), (23,15,3,2), (23,16,1,3), (28,19,2,2),
                       (30,19,5,2), (30,20,3,5)]
    return options


def totals(rows, early):
    retained = 0
    gaps = []
    for k, lo, hi in rows:
        count, margin = check(k, lo, hi, early)
        retained += count
        gaps.append((margin, k, lo, hi))
    gap, k, lo, hi = min(gaps)
    stats = len(gaps), retained, floor(1000*gap)
    print("intervals, retained, floor(1000*margin)", stats, "at", k, lo, hi)
    return stats


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable proof checks.")
    print("Additional options", check_short_table())
    assert totals(late_rows(), False) == (40, 1031, 139)
    for k, n, l in PICKS:
        assert n*(n+l-1) > k*(k-1)//2 and 2*n > l
    assert totals(early_rows(), True) == (156, 154, 384)
