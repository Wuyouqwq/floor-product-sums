"""Rational certificate for the three sharp jump-count constants in Part XXI B."""

from fractions import Fraction as Q
from math import isqrt
from itertools import permutations

if not __debug__:
    raise SystemExit("Run without -O")

D = (2,3,5,6,7)
K = 10**22
def lo(x):
    return Q(isqrt(x.numerator*K*K//x.denominator),K)
def hi(x):
    return lo(x)+Q(1,K)
r = {d:Q(d-1,2*d) for d in D}
a = {d:(3-hi(d))/2 for d in D}
b = {d:(3-lo(d))/2 for d in D}

def fill(M,w,L):
    # Assume sum(L) <= M. Fix all violated lower bounds in each pass.
    I = set(range(len(w)))
    z = L[:]
    while I:
        t = M / sum(w[i] for i in I)
        J = {i for i in I if t*w[i] < L[i]}
        if not J:
            for i in I:
                z[i] = t*w[i]
            break
        M -= sum(L[i] for i in J)
        I -= J
    return z

def bound(word,w,p,q):
    x = [a[d]-p*r[d] for d in word]
    y = [b[d]-p*r[d] for d in word]
    M = y[-1]
    L = [Q(0)]+[max(Q(0),x[i]-y[i-1]) for i in range(1,len(x))]
    cap = Q(3,2)-lo(2)-p/4
    if sum(L)>M or (word.count(2)==2 and cap<0):
        return Q(0)
    z = fill(M,w,L)
    if word.count(2)==2 and z[0]>cap:
        z = [cap]+fill(M-cap,w[1:],L[1:])
    return sum(hi(2*q*u*v) for u,v in zip(w,z))

def check_winner(word,W,left,value):
    x,y = Q(left),Q(left)+Q(1,10**14)
    v = Q(value)
    w = [W[d] for d in word]
    A = [a[d] for d in word]
    B = [b[d] for d in word]
    R = [r[d] for d in word]
    low = [u-t for u,t in zip(A,[0]+B)]
    high = [u-t for u,t in zip(B,[0]+A)]
    slope = [u-t for u,t in zip([0]+R,R)]
    def deriv(t):
        dl = du = 0
        for u,f,g,s in zip(w,low,high,slope):
            num = [u*(z+2*s*t) for z in (f,g)]
            den = [lo(2*u*t*(f+s*t)),hi(2*u*t*(g+s*t))]
            assert den[0]>0
            vals = [i/j for i in num for j in den]
            dl += min(vals)
            du += max(vals)
        return dl,du
    assert deriv(x)[0]>0 and deriv(y)[1]<0
    L = [u+min(s*x,s*y) for u,s in zip(low,slope)]
    H = [u+max(s*x,s*y) for u,s in zip(high,slope)]
    assert min(L)>0 and all(w[0]*L[i]>w[i]*H[0] for i in range(1,len(w)))
    assert v < sum(lo(2*x*t*u) for t,u in zip(w,L))
    assert sum(hi(2*y*t*u) for t,u in zip(w,H)) < v+Q(1,10**12)
    assert all((b[d]-r[d]*x < (lo(Q(1,d)) if d in word else 0)) for d in D)

single = [u for n in range(1,6) for u in permutations(D,n)]
words = single+[(2,)+u for u in single if 2 in u]
assert len(words)==586
p0,q0 = Q(17,100),Q(159,50)
assert b[3]-r[3]*p0 < lo(Q(1,3)) and b[2]-r[2]*q0 < 0
assert all(b[d]<lo(Q(1,d)) for d in (5,6,7))
assert 1-lo(Q(1,2)) < 1-b[3]

cases = [
 ((1,1,2,3,3),(7,6,5,3,2),'0.38029306857801','1.256510638876','1.2561'),
 ((1,2,3,4,4),(6,5,3,2),'0.56436657652988','1.834288300622','1.81'),
 ((1,1,1,1,1),(3,2),'1.47792882615472','1.018837639054','.99')]
for weights,winner,left,value,cut in cases:
    W = {d:Q(t*t,d) for d,t in zip(D,weights)}
    assert 2*p0*b[2]*(sum(W.values())+W[2]+W[3]) < Q(cut)**2
    assert Q(cut)<Q(value)
    check_winner(winner,W,left,value)
    count = 0
    for word in words:
        if word==winner:
            continue
        w = [W[d] for d in word]
        stack = [(p0,q0)]
        while stack:
            p,q = stack.pop()
            if bound(word,w,p,q)<Q(cut):
                count += 1
            else:
                assert q-p>Q(1,10**7)
                mid = (p+q)/2
                stack.extend([(p,mid),(mid,q)])
    assert count == {5: 1573, 4: 1195, 2: 1078}[len(winner)]
    print(winner, count, left, value)
