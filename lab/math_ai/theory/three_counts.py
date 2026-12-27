"""Compute K₃(M), the number of exact optimizers with at most three distinct positive values. Use prices.py --three.

For a fixed denominator and main numerator, count multiplicities of at most two other values without enumerating all solutions.
On zero-offset lattices the computational cost grows with the deficit h=H(d,p)−M.
"""
from array import array
from math import gcd, isqrt

if __package__:
    from .prices import H, grid, query, representative
    from .counts import count
    from .exceptions import _roots
else:
    from prices import H, grid, query, representative
    from counts import count
    from exceptions import _roots


def _coins(t, k=None, *, twos=False):
    """Represent t with at most two distinct weights. When filling to k with ones, leave room for at least one 1."""
    if t <= 0:
        return int(t == 0)
    weights = []
    for c in range(3 if twos else 2, 2+isqrt(2*t)):
        w = c*(c-2) if twos else c*(c-1)//2
        if w > t:
            break
        weights.append((c,w))
    n = 0
    for i,(b,x) in enumerate(weights):
        if t%x == 0 and (k is None or b*(t//x) < k):
            n += 1
        for c,y in weights[i+1:]:
            if x+y > t:
                break
            # xu+yv=t with u,v>0. If b>=3 there is automatically room for a 1.
            lo = max(1, (2*t-k)//(c*(c-2))+1) if b == 2 and k is not None else 1
            hi = (t-x)//y
            g = gcd(x,y)
            if lo > hi or t%g:
                continue
            step = x//g
            v = lo+(t//g*pow(y//g,-1,step)-lo)%step
            if v <= hi:
                n += 1+(hi-v)//step
    return n


def _divisor_table(maximum):
    """Store small prime factors. Use trial division beyond the table to avoid huge arrays for large inputs."""
    limit = min(maximum, 8_000_000)
    factors = array("H",[0])*(limit+1)
    for p in range(2,isqrt(limit)+1):
        if not factors[p]:
            for i in range(p*p,limit+1,p):
                if not factors[i]:
                    factors[i] = p

    def divisors(n):
        if n > limit:
            return [k for a in range(1,isqrt(n)+1) if n%a == 0
                    for k in ((a,n//a) if a*a < n else (a,))]
        values = [1]
        while n > 1:
            p = factors[n] or n
            size = len(values)
            while n%p == 0:
                n //= p
                values.extend(a*p for a in values[-size:])
        return values
    return divisors


def _residual(d,j,w):
    """At least one numerator b satisfies d ∤ b². For d=4 this means at least one entry is an odd integer divided by 2."""
    a = 1+d*d//4
    cap = max(0, w+a*a//4)
    divisors = _divisor_table(abs(w)+a*a)
    residues = [[tuple(s for s in range(1,d) if s*s%d and u*s%d == r)
                 for r in range(d)] for u in range(d)]
    n = 0
    for v in range(1,a+isqrt(cap)+1):
        delta = d*d+4*(cap//v-v+1)
        if delta < 0:
            continue
        for b in range(1,(d+isqrt(delta))//2+1):
            q = b*b%d
            if not q:
                continue
            z = w-v*(b*(b-d)+(v-1)*q)
            r = (j-b*v)%d
            # Add no more numerators or just one distinct multiple d*c of d.
            if r == 0 and z >= 0 and z%(2*d*d) == 0:
                t = z//(2*d*d)
                if t == 0:
                    n += 1
                else:
                    n += sum(isqrt(8*x+1)**2 == 8*x+1 for x in divisors(t))
            # Denominator 2 also admits c=4l+2. Here z=4u(4l²+v-1) with v positive and even.
            if d == 4 and not v%2 and z > 0 and not z%4:
                for u in divisors(z//4):
                    y = z//(4*u)-v+1
                    if 2*u%4 == r and y >= 0 and y%4 == 0 and isqrt(y)**2 == y:
                        n += 1
            # The other numerator c has nonzero square residue. Fix the larger multiplicity v first, taking b<c to break ties.
            if z < -(a*a//4):
                continue
            for u in divisors(abs(z)) if z else range(1,v+1):
                if u > v:
                    continue
                for s in residues[u%d][r]:
                    y = z//u-(u-1)*(s*s%d)-2*v*(b*s%d)
                    for c in _roots(d,y):
                        if c%d == s and c != b and (u < v or b < c):
                            n += 1
    return n


def three_count(m, result=None):
    """Return K₃(m). If supplied, result must be the output of prices.query(m) for the same m."""
    info = result or query(m)
    _, end, cost, reps = info
    unit = grid(cost)
    if not unit:
        return count(m,info) if m == end and len(representative(reps)) <= 3 else 0
    d,p = unit
    j,h = p%d,H(d,p)-m
    if d == 1:
        if p < 12:
            return count(m,info)
        loss = 2*h-p
        return (_coins(h,p)+_coins(loss,twos=True)
                +(_residual(4,2*p%4,4*loss) if loss >= -1 else 0))
    n = _coins(h//d) if not j and h%d == 0 else 0
    n += _residual(d,j,2*d*h-j*(d-j))
    # One solution at M=8 needs no copies of numerator 6. Off-lattice solutions occur at M=17,31 and the critical points of the √2 lattice.
    n += (m == 8)+2*(m == 17)+(m == 31)
    if d == 2 and p >= 20 and p%4 == 0 and m == H(2,p-1)+3:
        n += 2
    return n


def _growth_class(unit, m):
    """Classify targets by lattice parameters and the residue of h. Codes 0,1,2,3 denote A, B, C and other, respectively."""
    if unit is None:
        return 3
    d, p = unit
    h = H(d, p) - m
    if h < 0:
        return 3
    j, s = p % d, h % d
    if not j and not s:
        return 0
    if d != 6:
        return 1 if j else 2
    if j in (1, 5) or (j in (2, 4) and not s % 2) or (j in (0, 3) and s in (0, 2, 3, 5)):
        return 1
    return 2


def sampler_histograms(limits=(1000, 10000, 100000, 1000000), *, by_class=False):
    """Each row gives K₃, the target count, the number of targets with K₂>0 and the sum of K₂.

    With by_class=True also give the counts of targets in classes A, B, C and other.
    Count only positive integer targets. Multiplying the target count in a row by K₃ gives its number of solutions satisfying the bound on distinct values.
    """
    from collections import defaultdict
    from functools import lru_cache
    from math_ai.frontier.compare_unrestricted import records
    from math_ai.theory.choices import two_solutions
    from math_ai.theory.prices import FAMILIES

    limits = frozenset(limits)
    if not limits or any(type(x) is not int or x<1 for x in limits):
        raise ValueError("Specify a nonempty set of positive integer upper bounds")
    last = max(limits)

    @lru_cache(None)
    def standard(h):
        pairs = 1+sum(h%(b*(b-1)//2)==0 for b in range(3,2+isqrt(2*h)))
        return pairs, _coins(h)

    @lru_cache(None)
    def adjust(L):
        if L < -1:
            return 0, 0
        # L=2h−p. Exclude remainders already summing to p, with no room for a 1. Then include solutions filled with twos and those containing nonintegral half-integers.
        skip, more = int(L>=0), -int(L>0)
        for b in range(3, 2+isqrt(max(0,L)+1)):
            cost = b*(b-2)
            if cost > L:
                break
            skip += L//cost
            more += int(L%cost==0)
        for v in range(1, 2+isqrt(1+L)):
            t, r = divmod(L-v*(v-2), 2*v)
            if not r:
                more += len(tuple(_roots(1,t)))
        return more, _coins(L,twos=True)+_residual(4,2*L%4,4*L)-skip

    # On lattices with nonintegral g(M), the slack theorem allows reuse of counts for a fixed (d,j,h). Count critical points of the √2 lattice separately.
    out, cache = {}, {}
    hist = defaultdict(lambda: [0] * (7 if by_class else 3))
    lo = 1
    for _,_,i,n,end in records(last):
        f = FAMILIES[i]
        info = (lo, end, f.cost(n), [(f,n)])
        unit = grid(info[2])
        for m in range(lo, min(end,last)+1):
            if m <= 381 or not unit:
                result = query(m) if m <= 381 else info
                u, v = len(two_solutions(m,result)), three_count(m,result)
            else:
                d,p = unit
                h = H(d,p)-m
                if d == 1:
                    x,y = standard(h)
                    a,b = adjust(max(-2,2*h-p))
                    u,v = x+a, y+b
                else:
                    extra = d==2 and p%4==0 and m==H(2,p-1)+3
                    key = (d,p%d,h,extra)
                    if key not in cache:
                        cache[key] = (len(two_solutions(m,info)), three_count(m,info))
                    u,v = cache[key]
            if not (0 <= u <= v):
                raise ArithmeticError((m,u,v))
            row=hist[v]
            row[0]+=1
            row[1]+=int(u>0)
            row[2]+=u
            if by_class:
                actual = grid(result[2]) if m <= 381 else unit
                row[3 + _growth_class(actual, m)] += 1
            if m in limits:
                out[m]=[[k,*hist[k]] for k in sorted(hist)]
                if m==last:
                    return out
        lo=end+1
    raise ArithmeticError('Some targets were not covered')
