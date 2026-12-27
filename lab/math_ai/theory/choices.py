"""List all exact optimizers with at most two distinct positive values and compute R_r(M), the minimum number of exceptions under a bound r=1,2,3,4 on the number of distinct positive values.

From lab run python -B -X utf8 -m math_ai.theory.prices 39 514 842 --choices
Exceptional entries are the positive entries left after removing all copies of one most frequent positive value.
"""
from math import isqrt

if __package__:
    from .prices import H, grid, price, query, representative, score_of, simple_witness
    from .exceptions import exceptions, fewest_exceptions, _roots
else:
    from prices import H, grid, price, query, representative, score_of, simple_witness
    from exceptions import exceptions, fewest_exceptions, _roots


def _tail(d, p, a, v):
    n, r = divmod(p-v*a, d)
    if r or n < 0 or v <= 0:
        raise ArithmeticError("The remaining entries are inconsistent with the given minimum sum")
    return ([(d,d,n)] if n else []) + [(a,d,v)]


def _pairs(m, info):
    _, end, cost, reps = info
    unit = grid(cost)
    if not unit:
        g = representative(reps)
        if m == end and len(g) <= 2:
            yield g
        return
    d, p = unit
    j = p%d
    h = H(d,p)-m
    if not j and not h:
        yield [(d,d,p//d)]
    if d == 1:
        # Count 1 and b first, then 2 and b. Taking b ≥ 3 avoids counting (1,2) twice.
        if h <= 0:
            return
        L = 2*h-p
        if L <= 0:
            yield _tail(1,p,2,h)
        for b in range(3,2+isqrt(2*h)):
            v, r = divmod(h,b*(b-1)//2)
            if not r:
                yield _tail(1,p,b,v)
            if L > 0:
                v, r = divmod(L,b*(b-2))
                if not r:
                    yield _tail(4,2*p,2*b,v)
        if L >= -1:
            # 2v copies of a+1/2. Both a=0 and a=1 are possible. Include L=0 and -1.
            for v in range(1,2+isqrt(1+L)):
                z, r = divmod(L-v*(v-2),2*v)
                if not r:
                    for a in _roots(1,z):
                        yield _tail(4,2*p,2*a+1,2*v)
        return
    if d == 2 and p >= 20 and p%4 == 0 and m == H(2,p-1)+3:
        for a in (3,5):
            yield _tail(8,2*p,a,8)
    if not j and h > 0 and h%d == 0:
        t = h//d
        for b in range(2,2+isqrt(2*t)):
            v, r = divmod(t,b*(b-1)//2)
            if not r:
                yield _tail(d,p,b*d,v)
    w = 2*d*h-j*(d-j)
    for v in range(1,2+d*d//4+isqrt(max(0,w))):
        if w%v:
            continue
        for r in range(1,d):
            if v*r%d != j:
                continue
            for a in _roots(d,w//v-(v-1)*(r*r%d)):
                if a%d == r and v*a <= p:
                    yield _tail(d,p,a,v)


def _check(m, info, g):
    if (score_of(g) != m or price([((a,d),v) for a,d,v in g]) != info[2]
            or any(v <= 0 for a,d,v in g)):
        raise ArithmeticError(("Exact optimizer failed verification",m,g))
    return g


def two_solutions(m, result=None):
    """List exact optimizers with at most two distinct positive values in order of increasing exception count."""
    info = result or query(m)
    return sorted((_check(m,info,g) for g in _pairs(m,info)), key=exceptions)


def _two_tails(p,d,h,e):
    """Use main numerator d and two exceptions of multiplicities v and u. Fix both residues and solve the quadratic."""
    j = p%d
    t = 2*d*h-j*(d-j)
    if 4*t+e*d*d < 0:
        return
    for u in range(1,e//2+1):
        v = e-u
        for r in range(d):
            for s in range(d):
                if (v*r+u*s)%d != j:
                    continue
                c = t-v*(v-1)*(r*r%d)-u*(u-1)*(s*s%d)-2*v*u*(r*s%d)
                if 4*c+e*d*d < 0:
                    continue
                top = (d+isqrt((4*c+e*d*d)//v))//2
                for a in range(r or 2*d,top+1,d):
                    q, rem = divmod(c-v*a*(a-d),u)
                    if rem or 4*q < -d*d:
                        continue
                    for b in _roots(d,q):
                        if b == 0 or b == d or a == b or b%d != s:
                            continue
                        n = (p-v*a-u*b)//d
                        if n >= v:
                            return [(d,d,n),(a,d,v),(b,d,u)]


def _all_modes(m,d,p,e):
    """For small g(M) or many exceptions, fix the two exceptional multiplicities, then recover the modal multiplicity from the sum."""
    if d == 1:
        d,p = 4,2*p
    delta = p*p-2*d*m
    for u in range(1,e//2+1):
        v = e-u
        # The number n+e of positive entries is at least p²/delta.
        nmin = max(v,(p*p+delta-1)//delta-e)
        for a in range(1,isqrt(delta//nmin)+1):
            if nmin*(a*a+(nmin-1)*(a*a%d)) > delta:
                continue
            for b in range(1,isqrt(delta//v)+1):
                if a == b:
                    continue
                left = p-v*b
                for c in range(1,min(isqrt(delta//u),(left-a*nmin)//u)+1):
                    if c == a or c == b or (left-u*c)%a:
                        continue
                    g = [(a,d,(left-u*c)//a),(b,d,v),(c,d,u)]
                    if score_of(g) == m:
                        return g


def _three(m, info, simple, sparse, pairs):
    if not simple or len(simple) > 3:
        return None
    if len(sparse) <= 3:
        return sparse
    # Only zero-offset lattices remain. On the other plateaus a representative attains both minima.
    d,p = grid(info[2])
    h = H(d,p)-m
    best = pairs[0] if pairs else simple
    delta = p*p-2*d*m
    for e in range(exceptions(sparse)+1,exceptions(best)):
        # Delta < 3T-9e/4 and 4e Delta < T² exclude all other modes.
        if m > 381 and (4*delta+9*e*d)**2 < 144*d*p*p and 4*e*delta < p*p:
            g = _two_tails(p,d,h,e)
            if not g and d in (1,2):
                g = _two_tails(2*p,4*d,H(4*d,2*p)-m,e)
        else:
            g = _all_modes(m,d,p,e)
        if g:
            return _check(m,info,g)
    return best


def choices(m, result=None):
    """Return all exact optimizers with at most two distinct positive values and witnesses for R₁ through R₄ (None if infeasible)."""
    info = result or query(m)
    pairs = two_solutions(m,info)
    one = pairs[0] if pairs and len(pairs[0]) == 1 else None
    two = pairs[0] if pairs else None
    sparse = fewest_exceptions(m,info)
    simple = two or simple_witness(m,info)
    three = _three(m, info, simple, sparse, pairs)
    return pairs, [one,two,three,sparse]
