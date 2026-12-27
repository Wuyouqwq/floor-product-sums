"""Minimize the number of exceptions among exact optimizers, counting positive entries left after removing every copy of a mode.

Break ties by minimizing the number of distinct positive values. At most four such values suffice.
No enumeration of all exact optimizers is needed. Testing two- and three-term constructions can still be slow for a large lattice deficit h.
"""
from collections import Counter
from math import isqrt

if __package__:
    from .prices import H, grid, price, query, representative, score_of
else:
    from prices import H, grid, price, query, representative, score_of


def exceptions(groups):
    """Subtract the maximum multiplicity from the positive entry count. Equal values are grouped. Ignore zeros and zero multiplicities."""
    numbers = [n for a, _, n in groups if a and n]
    return sum(numbers)-max(numbers, default=0)


def _pack(p, d, tail):
    """Append copies of d/√d to bring the sum to p/√d."""
    n, r = divmod(p-sum(tail), d)
    if r or n < 0:
        return None
    cnt = Counter(tail)
    cnt[d] += n
    return [(a,d,k) for a,k in sorted(cnt.items()) if a and k]


def _roots(d, z):
    """Find a nonnegative integer root of b(b-d)=z."""
    disc = d*d+4*z
    if disc >= 0:
        s = isqrt(disc)
        if s*s == disc and (s-d)%2 == 0:
            if 0 < s <= d:
                yield (d-s)//2
            yield (d+s)//2


# Order by exception count, then by the number of distinct exceptional values. Four exceptions need at most three values.
PATTERNS = ((1,), (2,), (1,1), (3,), (2,1), (1,1,1),
            (4,), (3,1), (2,2), (2,1,1))


def _grid(p, d, h, weights):
    """Fill in exceptional numerators by multiplicity. A quadratic determines the last value."""
    j = p % d
    w = 2*d*h-j*(d-j)

    def fill(tail, i, cost):
        v = weights[i]
        if i == len(weights)-1:
            r = (j-sum(tail)) % d
            for z in ([r] if v == 1 else range(d)):
                if v*z % d != r:
                    continue
                t = cost-v*(v-1)*(z*z % d)-2*v*sum(x*z % d for x in tail)
                if t % v:
                    continue
                for a in _roots(d, t//v):
                    if a and a % d == z:
                        if g := _pack(p, d, tail+[a]*v):
                            return g
            return None
        # Each remaining quadratic term is at least -d²/4 and product residues are nonnegative.
        # Impose increasing numerator order only within groups of equal multiplicity.
        rem = sum(weights[i:])
        same = sum(x for x in weights[i:] if x == v)
        q = (rem*d*d+4*cost)//same
        if q < 0:
            return None
        low = tail[-1] if i and weights[i-1] == v else 1
        for a in range((d+isqrt(q))//2, low-1, -1):
            t = cost-v*(a*(a-d)+(v-1)*(a*a%d)+2*sum(x*a % d for x in tail))
            if g := fill(tail+[a]*v, i+1, t):
                return g
        return None

    return fill([], 0, w)


def _construct(m, info):
    _, end, cost, reps = info
    unit = grid(cost)
    if not unit:
        return representative(reps) if m == end else None
    d, p = unit
    h = H(d, p)-m
    if h == -2:
        return representative(reps)
    if not h and p%d == 0:
        return _pack(p, d, [])
    if d == 1 and 2*h == p:
        return _pack(2*p, 4, [])
    for weights in PATTERNS:
        if g := _grid(p, d, h, weights):
            return g
        # For main term 2, solve the same equation on the half-integer lattice with denominator √4.
        if d == 1 and 2*h-p >= -sum(weights):
            if g := _grid(2*p, 4, h-p//2, weights):
                return g
    raise ArithmeticError(("No four-term construction found",m,d,p,h))


def fewest_exceptions(m, result=None):
    """Return [(numerator, radicand, multiplicity), ...] or None if no exact optimizer exists."""
    info = result or query(m)
    g = _construct(m, info)
    if g and (len(g) > 4 or score_of(g) != m or price([((j,d),n) for j,d,n in g]) != info[2]):
        raise ArithmeticError(("Exact optimizer with the fewest exceptions failed verification",m,g))
    return g
