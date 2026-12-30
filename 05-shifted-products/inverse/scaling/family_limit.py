"""Leading worst loss for a fixed number of families. See family-staircase.md.

bounds(K, free=j) encloses lim_{c -> 0+} c Delta_{j,K}(c).
minimum(x, free=j) inverts this coefficient at a positive rational x.
All arithmetic uses rational intervals. Python 3.10+, no dependencies.
"""

import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from math import ceil, floor, isqrt

ROWS = (2, 3, 5, 6, 7)


class _Refine(Exception):
    """An ordering or a floor needs more precision."""


@dataclass(frozen=True)
class _Box:
    lo: F
    hi: F

    def __neg__(self):
        return _Box(-self.hi, -self.lo)

    def __add__(self, other):
        other = _box(other)
        return _Box(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = _box(other)
        products = [a*b for a in (self.lo, self.hi) for b in (other.lo, other.hi)]
        return _Box(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = _box(other)
        if other.lo <= 0:
            raise _Refine
        return self * _Box(1/other.hi, 1/other.lo)

    def integer(self):
        if floor(self.lo) != floor(self.hi):
            raise _Refine
        return floor(self.lo)


def _box(x):
    return x if isinstance(x, _Box) else _Box(F(x), F(x))


def _extreme(op, *args):
    return _Box(op(x.lo for x in args), op(x.hi for x in args))


def _root(x, unit):
    # sqrt(max(x, 0)), with outward rounding even for a tiny discriminant.
    x = _box(x)

    def lower(t):
        return isqrt(max(0, t.numerator)*unit**2 // t.denominator)

    return _Box(F(lower(x.lo), unit), F(lower(x.hi)+1, unit))


class _Constants:
    def __init__(self, unit):
        self.unit = unit
        self.a = {d: (3-_root(d, unit))/2 for d in ROWS}
        self.s = s = F(3, 2)-_root(2, unit)
        self.alpha = {d: F(d-1, 2*d) for d in ROWS}
        self.A = {d: self.a[d]*self.a[d]/(4*self.alpha[d]) for d in (2, 3, 5)}
        self.A[6] = 4*s*(self.a[6]-4*self.alpha[6]*s)
        self.A[7] = (self.a[7]-s)*(self.a[7]-s)/(4*self.alpha[7]-1)

    def correction(self, d, h, m):
        a, alpha, s = self.a[d], self.alpha[d], self.s
        u = F(m, 4) + h*alpha
        v = m*s + h*a
        root = (v+_root(v*v-4*u*m*self.A[2], self.unit))/(2*u)
        z = _extreme(min, (a-s)/(2*alpha-F(1, 2)), _extreme(max, a/(2*alpha), root))
        p = z*(a-alpha*z)
        return _extreme(min, p/m, (p-z*(s-z/4)+self.A[2])/(m+h))

    def coefficient(self, K, free):
        if free == 2:
            return self.A[ROWS[K-1]] if K <= 5 else _box(0)
        A = self.A
        B = sum(d*A[d] for d in ROWS)
        t = {d: (K*A[d]/B).integer() for d in ROWS}
        G = 1+sum(d*t[d] for d in ROWS)
        # Order the reciprocals of the eleven points, largest first.
        points = [(A[d]/(t[d]+i), d) for d, n in zip(ROWS, (5, 3, 1, 1, 1))
                  for i in range(1, n+1)]
        points.sort(key=lambda p: p[0].lo, reverse=True)
        if any(x.lo <= y.hi for (x, _), (y, _) in zip(points, points[1:])):
            raise _Refine
        for x, d in points:
            if G+d > K:
                break
            t[d] += 1
            G += d
        else:
            raise AssertionError("No stopping point")
        if G <= K-2:
            return x
        x = _extreme(max, x, *(self.correction(d, t[2], t[d]+1) for d in (6, 7)))
        return _extreme(min, x, *(A[d]/t[d] for d in ROWS if t[d]))

    def count(self, x, free):
        if free == 2:
            if any(y.lo <= x <= y.hi for y in self.A.values()):
                raise _Refine
            return 1+sum(y.lo > x for y in self.A.values())
        t = {d: (self.A[d]/x).integer() for d in ROWS}
        G = 1+sum(d*t[d] for d in ROWS)
        y = _extreme(max, *(self.correction(d, t[2], t[d]+1) for d in (6, 7)))
        if y.lo <= x <= y.hi:
            raise _Refine
        return G+2*(y.lo > x)


def bounds(K, places=12, free=1):
    """Rational enclosure of D_{free,K} of width <= 10**(-places)/K."""
    if type(K) is not int or K < 1 or type(places) is not int or places < 0 or free not in (1, 2):
        raise ValueError("Use K >= 1, places >= 0 and free in {1, 2}.")
    scale = 10**(places+2+K.bit_length()*30103//100000)
    bits = scale.bit_length()+48
    while True:
        try:
            y = _Constants(1 << bits).coefficient(K, free)
            lo, hi = F(floor(y.lo*scale), scale), F(ceil(y.hi*scale), scale)
            if (hi-lo)*K*10**places <= 1:
                return lo, hi
        except _Refine:
            pass
        bits *= 2


def minimum(x, free=1):
    """The fewest families with D_{free,K} <= x, for positive rational x."""
    if isinstance(x, float):
        raise TypeError("Use a fraction or a decimal string.")
    x = F(x)
    if x <= 0 or free not in (1, 2):
        raise ValueError("Use x > 0 and free in {1, 2}.")
    bits = x.denominator.bit_length()+64
    while True:
        try:
            return _Constants(1 << bits).count(x, free)
        except _Refine:
            bits *= 2


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("value", help="K, or the positive rational coefficient with --count")
    parser.add_argument("--count", action="store_true")
    parser.add_argument("--free", type=int, choices=(1, 2), default=1)
    parser.add_argument("--places", type=int, default=12)
    args = parser.parse_args()
    if args.count:
        print(minimum(args.value, args.free))
    else:
        from decimal import Decimal, localcontext
        K = int(args.value)
        with localcontext() as ctx:
            ctx.prec = args.places+10
            for end in bounds(K, args.places, args.free):
                print(Decimal(end.numerator)/end.denominator)
