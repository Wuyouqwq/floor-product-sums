"""Certified phase means. Run with Python 3.9+ and no dependencies."""

from math import isqrt

S = 10**88                 # Common denominator of the closed intervals.
DIGITS = 24


class I:
    def __init__(self, lo, hi=None):
        if hi is None:
            assert isinstance(lo, int)
            lo = hi = S * lo
        assert lo <= hi
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, other):
        b = iv(other)
        return I(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = iv(other)
        z = [x*y for x in (self.lo, self.hi) for y in (b.lo, b.hi)]
        return I(min(z)//S, -((-max(z))//S))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = iv(other)
        assert b.lo*b.hi > 0
        return self * I(S*S//b.hi, -((-S*S)//b.lo))

    def __rtruediv__(self, other):
        return iv(other) / self

    def bounds(self):
        scale = S // 10**DIGITS
        lo, hi = self.lo//scale, -((-self.hi)//scale)
        assert 0 <= lo < hi == lo + 1
        return f"[{lo}, {hi}] / 10^{DIGITS}"


def iv(x):
    return x if isinstance(x, I) else I(x)


def sqrt(x):
    # Applied only to quantities mathematically known to be nonnegative.
    x = iv(x)
    assert x.hi >= 0
    return I(isqrt(S*max(0, x.lo)), isqrt(S*x.hi)+1)


def angle(v, sign):
    """atanh for sign +1, atan for sign -1, with a rigorous series tail."""
    assert v.lo >= 0 and 2*v.hi < S
    n = 160
    p = I(0)
    for j in reversed(range(n)):
        p = I(1)/(2*j+1) + sign*v*v*p
    assert 4*S < 3*(2*n+1)*2**(2*n+1)
    return v*p + I(-1, 1)


def moments(a, b, u, degree):
    """Integrals from 0 to u of lambda^j sqrt(lambda*(a+b*lambda))."""
    if u.lo == u.hi == 0:
        return [I(0)]*(degree+1)
    assert a.lo > 0
    q = u*(a+b*u)
    root = sqrt(q)
    if b.lo == b.hi == 0:
        power = u
        out = []
        for j in range(degree+1):
            out.append(2*power*root/(2*j+3))
            power = power*u
        return out
    assert b.lo*b.hi > 0
    sign = 1 if b.lo > 0 else -1
    v = sqrt(sign*b*u)/(sqrt(a)+sqrt(a+b*u))
    w = v/(1+sqrt(1-sign*v*v))
    K = 8*angle(w, sign)/sqrt(sign*b)
    out = [((2*b*u+a)*root-a*a*K/2)/(4*b)]
    power = I(1)
    for j in range(degree):
        out.append((power*q*root-(2*j+3)*a*out[-1]/2)/((j+3)*b))
        power = power*u
    return out


D = (2, 3, 5, 6, 7)
H = {d: sqrt(d) for d in D}
M = {d: ((H[d]-1)/2, I(d-1)/(2*d)) for d in D}
END = {d: (1-M[d][0])/M[d][1] for d in D}
TOP = (M[2][0]+1/H[2], M[2][1])
CUT = (1-TOP[0])/TOP[1]
assert 0 < CUT.lo < CUT.hi < END[7].lo
assert all(END[i].lo > END[j].hi for i, j in zip(D, D[1:]))


def endpoint(d, i, line, left, right):
    """Band polynomial integrated up to one affine endpoint."""
    m, k = M[d]
    a, b = line[0]-m, line[1]-k
    # x = m + k*lambda + (a+b*lambda)*v^2.
    # Expand in powers of (lambda, v^2), then integrate v from 0 to 1.
    poly = {(0, 0): I(1)}
    factors = [(I(1), I(0), I(0))]
    factors += [(H[e], *M[e]) for e in D if e <= i and e != d]
    for h, offset, slope in factors:
        terms = ((0, 0, 1-h*(m-offset)), (1, 0, h*(slope-k)),
                 (0, 1, -h*a), (1, 1, -h*b))
        new = {}
        for (j, n), coefficient in poly.items():
            for dj, dn, factor in terms:
                key = j+dj, n+dn
                new[key] = new.get(key, 0) + coefficient*factor
        poly = new
    lo = moments(a, b, left, len(factors))
    hi = moments(a, b, right, len(factors))
    return sum(2*c*(hi[j]-lo[j])/(2*n+1) for (j, n), c in poly.items())


def contribution(d):
    total = I(0)
    for i in D:
        if i < d:
            continue
        if i == 7:
            stop, cap = CUT, TOP
        else:
            e = D[D.index(i)+1]
            stop, cap = END[e], M[e]
        total += endpoint(d, i, cap, I(0), stop)
        total += endpoint(d, i, (I(1), I(0)), stop, END[i])
        if i != d:
            total -= endpoint(d, i, M[i], I(0), END[i])
    return total/H[2]


def verify():
    coeff = [contribution(d) for d in D]
    for name, weights in (("B",    (1, 1, 1, 1, 1)),
                          ("L",    (1, 1, 2, 3, 3)),
                          ("A",    (1, 2, 3, 4, 4))):
        vals = [w*v for w, v in zip(weights, coeff)]
        for d, val in zip(D, vals):
            print(name, d, val.bounds())
        print(name, "sum", sum(vals).bounds())


if __name__ == "__main__":
    verify()
