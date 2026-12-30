"""Exact minima, plateau endpoints and maxima. See compact.md and ../forward/six-roots.md.

Run from this directory with Python 3.10 or newer. No precomputed score table.
A returned vector stores (normalized coordinate squared, multiplicity) pairs.
The original cost is sqrt(cost[0]) + sqrt(cost[1]).
"""

import argparse
from collections import Counter
from dataclasses import dataclass, field
from fractions import Fraction
from functools import cached_property
from math import isqrt, lcm
from typing import NamedTuple

from sharp.longest import longest
from stability.query_catalogue import group, rational, score


ROWS = (2, 3, 5, 6, 7)
KAPPA = (0, 0, 0, 0, 0, 15, 60, 63)


def C(n):
    return n*(n-1)//2


def index(d, M):
    """First digit index, with the small-row restrictions of compact.md."""
    x = 8*d*M - KAPPA[d]
    return 1 + (d + isqrt(x-1))//2 if x > 0 else (d+1)//2


def _digits(d, p, M, shifted):
    """Return (longest length, highest score for this price)."""
    r = p % d
    X = (2*p-d)**2 - 8*d*M
    U = r + d*max(0, (d-2*r+isqrt(max(0, X)))//(2*d))
    R = (p-U)//d
    g = ((2*U+d)**2-X)//(8*d)
    if d <= 3:
        delta = 0
    elif d == 5:
        delta = int(g == 1)
    elif g <= U:
        delta = max(0, 3-g) + int(g == min(U, 3) and U <= 10-d)
    else:
        delta = max(4-g, 5-d)
    if not shifted:
        extra = (X+KAPPA[d])//(8*d)
    elif delta > 0:
        extra = int(d >= 6 and g+1 == min(U, 3) and U <= 10-d)
    else:
        extra = max(0, U-g)
    return R+U+delta, M+extra


def integer_length(d, M):
    """Longest qualifying partition at I_d, for k >= d."""
    if d not in ROWS or type(M) is not int or M <= C(d):
        raise ValueError("Use d in {2,3,5,6,7} and an integer M > d(d-1)/2.")
    return _digits(d, index(d, M), M, True)[0]


class _Offer(NamedTuple):
    # With c=a/b, the price times sqrt(b) is (sqrt(L)+sqrt(R))/sqrt(D).
    L: int
    R: int
    D: int
    points: int
    kind: str
    counts: tuple


def _compare(x, y):
    """Sign of the difference of the prices (same shift), using integers."""
    delta = (x.L+x.R)*y.D - (y.L+y.R)*x.D
    if not (x.R or y.R):
        return (delta > 0)-(delta < 0)
    if delta < 0:
        return -_compare(y, x)
    u = x.L*x.R*y.D**2
    v = y.L*y.R*x.D**2
    gap = 4*(v-u)-delta**2
    if gap < 0:
        return 1
    diff = 16*delta**2*u-gap**2
    return (diff > 0)-(diff < 0)


# (number of hubs, double leaves, single leaves, guaranteed score).
_STARS = ((1, 0, 2, 2), (2, 0, 3, 7), (2, 1, 1, 8),
          (2, 1, 2, 11), (3, 1, 2, 17), (4, 2, 1, 31))


def _bottom(k, j, a, b, z):
    """Stable prices and short lists. Use j=0 for all gains at the given k."""
    if j <= 2 and 5*a <= b:
        for gain in ((j,) if j else (1, 2)):
            for d, n, m, e in ((2, k-2*gain, 2, gain-1), (5, k-3*gain-2, 2*gain, 2-gain)):
                if n >= 0:
                    yield _Offer(n*n*z[1]*z[d], (m*z[d]+e*z[3])**2, z[d],
                                 C(k)+gain, 'stable', (d, n, m, e))
    if k <= 8:
        for h, u, l, B in _STARS:
            if h+2*u+l == k+1 and C(k)+j <= B:
                # At c=0 in the (2,1,2) star the hubs also score two.
                extra = int(not a and (h, u, l) == (2, 1, 2))
                yield _Offer(4*h*(u*z[2]+l*z[1]), 0, 1, B+extra,
                             'star', (h, u, l))
    if k == 21 and j <= 3 and 80*a <= b:
        num = 7*z[3]*z[5]+4*z[3]*z[7]+z[5]*z[7]
        yield _Offer(num*num, 0, z[3]*z[5]*z[7], 213, 'triangle', ())


def _above(d, p, g, a, b, z):
    """Short corrections above H_d(p), the same prices in both directions."""
    n, r = divmod(p, d)
    M = d*C(n)+n*r+g
    if d >= 3 and g <= 2:
        h = d+g-r
        m = n+1-h
        if m >= 0:
            num = ((p-g)*b-(n+1)*a)*z[d-1]+g*z[1]*z[d]
            yield _Offer(num*num, 0, z[d]*z[d-1]**2, M,
                         'reciprocal', (d, m, h, g))
    if d == 3 and g == 2 and r == 0 and n >= 3 and 20*a <= b:
        den = z[1]*z[2]*z[3]
        num = z[1]*z[2]+2*z[1]*z[3]+z[2]*z[3]
        yield _Offer((n-3)**2*z[3]*den, num*num, den, M, 'G', (n-3,))
    if d not in (2, 5):
        return

    # Base counts A,B in the 2,5 plane, then one optional exchange.
    if d == 2:
        B = 4+r+2*(g > r+1)
        A = (p-3*B)//2
        gain = (B*B-4*B-r)//4
    else:
        A = (2*r) % 5
        B = (p-3*A)//5
        gain = max(0, A-1)
    e = max(0, g-gain)
    if e <= 1 and min(A, B-e) >= 0:
        m, h = A+e, B-e
        yield _Offer(m*m*z[2]*z[5], (h*z[5]+e*z[2])**2, z[5],
                     M+gain+e-g, 'mixed', (m, h, e))


def _sixth(M, k, data):
    """Recover the sixth index from k and the second and third indices."""
    a = (2*data[2]-3)*(2*data[3]-3)
    v = (a+2*k)//(4*k)
    x = 12*M-15
    h = (v*v+x)//(2*v)
    return 3+h+(h*h < x)


def _indices(M, k, rows, *, prune=False):
    """Increasing labels. A strict bound at zero may stop the whole scan."""
    data = {}
    W, V = (k+1)**2, 1
    for d in rows:
        if prune:
            # 2 sqrt(W/V) < sqrt(d) + sqrt(8(M-3)) excludes d and above.
            diff = 4*W + (d-8*(M-3))*V
            if diff < 0 or diff*diff < 16*d*W*V:
                break
        p = _sixth(M, k, data) if d == 6 else index(d, M)
        data[d] = p
        if prune and p*p*V < W*d:
            W, V = p*p, d
    return data


def _possible(data, k):
    """Rows surviving the price bound somewhere in 0 <= c <= 4/k."""
    if k < 64:
        yield from data.items()
        return
    lines = {1:(210*(k+1))**2}
    lines.update({d:(p*(210//d))**2 for d,p in data.items()})
    margin = (8*210**2*k) << ((k.bit_length()+1)//2)
    for d,p in data.items():
        lo, den, hi, div = 0, 1, 4, k
        for i,w in lines.items():
            # (d-c) lines[d] <= (i-c) w + c margin
            offset, rate = d*lines[d]-i*w, lines[d]-w+margin
            if rate > 0:
                if offset*den > rate*lo:
                    lo, den = offset, rate
            elif rate < 0:
                if -offset*div < -rate*hi:
                    hi, div = -offset, -rate
            elif offset > 0:
                break
            if lo*div > hi*den:
                break
        else:
            yield d, p


def _shortlist(data, k, a, z):
    """Bound squared digit prices before extracting any lengths. See roots.md."""
    if not a or k < 64 or len(data) <= 1:
        return data.items()
    upper = {d: (p*(210//d))**2*z[d] for d, p in data.items()}
    best = min((210*(k+1))**2*z[1], *upper.values())
    margin = (8*210**2*a*k) << ((k.bit_length()+1)//2)
    cutoff = best+margin
    return ((d, p) for d, p in data.items() if upper[d] <= cutoff)


def _offers(M, a, b, *, indices, plan=None):
    k = (1+isqrt(8*M-7))//2 if plan is None else plan._k
    indices[1] = k
    j = M-C(k)
    z = tuple(i*b-a for i in range(8))
    yield _Offer((k+1)**2*z[1], 0, 1, C(k+1), 'equal', (k+1,))

    yield from _bottom(k, j, a, b, z)

    # The two uniform cutoffs in nearcritical/line-ties.md.
    if k >= 12:
        u = 6*b-a*k
        if u <= 0 or u*u <= 8*b*b:
            return
    only_two = k >= 12 and (8*a >= b or 100*a*k >= 191*b)
    if plan is None:
        rows = (2,) if only_two else (d for d in ROWS if d <= k and (d < 5 or 8*a <= b))
        data = _indices(M, k, rows, prune=k >= 64 and j > 2)
        indices.update(data)
        trials = _shortlist(data, k, a, z)
    else:
        indices.update(plan._indices)
        trials = ((d, p) for d, p in plan._indices if d in plan._lengths
                  and (d == 2 or not only_two) and (d < 5 or 8*a <= b))
    for d, p in trials:
        if a:
            length, J = _digits(d, p, M, True) if plan is None else plan._lengths[d]
        else:
            length, J = 0, ((2*p-d)**2+KAPPA[d])//(8*d)
        yield _Offer((p*b-length*a)**2, 0, z[d], J, 'digits', (d, p))

    if only_two or 8*a > b:
        return
    for d in (2, 3, 4, 5, 6):
        if d > k:
            break
        if d != 4 and d not in indices:
            continue
        p = 2*k+1 if d == 4 else indices[d]-1
        n, r = divmod(p, d)
        g = M-d*C(n)-n*r
        if 1 <= g <= 3:
            yield from _above(d, p, g, a, b, z)


def _vectors(M, c, offer):
    """Decode only the winners. Keep a constant-size representation."""
    z = tuple((i-c)/(1-c) for i in range(8))
    args = offer.counts
    if offer.kind == 'digits':
        d, p = args
        for counts in longest(d, p, M if c else offer.points):
            yield group(*((z[i]**2/z[d], n) for i, n in enumerate(counts, 1) if n))
        return
    if offer.kind == 'equal':
        yield group((Fraction(1), args[0]))
        if M == 4 or (M == 11 and c == Fraction(1, 3)):
            yield group((Fraction(4), 1 if M == 4 else 2), (Fraction(1, 4), 4))
    elif offer.kind == 'stable':
        d, n, m, e = args
        yield group((z[1], n), (z[d], m), (z[3]**2/z[d], e))
    elif offer.kind == 'star':
        h, u, l = args
        x = (u*z[2]+l)/h
        yield group((x, h), (z[2]**2/x, u), (1/x, l))
    elif offer.kind == 'triangle':
        yield group((z[3]*z[5]/z[7], 7), (z[3]*z[7]/z[5], 4), (z[5]*z[7]/z[3], 1))
    elif offer.kind == 'reciprocal':
        d, m, h, g = args
        x = z[d-1]**2/z[d]
        yield group((z[d], m), (x, h), (1/x, g))
    elif offer.kind == 'G':
        yield group((z[3], args[0]), (z[2]/z[3], 1), (z[3]/z[2], 2), (z[2]*z[3], 1))
    elif offer.kind == 'mixed':
        m, h, e = args
        yield group((z[2], m), (z[5], h), (z[2]**2/z[5], e))
    else:
        raise ValueError(offer.kind)


@dataclass(frozen=True)
class Solution:
    """A minimum with its last score. Construct lists only on demand."""
    target: int
    shift: Fraction
    _winners: tuple
    _indices: tuple = field(repr=False)

    @cached_property
    def first(self):
        """First target whose minimum equals this cost, including at c=0."""
        return 1 + _before(self.target, self.shift, self._winners[0], self._indices)

    @cached_property
    def hits(self):
        """(Score, number of lists) over the whole plateau for a positive shift."""
        if not self.shift:
            raise ValueError("At zero use the ordinary optimizer classification.")
        start = self if self.first == self.target else solve(self.first, self.shift)
        counts = Counter(score(self.shift, v) for v in start.ties)
        return tuple(sorted(counts.items()))

    @property
    def points(self):
        return self._winners[0].points

    @cached_property
    def cost(self):
        x = self._winners[0]
        d = x.D*self.shift.denominator
        return Fraction(x.L, d), Fraction(x.R, d)

    @cached_property
    def vector(self):
        """One minimum-sum list attaining the endpoint, for any allowed c."""
        return next(v for v in _vectors(self.target, self.shift, self._winners[0])
                    if score(self.shift, v) == self.points)

    @cached_property
    def ties(self):
        """All minimizing lists in increasing score order for a positive shift."""
        if not self.shift:
            raise ValueError("At zero use the ordinary optimizer classification.")
        vectors = {v for x in self._winners for v in _vectors(self.target, self.shift, x)}
        return tuple(sorted(vectors, key=lambda v: (score(self.shift, v), v)))


def _shift(c):
    c = rational(c)
    if not 0 <= c < 1:
        raise ValueError("Use 0 <= c < 1.")
    return c


def _target(M):
    if type(M) is not int or M < 1:
        raise ValueError("Use a positive integer target.")


class Prepared:
    """Reusable indices and lengths for the minimum and right endpoint."""

    def __init__(self, M):
        _target(M)
        self._target = M
        k = self._k = (1+isqrt(8*M-7))//2
        rows = (d for d in ROWS if d <= k)
        data = _indices(M, k, rows, prune=k >= 64 and M > C(k)+2)
        self._indices = tuple(data.items())
        self._lengths = {d:_digits(d, p, M, True) for d,p in _possible(data, k)}

    @property
    def labels(self):
        """Digit rows retained for some shift. Short corrections are separate."""
        return tuple(self._lengths)

    def __call__(self, c=0):
        return _solve(self._target, _shift(c), self)


def prepare(M):
    """For repeated shifts at the same target use query = prepare(M), then query(c)."""
    return Prepared(M)


def solve(M, c=0):
    """Exact minimum and plateau endpoint, with lazy access to the lists."""
    _target(M)
    return _solve(M, _shift(c))


def _solve(M, c, plan=None):
    indices = {}
    offers = _offers(M, c.numerator, c.denominator, indices=indices, plan=plan)
    winners = [next(offers)]
    for x in offers:
        diff = _compare(x, winners[0])
        if diff < 0:
            winners = [x]
        elif not diff:
            winners.append(x)
    winners.sort(key=lambda x: -x.points)
    return Solution(M, c, tuple(winners), tuple(indices.items()))


def _limit(t, c, normalized, squared=False):
    t = rational(t)
    if t < 0:
        raise ValueError("The sum must be nonnegative.")
    a, b = c.numerator, c.denominator
    # U/V is b times the squared original sum.
    if squared:
        return a, b, t.numerator*(b-a if normalized else b), t.denominator
    return a, b, t.numerator**2*(b-a if normalized else b), t.denominator**2


def _next_bonus(d, u, h):
    """Extra digit score over the pair at p+1. Rows 5, 6 and 7 only."""
    if d == 5:
        return int(u >= 5 and h == 3)
    if u < d:
        return int(h >= min(u-3, d-5))
    return ((h+(u <= d+1) >= d-3) + (h+(u <= d+2) >= d-2)
            + (h == d-2 and d+2 <= u <= 10))


def _scores(a, b, U, V, full):
    k = isqrt(U//(V*(b-a)))
    # One root gives both floor(dt/s_d) and floor(bt s_d).
    columns = ((d, isqrt(U*(d*b-a)*d*d//V)) for d in ROWS)

    def fits(x):
        diff = U*x.D - V*(x.L+x.R)
        return diff >= 0 and diff**2 >= 4*x.L*x.R*V**2

    return _scan(a, b, k, columns, fits, full)


def _before(M, c, price, indices):
    """Left limit at an inverse price. Every floor and comparison is strict."""
    a, b = c.numerator, c.denominator
    k = indices[0][1]

    def fits(x):
        return _compare(x, price) < 0

    def ordinary():
        # A label eliminated at M can still set the previous score.
        data = dict(indices[1:])
        for d in ROWS:
            if d > k:
                break
            if d not in data:
                data[d] = _sixth(M, k, data) if d == 6 else index(d, M)
            p = data[d]
            # I_d is the baseline index or one less. At most six trials.
            p -= 1  # I_d itself costs at least the winning sum.
            while not fits(_Offer(p*p, 0, d, 0, '', ())):
                p -= 1
            yield d, d*p

    def shifted():
        factors = [(d, d*d*(d*b-a)) for d in ROWS if d <= k]
        # A single strict floor of the cross term suffices for every row.
        u = 4*price.L*price.R
        if u:
            Z = lcm(*(h for _, h in factors))
            A = isqrt(u*Z*Z-1)
        for d, h in factors:
            term = A//(Z//h) if u else -1
            w = isqrt((h*(price.L+price.R)+term)//price.D)
            yield d, w

    if k >= 12 and k*a >= 4*b:
        return _scan(a, b, k, (), fits, True)[1]
    columns = shifted() if a else ordinary()
    return _scan(a, b, k, columns, fits, True)[1]


def _scan(a, b, k, columns, fits, full):
    """Shared forward scan. Columns and fits set the endpoint convention."""
    pair = best = C(k)
    short = []
    z = tuple(i*b-a for i in range(8))
    for d, w in columns:
        p = w//z[d]
        H = (2*p-d)**2//(8*d)
        pair = max(pair, H)
        digital = full and d >= 5 and d <= k and 8*a <= b
        if digital:
            best = max(best, H + (d >= 6) + (p % d == 0))
        if full and d <= k and d <= 6 and 8*a <= b:
            short.append((d, p, H))
        if a:
            limit = (w//d-(b-a)*(p+1))//a
            n = min((p+1)//d, limit//(d-1))
            if n >= 0:
                u = p+1-d*n
                B = d*C(n)+n*u
                pair = max(pair, B)
                if digital and B+3 > best:
                    best = max(best, B+_next_bonus(d, u, limit-(d-1)*n))
    if not full:
        return pair, pair

    def take(offers, current):
        for x in offers:
            if x.points > current and fits(x):
                current = x.points
        return current

    best = max(pair, best)
    if best <= C(k)+2:
        best = take(_bottom(k, 0, a, b, z), best)
        if k >= 4 and 8*a <= b:
            short.append((4, 2*k+1, C(k)))
    for d, p, H in short:
        top = 3-p%2 if d == 2 else 3 if d == 5 else 2
        for g in range(top, max(0, best-H), -1):
            if H+g > best:
                best = take(_above(d, p, g, a, b, z), best)
    return pair, best


def pair_maximum(t, c=0, *, normalized=False):
    """Maximum P for the six reference pairs, in [F-3,F]."""
    return _scores(*_limit(t, _shift(c), normalized), False)[0]


def pair_minimum(M, c=0):
    """Minimum U for the six reference pairs. Return (cost squared,d,n,m)."""
    if type(M) is not int or M < 0:
        raise ValueError("Use a nonnegative integer target.")
    c = _shift(c)
    if not M:
        return Fraction(0), 1, 0, 0
    K = index(1, M)
    best = (K*K*(1-c), 1, K, 0)
    for d in ROWS:
        q = 1+(d+isqrt(8*d*M-1))//2
        v = (d+isqrt((2*q-d)**2-8*d*M))//2
        m = v-(v-q) % d
        n = (q-m)//d
        best = min(best, ((q-c*(n+m))**2/(d-c), d, n, m))
    return best


def scores(t, c=0, *, normalized=False, squared=False):
    """Return the pair and full maxima together. Set squared to supply t squared."""
    return _scores(*_limit(t, _shift(c), normalized, squared), True)


def forward(t, c=0, *, normalized=False, squared=False):
    """Exact maximum. Apply squared input decoding before optional normalization."""
    return scores(t, c, normalized=normalized, squared=squared)[1]


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("value", help="positive integer M or, with --forward, rational sum t")
    cli.add_argument("c", type=Fraction, nargs="?", default=Fraction(0))
    cli.add_argument("--forward", action="store_true", help="compute F and a least-sum witness")
    cli.add_argument("--normalized", action="store_true", help="take the sum in units of sqrt(1-c)")
    cli.add_argument("--squared", action="store_true", help="input is the square of the sum")
    cli.add_argument("--ties", action="store_true", help="all minimizing lists for c > 0")
    cli.add_argument("--plateau", action="store_true", help="both endpoints and, at c > 0, exact hits")
    args = cli.parse_args()
    if (args.normalized or args.squared) and not args.forward:
        cli.error("--normalized and --squared need --forward")
    if args.ties and not args.c:
        cli.error("Use --ties only at a positive shift")
    if args.forward:
        P, target = scores(args.value, args.c, normalized=args.normalized, squared=args.squared)
        print(f"Six pairs give {P}. Maximum = {target}")
        if not target:
            raise SystemExit(0)
    else:
        target = int(args.value)
    answer = solve(target, args.c)
    print("Minimum sum = " + " + ".join(f"sqrt({x})" for x in answer.cost if x))
    if args.plateau:
        print(f"Plateau = [{answer.first}, {answer.points}]")
        if args.c:
            print("Exact hits (lists) = " + ", ".join(f"{s} ({n})" for s, n in answer.hits))
    else:
        print(f"Last target at this sum = {answer.points}")
    for v in answer.ties if args.ties else (answer.vector,):
        print(f"Score {score(args.c, v)}  " + "  ".join(
            f"{n} x sqrt({x*(1-args.c)})" for x, n in v))
