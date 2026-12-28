"""Minimum sum for a target M using the length parameter in by-length.md.

Run from this directory, e.g. python -B by_length.py 381 1/65.
All comparisons are exact. Coordinate squares returned by solve are normalized.
"""
import argparse
from dataclasses import dataclass
from fractions import Fraction as F
from functools import lru_cache
from math import gcd, isqrt

from inverse import compare, describe, price
from stability.query_catalogue import group, pair_score, rational, score, triangular as C


# The row numbers agree with sharp/coordinates.md. A digit i means a_i / Q_d.
DIGITS = (
    (2, 1, ""), (3, 1, ""), (5, 1, ""), (5, 1, "23"),
    (6, 1, ""), (6, 1, "23"), (6, 1, "223"),
    (6, 2, "33334"), (6, 2, "3334"), (6, 4, "233"),
    (6, 2, "333"), (6, 4, "2233"),
    (7, 1, ""), (7, 1, "24"), (7, 1, "224"),
    (7, 4, "22"), (7, 3, "5"), (7, 4, "222"), (7, 4, "2"),
)


def index(d, M):
    """Ceiling of (d + sqrt(max(0,8dM-kappa_d))) / 2, including perfect squares."""
    x = 8*d*M - (0, 0, 0, 0, 0, 15, 60, 63)[d]
    return 1 + (d + isqrt(x-1))//2 if x > 0 else (d+1)//2


def integer_length(d, M):
    """Length of a longest qualifying integer partition, for M > 66."""
    if d not in (2, 3, 5, 6, 7) or M <= 66:
        raise ValueError("This shortcut requires an integer row and M > 66.")
    p = index(d, M)
    r = p % d
    X = (2*p-d)**2 - 8*d*M
    U = r + d*max(0, (d-2*r+isqrt(max(0,X)))//(2*d))
    R = (p-U)//d
    g = ((2*U+d)**2-X)//(8*d)
    if d <= 3:
        delta = 0
    elif d == 5:
        delta = int(g == 1)
    elif g <= U:
        delta = max(0, 3-g) + int(g == min(U,3) and U <= 10-d)
    else:
        delta = max(4-g, 5-d)
    return R + U + delta


def first_hit(A, B, D, limit):
    """Least integer j in [0,limit] with A*j**2+B*j+D >= 0, or None."""
    if D >= 0:
        return 0
    if A == 0:
        if B <= 0:
            return None
        j = (-D+B-1)//B
    else:
        disc = B*B-4*A*D
        if disc < 0 or (A < 0 and B <= 0):
            return None
        if A > 0:
            # D<0 gives a single positive root. Use the ceiling of sqrt(disc).
            j = -((B-1-isqrt(disc-1))//(2*A))
        else:
            j = -((isqrt(disc)-B)//(-2*A))
    if 0 <= j <= limit and (A*j+B)*j+D >= 0:
        return j
    return None


@dataclass(frozen=True)
class Candidate:
    family: int
    n: int
    m: int
    vector: tuple
    points: int
    cost: tuple

    @property
    def length(self):
        return sum(count for _, count in self.vector)


@dataclass(frozen=True)
class Family:
    number: int
    u2: F
    v2: F
    tail: tuple
    coefficients: tuple
    # Each (a,b,d,h,w) means a*n+b*m <= h*I_d(M)-w. One equality is required.
    edges: tuple

    def points(self, n, m):
        d, b, e, w, z, j = self.coefficients
        return d*C(n)+b*n*m+e*C(m)+w*n+z*m+j

    def bounds(self, M):
        return tuple((a, b, h*index(d, M)-w) for a, b, d, h, w in self.edges)

    def at_length(self, L, M):
        """Return the unique pair of admissible counts at this length, if any."""
        free = L - sum(count for _, count in self.tail)
        bounds = self.bounds(M)
        for a, b, p in bounds:
            m, rem = divmod(p-a*free, b-a)
            n = free-m
            if rem == 0 and min(n, m) >= 0 and all(
                    x*n+y*m <= z for x, y, z in bounds):
                return n, m
        return None

    def candidate(self, n, m, c):
        vector = group((self.u2,n), (self.v2,m), *self.tail)
        return Candidate(self.number, n, m, vector, self.points(n,m), price(vector,c))

    def offers(self, M, c):
        """Cheapest point per edge, preferring the higher score at equal sums."""
        bounds = self.bounds(M)
        for a, b, p in bounds:
            g = gcd(a,b)
            if p < 0 or p % g:
                continue
            step_n, step_m = b//g, a//g
            m = ((p//g)*pow(step_n, -1, step_m)) % step_m
            n = (p-b*m)//a
            lo, hi = 0, n//step_n
            # L changes by step_m-step_n along the progression.
            for x, y, z in bounds:
                slope, room = y*step_m-x*step_n, z-x*n-y*m
                if slope > 0:
                    hi = min(hi, room//slope)
                elif slope < 0:
                    lo = max(lo, -(room//(-slope)))
                elif room < 0:
                    hi = -1
            if lo > hi:
                continue
            # Start at the cheaper endpoint and move in order of increasing sum.
            slope_test = step_m**2*self.v2 - step_n**2*self.u2
            sense = -1 if slope_test <= 0 else 1
            start = hi if sense < 0 else lo
            n, m = n-step_n*start, m+step_m*start
            dn, dm = -step_n*sense, step_m*sense
            f0 = self.points(n,m)-M
            f1 = self.points(n+dn,m+dm)-M
            f2 = self.points(n+2*dn,m+2*dm)-M
            # Interpolate twice the score gap. Its quadratic coefficient can be odd.
            A = f2-2*f1+f0
            B = 2*(f1-f0)-A
            if slope_test:
                j = first_hit(A, B, 2*f0, hi-lo)
                if j is None:
                    continue
            else:
                # A constant sum can cover many scores, especially at c=0.
                ends = [0, hi-lo]
                if A < 0:
                    vertex = (-B)//(2*A)
                    ends += [i for i in (vertex, vertex+1) if 0 <= i <= hi-lo]
                j = max(ends, key=lambda i: (A*i+B)*i)
                if (A*j+B)*j+2*f0 < 0:
                    continue
            n, m = n+j*dn, m+j*dm
            yield self.candidate(n, m, c)


@lru_cache(maxsize=8, typed=True)
def families(c):
    """Build the same 36 families for all targets at this shift."""
    c = rational(c)
    if not 0 <= c < 1:
        raise ValueError("Use 0 ≤ c < 1.")
    a = {i: (i-c)/(1-c) for i in range(1,8)}
    rows = {}

    def put(number, u, v, tail, *edges):
        # u,v and entries of tail are squares in normalized coordinates.
        Y = group(*((y,1) for y in tail))
        def f(z):
            return pair_score(c,z)
        coefs = (f(u*u), f(u*v), f(v*v), sum(f(u*y) for y in tail),
                 sum(f(v*y) for y in tail), score(c,Y))
        rows[number] = Family(number, u, v, Y, coefs, edges)

    def balanced(number, p, r, ell):
        y = (p*a[2]+ell)/r
        put(number, y, a[2]**2/y, (1/y,)*ell, (1,2,1,1,ell))

    for number, (d,b,word) in enumerate(DIGITS, 1):
        W = tuple(map(int,word))
        put(number, a[d], a[b]**2/a[d], tuple(a[i]**2/a[d] for i in W),
            (d,b,d,1,sum(W)))
    if c >= F(1,5):
        balanced(17, 0,2,3)
    elif c >= F(27,10000):
        put(17, a[1], a[3]**2/a[2], (a[2],a[2]), (1,2,1,1,3))

    put(20, a[1], a[5], (), (4,9,1,4,0))
    put(21, a[1], a[5], (a[3]**2/a[5],), (1,2,1,1,2))
    for v in (0,1):
        put(22+v, a[2], a[5], (a[2]**2/a[5],)*v,
            (2,3,2,1,1+v), (3,5,5,1,1+2*v))
    for number,d,l in ((24,3,1),(26,4,1),(27,4,2),(28,5,1),(29,5,2),(30,6,2)):
        h2 = a[d-1]**2/a[d]
        put(number, a[d], h2, (1/h2,)*l, (d,d-1,d,1,1+l))
    put(25, a[3], a[3]/a[2], (a[2]/a[3],a[2]*a[3]), (3,2,3,1,6))

    for number, params in enumerate(((0,1,2),(1,2,1),(1,2,2),(1,3,2),(2,4,1)), 31):
        balanced(number, *params)
    put(36, a[3]*a[5]/a[7], a[3]*a[7]/a[5], (a[5]*a[7]/a[3],), (2,3,2,1,5))
    return tuple(rows[i] for i in range(1,37))


def candidates(M, c, shortcut=True):
    """For the integer families we can compute just five lengths in total."""
    c = _shift(M, c)
    lengths = {}
    for family in families(c):
        d = family.edges[0][2]
        # At and above 27/10000, family 17 is a row-1 replacement.
        if shortcut and c > 0 and M > 66 and family.number <= 19 and d != 1:
            if d not in lengths:
                lengths[d] = integer_length(d, M)
            counts = family.at_length(lengths[d], M)
            if counts is not None and family.points(*counts) >= M:
                yield family.candidate(*counts, c)
        else:
            yield from family.offers(M, c)


def _shift(M, c):
    c = rational(c)
    if type(M) is not int or M <= 0 or not 0 <= c < 1:
        raise ValueError("Use a positive integer target and 0 ≤ c < 1.")
    return c


def _best(offers):
    best = None
    for offer in offers:
        order = -1 if best is None else compare(offer.cost, best.cost)
        if order < 0 or (order == 0 and offer.points > best.points):
            best = offer
    if best is None:
        raise ArithmeticError("Missing all-equal candidate")
    return best


def solve(M, c, *, shortcut=True):
    """One minimum for score >= M, breaking ties by the highest actual score."""
    return _best(candidates(M, c, shortcut))


def endpoint(M, c):
    """Last target J at the same minimum sum, without a search over scores."""
    return solve(M, c).points


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("M", type=int)
    parser.add_argument("c", type=F)
    parser.add_argument("--endpoint", action="store_true",
                        help="Show the last target J with this sum and query it directly")
    args = parser.parse_args()
    target = endpoint(args.M, args.c) if args.endpoint else args.M
    result = solve(target, args.c)
    if args.endpoint:
        print(f"Last target with the same minimum as {args.M} is J = {target}")
    print(f"Family {result.family}, length L = {result.length}, multiplicities ({result.n}, {result.m})")
    print(describe(result.vector, args.c))
    exact = " + ".join(f"√({q})" for q in result.cost if q)
    print(f"Score = {result.points}, minimum sum = {exact}")
