"""Compute N(M), the number of exact optimizers for target M up to permutation and zeros. Use prices.py --count.

The algorithm combines lattice counts of exact optimizers, recurrences within each plateau and a classification of right endpoints.
Runtime depends mainly on the distance from M to the right endpoint. Counting is unnecessary for g(M) or a single witness.
"""
from __future__ import annotations

from collections import Counter
from functools import lru_cache
from itertools import groupby
from math import isqrt

if __package__:
    from .prices import H, grid, query
else:
    from prices import H, grid, query


class Series:
    """Pack nonnegative coefficients in one integer in base 2**bits. Truncate at x**limit.

    For one residue multiplicity profile the nonzero weights form at most d classes. The kth weight in each class is ≥ k².
    Put t=(d/limit)^(2/3). The sum of the first limit coefficients is ≤ exp(t*limit)
    * ∏(1-exp(-t*k²))^(-d), whose logarithm is ≤ t*limit+3*d/sqrt(t).
    Thus 6*(d²*limit)^(1/3)+1 bits prevent carries between coefficients. Add R.bit_length() bits to sum up to R profiles in one integer.
    """
    def __init__(self, limit, d, extra_bits=0):
        self.limit = limit
        k = 1
        while k**3 < d*d*limit:
            k *= 2
        lo = 0
        while k-lo > 1:
            mid = (lo+k)//2
            if mid**3 < d*d*limit:
                lo = mid
            else:
                k = mid
        self.bits = 6*k+1+extra_bits
        self.mask = (1 << self.bits*(limit+1))-1

    def coeff(self, poly, i):
        if i < 0:
            return 0
        return (poly >> (self.bits*i)) & ((1 << self.bits)-1)

    def bounded(self, cost, multiplicity):
        """Entry r allows at most r positive-weight parts. The unique zero-weight part fills the remaining positions."""
        a = [1]*(multiplicity+1)
        k = 1
        while (w := cost(k)) <= self.limit:
            for i in range(1,len(a)):
                a[i] += (a[i-1] << (w*self.bits)) & self.mask
            k += 1
        return a

    def unlimited(self, cost):
        """Allow arbitrary multiplicities for each weight, expanding the multiplicities in binary."""
        a = k = 1
        while (s := cost(k)) <= self.limit:
            while s <= self.limit:
                a += (a << (s*self.bits)) & self.mask
                s *= 2
            k += 1
        return a


@lru_cache(maxsize=128)
def triangular(k, h):
    """Count partitions with ∑j≤k and ∑C(j,2)=h for j≥2. Fill the remainder with ones."""
    a = [1]+[0]*h
    for j in range(2,2+isqrt(2*h)):
        b = j*(j-1)//2
        for i in range(b,h+1):
            a[i] += a[i-b]
    if 2*h <= k:
        return a[h]
    # Start with h copies of 2. Replacing C(j,2) twos by one j reduces the sum by j(j−2).
    # If the total reduction is < 2h−k then the sum still exceeds k, and the loss from parts j≥3 is at most the reduction, hence < h.
    # Twos can therefore bring the loss to h. Subtract exactly the following partitions.
    excess = 2*h-k
    bad = [1]+[0]*(excess-1)
    for j in range(3,2+isqrt(excess)):
        b = j*(j-2)
        for i in range(b,excess):
            bad[i] += bad[i-b]
    return a[h]-sum(bad)


@lru_cache(maxsize=12)
def small_integer(k):
    """For k<12 partition 2k to count half-integer solutions directly."""
    out = Counter()

    def visit(p, cap, parts, score):
        if not p:
            out[score] += 1
            return
        for b in range(1,min(cap,p)+1):
            visit(p-b, b, parts+(b,), score+sum(b*c//4 for c in parts))
    visit(2*k, 2*k, (), 0)
    return out


def _half_polynomial(loss):
    """Entry L+1 is J(L). Combine odd and even numerators by v so the even-integer factor is applied only once to the series."""
    limit = loss+1
    vmax = 1+isqrt(limit)
    s = Series(limit, 4, (vmax*(vmax+2)).bit_length())
    even = s.bounded(lambda j: 2*j*(2*j-1), 2*vmax)
    odd = s.bounded(lambda j: 2*j*(2*j+1), 2*vmax)
    poly = 0
    for v in range(1, vmax+1):
        layer = 0
        for r in range(2*v+1):
            u = 2*v-r
            w = (v-1)**2+r*u
            if w <= limit:
                cut = s.mask >> (s.bits*w)
                prod = ((even[r] & cut)*(odd[u] & cut)) & cut
                layer += prod << (s.bits*w)
        # Odd integers may repeat with weight 2v-1+4a². Expand their multiplicities in binary.
        for a in range(1+isqrt(limit//4)):
            w = 4*a*a+2*v-1
            if w > limit:
                break
            while w <= limit:
                layer += (layer << (s.bits*w)) & s.mask
                w *= 2
        poly += layer
    poly = (poly*s.unlimited(lambda j: 4*j*(j+1))) & s.mask
    return s, poly


def half_series(loss):
    """Return J(-1) through J(loss) for plateau analysis and the offline pages."""
    if loss < -1:
        return ()
    s, poly = _half_polynomial(loss)
    return tuple(s.coeff(poly, i) for i in range(loss+2))


@lru_cache(maxsize=128)
def half_part(loss):
    """For integral g(M)=k≥12 count solutions with at least one nonintegral entry. Here loss=k(k-2)-2M."""
    if loss < -1:
        return 0
    s, poly = _half_polynomial(loss)
    return s.coeff(poly, loss+1)


@lru_cache(maxsize=128)
def sqrt2_count(j, h):
    """Count on the 1/√2 lattice before accounting for the separate denominator-8 exception."""
    s = Series(h, 2)
    even = s.unlimited(lambda k: k*(k+1))
    odd = s.bounded(lambda k: k*k, 2*isqrt(h)+2)
    return sum(s.coeff(odd[o]*even,h-H(2,o)) for o in range(j,len(odd),2)
               if H(2,o) <= h)


def profiles(d, h, j):
    """Enumerate the multiplicities of nonzero residues. Keep only profiles of base loss ≤ h with the required residue.

    Write E=2dh-j(d-j). Represent residue a by the least numerator a. Its negative contribution
    plus the within-class cross terms is q[a]*k²-c[a]*k. All cross terms between classes are nonnegative.
    """
    q = [a*a%d for a in range(d)]
    c = [a*(d-a)+q[a] for a in range(d)]
    capacity = [0]*(d+1)
    for a in reversed(range(1,d)):
        capacity[a] = capacity[a+1]+c[a]**2//(4*q[a])

    def visit(a, counts, rem, residue):
        if a == d:
            if residue%d == j and rem >= 0:
                if rem%(2*d):
                    raise ArithmeticError("The loss is not an integer")
                yield counts, rem//(2*d)
            return
        b = c[a]-2*sum(n*(a*i%d) for i,n in enumerate(counts,1))
        disc = b*b+4*q[a]*(rem+capacity[a+1])
        if disc < 0:
            return
        last = (b+isqrt(disc))//(2*q[a])
        start, step = ((residue-j)%d, d) if a == d-1 else (0,1)
        for k in range(start,last+1,step):
            left = rem+k*(b-q[a]*k)
            if left+capacity[a+1] >= 0:
                yield from visit(a+1,counts+(k,),left,residue+a*k)
    yield from visit(1, (), 2*d*h-j*(d-j), 0)


def stable_series(d,j,h):
    """For fixed d,j count solutions for all lattice deficits from −2 to h. Group by first-half multiplicities, summing the second-half series before multiplication."""
    if h < -2 or d not in (3,5,6,7) or j not in range(d):
        raise ValueError((d,j,h))
    # Generate profiles in lexicographic order of residue multiplicities. The least deficit per profile is h-r. Shift by two places.
    nrows = sum(1 for _ in profiles(d,h,j))
    if not nrows:
        return [0]*(h+3)
    s = Series(h+2, d, nrows.bit_length())
    base = s.unlimited(lambda k:d*k*(k+1)//2)
    split = (d-1)//2
    tables = {}

    def factor(a,n):
        if a not in tables or len(tables[a]) <= n:
            tables[a] = s.bounded(lambda k:a*k+d*k*(k-1)//2,2*n)
        return tables[a][n]

    # Multiply once for each repeated second-half multiplicity pattern. Each coefficient sums at most nrows individual contributions.
    @lru_cache(maxsize=8192)
    def right(key):
        if not key:
            return 1
        return (right(key[1:])*factor(d-len(key),key[0])) & s.mask

    total = 0
    for prefix,rows in groupby(profiles(d,h,j),lambda row:row[0][:split]):
        part = 0
        for counts,r in rows:
            part += (right(counts[split:])<<((h+2-r)*s.bits))&s.mask
        if part:
            for a,n in enumerate(prefix,1):
                if n:
                    part = (part*factor(a,n))&s.mask
            total += part
    right.cache_clear()
    total = (total*base)&s.mask
    return [s.coeff(total,i) for i in range(h+3)]


@lru_cache(maxsize=256)
def stable(d, j, h):
    """For d∈{3,5,6,7} and fixed base residues, lifts of different classes contribute independently to the loss."""
    # Use grouped multiplication for moderate h. For large h truncate row by row to keep long polynomials out of the cache.
    if 25 < h <= (90 if d == 7 else 270):
        return stable_series(d,j,h)[-1]
    s = Series(h+2, d)
    base = s.unlimited(lambda k: d*k*(k+1)//2)
    tables = {}
    total = 0
    for counts, rem in profiles(d,h,j):
        if rem == 0:
            total += 1
            continue
        poly = base
        mask = (1 << ((rem+1)*s.bits))-1
        for a, n in enumerate(counts,1):
            if n:
                if a not in tables or len(tables[a]) <= n:
                    tables[a] = s.bounded(lambda k: a*k+d*k*(k-1)//2, 2*n)
                poly = (poly*tables[a][n]) & mask
        total += s.coeff(poly, rem)
    return total


def count(m, result=None):
    """Return N(m). If supplied, result must be the output of prices.query(m) for the same m."""
    _, end, cost, reps = result or query(m)
    unit = grid(cost)
    if unit is None:
        if m < end:
            return 0
        f, _ = reps[0]
        if len(cost) > 1 or f.main[1] == 105:
            return 1
        d = f.main[1]
        if d == 36:
            return 2 if (8,36) in f.tail else 1
        if d == 12:
            return 2 if f.tail.count((4,12)) == 1 else 1
        if d == 80:
            if (10,80) not in f.tail:
                return 1
            return 4 if f.tail.count((16,80)) == 2 else 2
        if d == 150:
            return 2
        raise ArithmeticError("Unrecognized positive-offset plateau")
    d,p = unit
    h = H(d,p)-m
    if d == 1:
        if p < 12:
            return small_integer(p)[m]
        return triangular(p,h)+half_part(2*h-p)
    if d == 2:
        extra = 2 if p >= 20 and p%4 == 0 and m == H(2,p-1)+3 else 0
        return sqrt2_count(p%2,h)+extra
    return stable(d,p%d,h)+2*(m==17)+(m==31)
