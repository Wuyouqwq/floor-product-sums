"""Compute the minimum sum g(M) for Φ(x)≥M using 52 families and the special case M=213. All arithmetic is exact. No large precomputed table is needed.

A plateau [L,R] is a maximal integer interval on which g is constant. An exact optimizer satisfies T(x)=g(M) and Φ(x)=M.
Up to permutation and zeros, N(M) counts all exact optimizers and K₃(M) counts those with at most three distinct positive values. Entries are displayed as multiplicity × value.

To compare N(M) and K₃(M) for three targets, run
python -B -X utf8 -m math_ai.theory.prices 38 2713 58324 --count --three
from the lab directory.

For M=38 exact optimizers exist and all have four distinct positive values. For M=58324 there is no exact optimizer.
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import isqrt

Part = tuple[int, int]  # (p,d) represents p/√d


def pair(x: Part, y: Part) -> int:
    return isqrt((x[0]*y[0])**2 // (x[1]*y[1]))


@lru_cache(maxsize=64)
def reduce_root(d):
    """Return (k,s) with d=k²s and s squarefree. Used only for a finite set of small denominators."""
    for k in range(isqrt(d), 0, -1):
        if d % (k*k) == 0:
            return k, d//(k*k)
    raise ValueError(d)


def price(parts):
    """Collect terms by square class to obtain ∑ c_s√s."""
    terms = Counter()
    for (p, d), count in parts:
        if count:
            k, s = reduce_root(d)
            terms[s] += Fraction(p*count, k*s)
    return tuple((s, c) for s, c in sorted(terms.items()) if c)


def compare(u, v):
    """Compare exactly. Distinct squarefree radicals are linearly independent over the rationals, so unequal sums eventually have disjoint intervals."""
    if u == v:
        return 0
    diff = dict(u)
    for s, c in v:
        diff[s] = diff.get(s, 0)-c
    scale = 10**12
    while True:
        low = high = 0
        for s, c in diff.items():
            if c:
                n = isqrt(s*(scale*c.numerator)**2//(c.denominator**2))
                if c > 0:
                    low += n
                    high += n+1
                else:
                    low -= n+1
                    high -= n
        if low > 0 or high < 0:
            return 1 if low > 0 else -1
        scale *= scale


def label(t):
    def term(s, c):
        if s == 1:
            return str(c)
        p = c*s
        if c.denominator == 1:
            return (str(c) if c != 1 else '') + f"√{s}"
        if p.denominator == 1:
            return f"{p}/√{s}"
        return f"{c.numerator if c.numerator != 1 else ''}√{s}/{c.denominator}"
    return " + ".join(term(*x) for x in t) or "0"


@dataclass(frozen=True)
class Family:
    main: Part
    tail: tuple[Part, ...]
    a: int
    b: int
    c: int

    @classmethod
    def make(cls, main, tail):
        tail = tuple(sorted(tail, reverse=True))
        return cls(main, tail, pair(main, main), sum(pair(main, t) for t in tail),
                   sum(pair(t, u) for t, u in combinations(tail, 2)))

    def score(self, n):
        return self.a*n*(n-1)//2+self.b*n+self.c

    def parts(self, n):
        return [(self.main, n), *Counter(self.tail).items()]

    def cost(self, n):
        return price(self.parts(n))

    def need(self, m):
        """Find the least nonnegative repetition count giving Φ≥M. Return None if a constant construction is infeasible."""
        if self.c >= m:
            return 0
        if not self.a:
            return None
        t = self.a-2*self.b
        n = (t+isqrt(t*t+8*self.a*(m-self.c)))//(2*self.a)
        return n + int(self.score(n) < m)


def recipes():
    """List candidate families. Each has fixed remaining entries and a positive value that may be repeated n times."""
    def same(p, d, *q):
        return Family.make((p, d), ((x, d) for x in q))

    yield same(1, 1)
    yield same(2, 2)
    yield same(2, 2, 1)
    for k, extra in [(3, True), (4, True), (5, False), (6, False)]:
        yield Family.make((2, 2), [(5, 5)]*k + [(2, 5)]*extra)
    for j in range(3):
        yield same(3, 3, *([j] if j else []))
    for k in (1, 2, 3):
        yield same(6, 12, *([4]*k), 3)
    for k in (2, 3, 4, 5):
        yield same(12, 36, *([9]*k), 8 if k%2 else 4)
    for j in range(1, 5):
        yield same(5, 5, j)
    yield same(5, 5, 3, 2)
    for k in (2, 3, 4, 5):
        yield same(20, 80, *([16]*k), 5)
        if k != 3:
            yield same(20, 80, *([16]*k), 10)
    for k in (3, 4):
        for extra in (0, 1):
            yield Family.make((5, 5), [(2, 2)]*k+[(2, 5)]*extra)
    for tail in [(3,2), (4,3), (3,3,2), (4,3,2), (4,3,3), (4,3,3,2)]:
        yield same(6, 6, *tail)
    for tail in [(3,3), (4,4), (3,3,3), (4,4,2), (5,3,3), (4,4,4), (4,4,4,2)]:
        yield same(7, 7, *tail)
    # Six families omitted from the earlier table. The first five have main term √6 and the last has √3.
    for k in range(3, 8):
        yield same(30, 150, *([25]*k), 12)
    yield Family.make((3, 3), [(z, 6) for z in (2, 3, 3, 6)])
    # The isolated construction for M=213 uses a placeholder 0, omitted from the actual vector.
    yield same(0, 105, *([15]*7+[21]*4+[35]))


FAMILIES = tuple(recipes())


def query(m, families=FAMILIES):
    """Return (L, R, g(M), [(family, repetition count), ...]), listing only representatives with Φ=R."""
    if type(m) is not int or m < 1:
        raise ValueError("Enter a positive integer")
    offers = []
    best = None
    for f in families:
        n = f.need(m)
        if n is None:
            continue
        u = f.cost(n)
        offers.append((f, n, u))
        if best is None or compare(u, best) < 0:
            best = u
    end = max(f.score(n) for f, n, u in offers if u == best)
    reps = [(f, n) for f, n, u in offers if u == best and f.score(n) == end]
    prev = 0
    for f, n, _ in offers:
        # Find the largest Φ for T<g(M). In every nonconstant family T increases strictly with n.
        n -= 1
        while n >= 0 and compare(f.cost(n), best) >= 0:
            n -= 1
        if n >= 0:
            prev = max(prev, f.score(n))
    for f in families:
        if not f.a and f.c < m and compare(f.cost(0), best) < 0:
            prev = max(prev, f.c)
    if not prev < m <= end:
        raise ArithmeticError("Target M is outside the computed plateau [L,R]")
    return prev+1, end, best, reps


def H(d, p):
    """Write p=dn+r. Compute Φ for n copies of √d and one copy of r/√d."""
    n, r = divmod(p, d)
    return d*n*(n-1)//2+n*r


def grid(cost):
    """Return (d,p) for a zero-offset lattice and None otherwise."""
    if len(cost) == 1:
        d, c = cost[0]
        if d in (1, 2, 3, 5, 6, 7) and (d*c).denominator == 1:
            return d, int(d*c)
    return None


def representative(reps):
    f, n = reps[0]
    return [(j,d,r) for (j,d),r in f.parts(n) if r]


def witness(m, result=None, minimize_peak=False):
    """Return an exact optimizer, or None if none exists. The triple (j,d,n) denotes n copies of j/√d."""
    _, end, cost, reps = result or query(m)

    def pack(d, *parts):
        counts = Counter()
        for j, n in parts:
            if j and n:
                if n < 0:
                    raise ArithmeticError("Insufficient numerators")
                counts[j] += n
        return [(j,d,n) for j,n in sorted(counts.items(), reverse=True)]

    if m == 8:
        return pack(6, (4,1), (3,2), (2,1))
    if m == 17:
        return pack(12, (6,1), (4,3), (3,2))
    if m == 31:
        return pack(20, (8,2), (5,4), (4,1))
    unit = grid(cost)
    if unit is None:
        # Among mixed radicals only the construction with six copies of √5 can cover two consecutive targets.
        return representative(reps) if m == end else None
    d, p = unit
    n, r = divmod(p, d)
    h = H(d,p)-m
    if d == 1:
        if 2*h <= p:
            return pack(1, (2,h), (1,p-2*h))
        return pack(4, (4,p-h-1), (2,2*h-p+1), (1,2))
    if h < 0:
        if m == end:
            return representative(reps)
        if d not in (6,7) or r or h != -1:
            raise ArithmeticError("Unlisted case of Φ>H(d,p) on a zero-offset lattice")
        return pack(d, (d,n-1), (3,1), (d-3,1))
    if d in (2,3):
        if d == 2:
            t = (1+isqrt(1+4*h))//2 if not r else isqrt(h)
            u = 2*t+r
            if H(2,u) == h and u <= p:
                return pack(2, (2,(p-u)//2), (1,u))
        elif minimize_peak:
            # For numerators at most 3, each pair of remaining entries with numerator 2 contributes 1 to Φ.
            for u in range(r, min(p,6+isqrt(36+24*h))+1, 3):
                z = H(3,u)-h
                if z < 0:
                    continue
                c = (1+isqrt(1+8*z))//2 if z else 0
                if c*(c-1) == 2*z and 2*c <= u:
                    return pack(3, (3,(p-u)//3), (2,c), (1,u-2*c))
        lo, hi = 0, n+1
        while hi-lo > 1:
            t = (lo+hi)//2
            if H(d,d*t+r) <= h:
                lo = t
            else:
                hi = t
        u = d*lo+r
        v = h-H(d,u)
        return pack(d, (1,u-v), (d+1,v), (d,n-lo-v))

    # For d=5,6,7 first construct the remaining entries with internal sum of floored products z, then add numerators 1 and d.
    lo, hi = -1, n
    while hi-lo > 1:
        t = (lo+hi)//2
        if H(d,d*t+r) < h:
            lo = t
        else:
            hi = t
    u = d*hi+r
    z = H(d,u)-h
    if z == 0:
        base = []
    elif z%2:
        base = [5,5] if d == 7 and z >= 3 else [3,3]
    else:
        base = [3,4] if d == 5 else [4,4]
    score = sum(a*b//d for i,a in enumerate(base) for b in base[:i])
    c = (z-score)//2
    return pack(d, (d,n-hi), (2,c), (1,u-sum(base)-2*c), *Counter(base).items())


def peak_witness(m):
    """Choose an exact optimizer that minimizes the largest coordinate."""
    return witness(m, minimize_peak=True)


def simple_witness(m, result=None):
    """For a positive integer M return an exact optimizer minimizing the number of distinct positive values, as (numerator, radicand, multiplicity) triples.

    For a zero-offset lattice the runtime depends mainly on the deficit h=H(d,p)−M. Some cases enumerate about √h terms.
    For the proof see the discussion of the minimum number of distinct positive values D(M).
    """
    info = result or query(m)
    _, end, cost, reps = info
    unit = grid(cost)
    if not unit:
        return representative(reps) if m == end else None
    d, p = unit
    n, j = divmod(p, d)
    h = H(d, p)-m

    def parts(*rows, unit=d):
        return [(x, unit, r) for x, r in rows if r and x]

    if h == 0:
        return parts((d, n), (j, 1))
    if d == 1:
        loss = 2*h-p
        if loss <= 0:
            return parts((2, h), (1, -loss))
        for b in range(3, 2+isqrt(2*h)):
            v, r = divmod(h, b*(b-1)//2)
            if not r:
                return parts((1, p-v*b), (b, v))
            v, r = divmod(loss, b*(b-2))
            if not r:
                return parts((2, (p-v*b)//2), (b, v))
        for v in range(1, 2+isqrt(loss+1)):
            q, r = divmod(loss-v*(v-2), 2*v)
            if not r and isqrt(1+4*q)**2 == 1+4*q:
                b = 2+isqrt(1+4*q)
                return parts((4, (p-v*b)//2), (b, 2*v), unit=4)
        q, r = divmod(h, 3)
        return parts((1, p-3*q-2*r), (2, r), (3, q))

    if d == 2 and p >= 20 and p%4 == 0 and m == H(2, p-1)+3:
        return parts((8, p//4-3), (3, 8), unit=8)
    if d == 6 and j == 3 and h == -1 and p == 15:
        return parts((2, 1), (3, 3), (4, 1))
    if j == 0 and h > 0 and h%d == 0:
        return parts((d, n-2*(h//d)), (2*d, h//d))

    w = 2*d*h-j*(d-j)
    for v in range(1, 2+d*d//4+isqrt(max(0, w))):
        if w%v:
            continue
        for a in range(1, d):
            if v*a%d != j:
                continue
            disc = d*d+4*(w//v-(v-1)*(a*a%d))
            if disc < 0:
                continue
            z = isqrt(disc)
            if z*z == disc:
                for t in (d-z, d+z):
                    if t > 0 and t%(2*d) == 2*a and t*v <= 2*p:
                        return parts((d, (p-t*v//2)//d), (t//2, v))
    if h < 0:
        return witness(m, info)
    lo, hi = 0, n+1
    while hi-lo > 1:
        a = (lo+hi)//2
        if H(d, d*a+j) <= h:
            lo = a
        else:
            hi = a
    u = d*lo+j
    v = h-H(d, u)
    return parts((d, n-lo-v), (d+1, v), (1, u-v))


def score_of(groups):
    """Compute Φ(x) from the multiplicities of the positive values without expanding them."""
    return sum(n*(n-1)//2*(j*j//d)
               +sum(n*r*pair((j,d),(k,e)) for k,e,r in groups[:i])
               for i,(j,d,n) in enumerate(groups))


def describe(groups):
    return ", ".join(f"{n} × {label(price([((p,d),1)]))}" for p,d,n in groups)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", nargs="+", type=int, help="one or more positive integer targets M")
    parser.add_argument("--json", action="store_true", help="write one JSON object per line")
    parser.add_argument("--count", action="store_true", help="count all exact optimizers N(M). This can be slow far from the right endpoint of the plateau")
    parser.add_argument("--three", action="store_true", help="compute K₃(M), the number of exact optimizers with at most three distinct positive values")
    parser.add_argument("--minmax", action="store_true", help="minimize the largest coordinate over exact optimizers")
    parser.add_argument("--kinds", action="store_true", help="find D(M), the minimum number of distinct positive values in an exact optimizer, and give a witness")
    parser.add_argument("--exceptions", action="store_true", help="minimize the number of exceptions, breaking ties by the number of distinct positive values. Exceptions are the positive entries left after removing all copies of a mode")
    parser.add_argument("--choices", action="store_true", help="list all exact optimizers with at most two distinct positive values and minimize exceptions for each bound from 1 to 4 on the number of distinct positive values")
    args = parser.parse_args()
    if any(m < 1 for m in args.scores):
        parser.error("Enter positive integer targets M. For M=0 the empty vector is feasible and g(0)=0.")
    for m in args.scores:
        info = query(m)
        start, end, cost, reps = info
        groups = representative(reps)
        exact = witness(m, info, args.minmax)
        if exact and (score_of(exact) != m or price([((j,d),n) for j,d,n in exact]) != cost):
            raise ArithmeticError("Exact optimizer failed verification")
        row = dict(target=m, start=start, end=end, budget=label(cost),
                   groups=groups, exact=exact)
        if args.minmax and exact:
            j, d, _ = max(exact, key=lambda a: Fraction(a[0]**2,a[1]))
            row["minmax"] = label(price([((j,d),1)]))
        if args.kinds:
            few = simple_witness(m, info)
            if few and (any(k < 1 for _,_,k in few) or score_of(few) != m or
                        price([((j,d),k) for j,d,k in few]) != cost):
                raise ArithmeticError("Exact optimizer with the fewest distinct positive values failed verification")
            row["fewest_kinds"] = len(few) if few else None
            row["simple"] = few
        if args.exceptions:
            if __package__:
                from .exceptions import exceptions, fewest_exceptions
            else:
                from exceptions import exceptions, fewest_exceptions
            sparse = fewest_exceptions(m, info)
            row["fewest_exceptions"] = exceptions(sparse) if sparse else None
            row["kinds_at_fewest_exceptions"] = len(sparse) if sparse else None
            row["sparse"] = sparse
        if args.choices:
            if __package__:
                from .choices import choices, exceptions
            else:
                from choices import choices, exceptions
            pairs, picks = choices(m,info)
            row["two_size_count"] = len(pairs)
            row["two_size_solutions"] = pairs
            row["by_kind_limit"] = [
                dict(limit=i, exceptions=exceptions(g) if g else None, groups=g)
                for i,g in enumerate(picks,1)]
        if args.three:
            if __package__:
                from .three_counts import three_count
            else:
                from three_counts import three_count
            row["three_size_count"] = three_count(m,info)
        if args.count:
            if __package__:
                from .counts import count
            else:
                from counts import count
            row["count"] = count(m, info)
        if args.json:
            print(json.dumps(row, ensure_ascii=False))
        else:
            print(f"Target M={m}, minimum sum g(M)={row['budget']}, plateau [L,R]=[{start},{end}].")
            if not exact:
                print(f"No exact optimizer exists. The unique optimizer with T(x)=g(M) and Φ(x)≥M has Φ(x)={end} and entries {describe(groups)}.")
            else:
                print(f"An exact optimizer with Φ(x)={m} has entries {describe(exact)}.")
                if "minmax" in row:
                    print(f"The minimum possible largest coordinate among exact optimizers is {row['minmax']}.")
            if args.kinds and few:
                print(f"The minimum number of distinct positive values is D(M)={len(few)}, attained by {describe(few)}.")
            if args.exceptions and sparse:
                print(f"The minimum number of exceptions is E(M)={exceptions(sparse)}. Among exact optimizers attaining it, the minimum number of distinct positive values is D_E(M)={len(sparse)}, attained by {describe(sparse)}.")
            if args.choices and exact:
                print(f"The number of exact optimizers with at most two distinct positive values is K₂(M)={len(pairs)}.")
                for i,g in enumerate(pairs,1):
                    print(f"  {i}. {describe(g)}.")
                for i,g in enumerate(picks,1):
                    if g:
                        print(f"For a bound of {i} on the number of distinct positive values, the minimum number of exceptions is {exceptions(g)}, attained by {describe(g)}.")
                    else:
                        print(f"No exact optimizer satisfies a bound of {i} on the number of distinct positive values.")
            if args.three:
                print(f"The number of exact optimizers with at most three distinct positive values is K₃(M)={row['three_size_count']}.")
            if args.count:
                print(f"The number of exact optimizers is N(M)={row['count']}.")


if __name__ == "__main__":
    main()
