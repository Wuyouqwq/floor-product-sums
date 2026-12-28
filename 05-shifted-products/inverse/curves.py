"""Piecewise formula in the original units for a fixed positive target M.

Use Python 3.10+ with no additional packages.  See queries.md.  All comparisons
and root isolations are exact. Decimal approximations are only for display.
"""

import argparse
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cmp_to_key
from itertools import combinations
from math import gcd

from sharp.all_paths import early, equation, point
from sharp.count_below import C, ZERO, add, diff, mul, row, shift
from sharp.longest import longest


def tests(M):
    """All prices for the lower envelope, not all single-point witnesses."""
    if type(M) is not int or M < 1:
        raise ValueError('M must be a positive integer.')
    if M > 66:
        return early(M)
    k = row(M)
    ones = (1, k, 'P', k+1)

    def I(d, p, n):
        return d, p, 'I', n

    def L(p, n):
        return 0, p, 'L', n

    extras = {
        2: [L(8, 8)], 4: [I(2, 5, 3)], 7: [I(3, 8, 4), L(24, 24)],
        8: [L(24, 16), I(2, 7, 5)], 9: [I(2, 7, 4)],
        11: [L(32, 24)], 12: [I(2, 8, 5)], 16: [I(2, 9, 5)],
        17: [L(48, 36)], 18: [I(3, 12, 6)],
        22: [I(3, 13, 5), I(2, 11, 7)], 23: [I(2, 11, 7)],
        24: [I(2, 11, 7)], 25: [I(2, 11, 6)], 29: [I(2, 12, 7)],
        30: [I(2, 12, 7)], 31: [L(80, 48)],
        37: [(4, 19, 'B2', 0), (1, 9, 'a', 0)],
        38: [I(6, 24, 6), I(3, 17, 9)],
        39: [I(3, 17, 7), I(2, 14, 9)], 40: [I(3, 17, 7), I(2, 14, 9)],
        41: [I(2, 14, 8)], 42: [I(2, 14, 8)], 46: [I(2, 15, 9)],
        47: [I(2, 15, 9)], 48: [I(2, 15, 9)], 49: [I(2, 15, 8)],
        50: [I(3, 19, 9)], 51: [I(3, 19, 7)], 56: [I(2, 16, 9)],
        57: [I(3, 20, 8)], 58: [(3, 20, 'B2', 0)],
    }
    return (ones, *extras.get(M, ()))


def mixed_counts(p, w):
    s = int(w[1])
    if w[0] == 'A':
        v = int(s <= 4)
        m, h = (p-3*s-v)//2, s
    else:
        assert w[0] == 'E'
        v = int('+' in w)
        m, h = s, (p-3*s-2*v)//5
    return m, h, v


def formula(test):
    """A short expression in the original units. No numerical substitution."""
    d, p, w, n = test
    if w == 'P':
        return f'{p+1}√(1−c)'
    if w == 'L':
        return f'√({p}−{n}c)'
    if w == 'I':
        if d*n == p:
            return f'{n}√({d}−c)'
        return f'({p}−{n}c)/√({d}−c)'
    if w == 'X':
        return ('(7(3−c)(5−c) + 4(3−c)(7−c) + (5−c)(7−c))'
                '/√((3−c)(5−c)(7−c))')
    if w == 'G':
        return (f'{(p-9)//3}√(3−c) + ((1−c)(2−c) + 2(1−c)(3−c) + (2−c)(3−c))'
                '/√((1−c)(2−c)(3−c))')
    if w in ('a', 'b', 'T', 'V'):
        a, tail = {'a': (2, '2√(2−c)'), 'b': (4, '(7−3c)/√(2−c)'),
                   'T': (5, '(13−3c)/√(5−c)'), 'V': (8, '4√(5−c)')}[w]
        return f'{p-a}√(1−c) + {tail}'
    s = int(w[1])
    if w[0] in 'BD':
        j = 1 if w[0] == 'B' else 2
        m = (p-(d-1)*s-j)//d
        return (f'({m*d+s*(d-1)}−{m+s}c)/√({d}−c)'
                f' + {j if j == 2 else ""}(1−c)√({d}−c)/({d-1}−c)')
    m, h, v = mixed_counts(p, w)
    tail = f'({5*h+2}−{h+1}c)/√(5−c)' if v else f'{h}√(5−c)'
    return (f'{m}√(2−c) + ' if m else '') + tail


def primitive(P):
    d = gcd(*P)
    if not d:
        return ZERO
    return tuple(x//d for x in P)


def common(P, Q):
    """Primitive polynomial gcd up to sign, using integer pseudo-remainders."""
    while Q != ZERO:
        while len(P) >= len(Q) and P != ZERO:
            lead = (0,)*(len(P)-len(Q)) + Q
            P = primitive(add(mul(Q[-1], P), mul(-P[-1], lead)))
        P, Q = Q, P
    return primitive(P)


def squarefree(P):
    D = common(P, tuple(i*P[i] for i in range(1, len(P))))
    if len(D) == 1:
        return primitive(P)
    out = [0]*(1+len(P)-len(D))
    while len(P) >= len(D):
        t, rem = divmod(P[-1], D[-1])
        assert not rem
        out[len(P)-len(D)] = t
        P = add(P, (0,)*(len(P)-len(D)) + mul(-t, D))
    assert P == ZERO
    return primitive(out)


def sign(P, t):
    """Sign at t, clearing the positive denominator."""
    v, power = P[-1], 1
    for x in reversed(P[:-1]):
        power *= t.denominator
        v = v*t.numerator + x*power
    return (v > 0)-(v < 0)


@dataclass
class Root:
    # A unique simple root in (lo,hi), or an exact singleton.
    poly: tuple
    lo: F
    hi: F

    def narrow(self):
        if self.lo == self.hi:
            return
        mid = (self.lo+self.hi)/2
        t = sign(self.poly, mid)
        if t == 0:
            self.lo = self.hi = mid
        elif sign(self.poly, self.lo) == t:
            self.lo = mid
        else:
            self.hi = mid

    def order(self, other):
        """Separate roots, merging coincident ones by an exact gcd test."""
        if self.hi < other.lo:
            return -1
        if other.hi < self.lo:
            return 1
        D = common(self.poly, other.poly)
        l, r = max(self.lo, other.lo), min(self.hi, other.hi)
        if len(D) > 1 and sign(D, l)*sign(D, r) <= 0:
            return 0
        while self.hi >= other.lo and other.hi >= self.lo:
            self.narrow()
            other.narrow()
        return -1 if self.hi < other.lo else 1

    def refine(self, digits):
        while (self.hi-self.lo)*10**(digits+2) > self.lo:
            self.narrow()
        small = self.lo.limit_denominator(10**6)
        if self.lo <= small <= self.hi and not sign(self.poly, small):
            self.lo = self.hi = small

    def display(self, digits):
        self.refine(digits)
        if self.lo == self.hi:
            return '= ' + str(self.lo)
        with localcontext() as ctx:
            ctx.prec = digits
            val = Decimal(self.lo.numerator)/self.lo.denominator
            return '≈ ' + str(val)


def isolate(P):
    """Descartes subdivision on (0,1), ignoring roots at either endpoint."""
    if len(P) < 2:
        return
    P = squarefree(P)
    cells = [(0, 1)]
    while cells:
        l, den = cells.pop()
        v = shift(P, l, l+1, den)
        nonzero = [x for x in v if x]
        changes = sum(a*b < 0 for a, b in zip(nonzero, nonzero[1:]))
        if changes == 0:
            continue
        if changes == 1 and v[0] and v[-1] and l and l+1 < den:
            yield Root(P, F(l, den), F(l+1, den))
            continue
        mid = F(2*l+1, 2*den)
        if sign(P, mid) == 0:
            yield Root(P, mid, mid)
        cells.extend(((2*l, 2*den), (2*l+1, 2*den)))


def cuts(tests):
    """A finite list containing every possible price switch, in exact order."""
    roots = []
    for x, y in combinations(tests, 2):
        P = equation(x, y)
        if P == ZERO:
            # A conjugate can agree identically. A non-identical equality
            # would then require the rational part of the difference to vanish.
            P = diff(x, y)[0]
        roots.extend(isolate(P))
    roots.sort(key=cmp_to_key(Root.order))
    result = []
    for t in roots:
        if not result or result[-1].order(t):
            result.append(t)
    return result


def minimum(offers, c):
    """One winning price at rational c."""
    return min(offers, key=cmp_to_key(lambda x, y:
               point(x, y, c.numerator, c.denominator)))


def pieces(M):
    """Return consecutive formulas and, between them, isolating intervals."""
    prices = tests(M)
    roots = cuts(prices)
    winners, changes = [], []
    left = F(0)
    for i in range(len(roots)+1):
        right = roots[i].lo if i < len(roots) else F(1)
        winner = minimum(prices, (left+right)/2)
        if not winners or winner != winners[-1]:
            if winners:
                changes.append(roots[i-1])
            winners.append(winner)
        if i < len(roots):
            left = roots[i].hi
    return winners, changes


def witness_lists(M, test):
    """Yield (score, ((coordinate, multiplicity), ...)) for an open piece.

    s_i = sqrt(i-c), u_i = i-c. See queries.md for the four isolated
    additions and the proof that scores stay constant up to each boundary.
    """
    d, p, w, _ = test
    if w == 'I':
        for counts in longest(d, p, M):
            items = [(i, m) for i, m in enumerate(counts, 1) if m]
            score = sum(C(m)*(i*i//d) for i, m in items)
            score += sum(m*n*(i*j//d) for (i, m), (j, n) in combinations(items, 2))
            yield score, tuple((f's{d}' if i == d else f'u{i}/s{d}', m)
                               for i, m in reversed(items))
        return
    if w == 'P':
        yield C(p+1), (('s1', p+1),)
        if M == 4:
            yield 4, (('2s1', 1), ('s1/2', 4))
        return
    if w == 'L':
        if M == 2:
            yield 2, (('√(2u1)', 1), ('√(u1/2)', 2))
        elif M == 7:
            yield 7, (('√(3u1/2)', 2), ('√(2u1/3)', 3))
        else:
            a, r, t = {8:(1,2,1), 11:(1,2,2), 17:(1,3,2), 31:(2,4,1)}[M]
            h = f'√(({2*a+t}−{a+t}c)/{r})'
            yield M, (('u2/'+h, a), (h, r), ('u1/'+h, t))
        return
    if w == 'X':
        yield 213, (('√(u3·u5/u7)', 7), ('√(u3·u7/u5)', 4), ('√(u5·u7/u3)', 1))
    elif w == 'G':
        yield M, (('s3', (p-9)//3), ('s1·s2/s3', 1), ('s1·s3/s2', 2), ('s2·s3/s1', 1))
    elif d == 1:
        take, tail = {'a': (2, (('s2', 2),)), 'b': (4, (('s2', 2), ('u3/s2', 1))),
                      'T': (5, (('s5', 2), ('u3/s5', 1))), 'V': (8, (('s5', 4),))}[w]
        yield M, (('s1', p-take), *tail)
    elif w[0] in 'BD':
        s, j = int(w[1]), 1 if w[0] == 'B' else 2
        m = (p-(d-1)*s-j)//d
        score = d*C(m)+((d-1)*s+j)*m+(d-2)*C(s)+j*s
        yield score, ((f's{d}', m), (f'u{d-1}/s{d}', s), (f'u1·s{d}/u{d-1}', j))
    else:
        m, h, v = mixed_counts(p, w)
        score = 2*C(m)+5*C(h)+3*m*h+v*(m+2*h)
        yield score, tuple((item, n) for item, n in [('s2', m), ('s5', h), ('u2/s5', v)] if n)


def lists_at(M, previous, following=None):
    """Every minimizer on one open piece, or at the specified switch."""
    out = list(witness_lists(M, previous))
    if following is not None:
        out.extend(witness_lists(M, following))
        if following[2] == 'P':
            if M == 11:
                out.append((11, (('2s1', 2), ('s1/2', 4))))
            if M in (22, 46, 79):
                out.extend(witness_lists(M, (1, row(M), 'a', 0)))
    return sorted(out)


def show_lists(lists):
    for total, blocks in lists:
        entries = ', '.join(f'{name} (×{m})' if m != 1 else name for name, m in blocks if m)
        print(f'    Score {total}    {entries}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('M', type=int, help='positive integer target')
    parser.add_argument('--digits', default=14, type=int, help='significant digits')
    parser.add_argument('--exact', action='store_true', help='also give rational isolating intervals')
    parser.add_argument('--ties', action='store_true', help='give all minimizers and scores on every piece and switch')
    args = parser.parse_args()
    if args.M <= 0 or args.digits < 1:
        parser.error('M and --digits must be positive integers.')
    prices, boundaries = pieces(args.M)
    print(f'M = {args.M}, 0 < c < 1, pieces = {len(prices)}')
    if args.ties:
        print('Original units with ui = i−c and si = √(i−c).')
    ends = ['0', *(f'r{i+1}' for i in range(len(boundaries))), '1']
    for i, x in enumerate(prices):
        print(f'  {ends[i]} < c < {ends[i+1]}    {formula(x)}')
        if args.ties:
            show_lists(lists_at(args.M, x))
    if boundaries:
        print('At each boundary the adjacent expressions agree.')
        for i, r in enumerate(boundaries, 1):
            print(f'  r{i} {r.display(args.digits)}')
            if args.exact and r.lo != r.hi:
                print(f'    {r.lo} < r{i} < {r.hi}')
            if args.ties:
                show_lists(lists_at(args.M, prices[i-1], prices[i]))


if __name__ == '__main__':
    main()
