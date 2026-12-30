"""First targets attaining the three positive-shift multiplicity bounds.

Run python -B records.py in inverse/. See sharp/first-records.md for the
reduction and the coverage of the finite searches. Uses only integers and
rational intervals. The reported decimal shifts are for display.
"""
from array import array
from dataclasses import dataclass
from math import isqrt

from by_length import index
from curves import C, lists_at, pieces, row, tests


@dataclass(frozen=True)
class Case:
    d: int
    e: int
    U: int
    H: int
    b: int
    z: int
    h: int

    def target(self, R):
        return self.d*C(R) + self.U*R + self.b

    @property
    def offset(self):
        return 2*self.U - self.d

    @property
    def discriminant(self):
        return self.offset**2 + 8*self.d*(self.z-self.b)

    def prices(self, R, S, u):
        G = 0 if self.h or not self.z else self.z+2
        return ((self.d, self.d*R+self.U, 'I', R+self.U-self.H),
                (self.e, self.e*S+u, 'I', S+u-G))


ELEVEN = (Case(6, 3, 5, 0, -2, 1, 1),
          Case(6, 5, 5, 0, -2, 2, 1),
          Case(7, 6, 5, 0, -2, 3, 1))
EIGHT = Case(7, 6, 9, 4, 1, 3, 1)
SIX = tuple(Case(7, e, 10, 4, 1, z, 0)
            for e, top in ((2, 0), (3, 0), (5, 1), (6, 2))
            for z in range(top+1))
UNITS = {14: (15, 4), 18: (17, 4), 21: (55, 12), 30: (11, 2),
         35: (6, 1), 42: (13, 2)}


def scale(d, e, Pmax):
    """Choose a power minimizing the upper bound for |x|."""
    a, b = UNITS[d*e]
    A, B = 1, 0

    def size(A, B):
        return max(2*d*B, Pmax//(2*A-1))

    while True:
        X, Y = a*A+d*e*b*B, b*A+a*B
        if size(X, Y) >= size(A, B):
            return A, B
        A, B = X, Y


def factors(D, size, residue, step):
    """Distinct prime factors of |x²-D| at the required residues, ignoring zero."""
    values = array('Q', (abs(x*x-D) for x in range(size+1)))
    primes = {}

    def keep(j, p):
        if (j-residue) % step == 0 or (j+residue) % step == 0:
            primes.setdefault(j, []).append(p)

    for x, n in enumerate(values):
        if n <= 1:
            continue
        p = 2
        while n > 1:
            if x*x <= 2*D:
                while p*p <= n and n % p:
                    p += 1
                if p*p > n:
                    p = n
            else:
                # Any remaining prime <= x would have occurred at x-p.
                # If x-p is a zero, the other residue or an earlier one works.
                p = n
            keep(x, p)
            while n % p == 0:
                n //= p
            for a in {x % p, (-x) % p}:
                start = x+1+(a-x-1) % p
                for j in range(start, size+1, p):
                    v = values[j]
                    if not v:
                        continue
                    keep(j, p)
                    while v % p == 0:
                        v //= p
                    values[j] = v
    return primes


def divisors(n, primes):
    result = [1]
    for p in primes:
        width = len(result)
        while n % p == 0:
            n //= p
            result.extend([t*p for t in result[-width:]])
    if n != 1:
        raise ArithmeticError("Incomplete factorization")
    return result


def differences(N, primes, ymax):
    """All y,Z > 0 with y <= ymax and y²-Z² = 4N."""
    if not N:
        for y in range(1, ymax+1):
            yield y, y
        return
    for r in divisors(abs(N), (*primes, 2, 3, 5, 7)):
        t = N//r
        if 0 < r+t <= ymax and (N < 0 or r < t):
            yield r+t, abs(t-r)


def matches(case, limit):
    """Yield (M,R,S,u) satisfying the matched equations and necessary price bounds."""
    d, e, a, D = case.d, case.e, case.offset, case.discriminant
    Pmax = isqrt(8*d*(limit-case.b)+a*a)
    A, B = scale(d, e, Pmax)
    lo, hi = -2*d*B, Pmax//(2*A-1)
    step = d if B % 2 else 2*d
    table = factors(D, max(-lo, hi), A*a, step)
    for x in range(lo+(A*a-lo) % step, hi+1, step):
        N, rem = divmod(e*(x*x-D), 4*d)
        if rem:
            continue
        for y, Z in differences(N, table.get(abs(x), ()), hi+2*A):
            P = A*x + d*B*y
            if P > Pmax or P <= 0 or (P-a) % (2*d):
                continue
            Y = e*B*x + A*y
            if (Y-Z) % (2*e) or (Z-e) % 2:
                continue
            R = (P-a)//(2*d)
            S = (Y-Z)//(2*e) + case.h
            u = (Z+e)//2 - e*case.h
            M = case.target(R)
            if M <= C(1000) or u < 13 or S <= case.h:
                continue
            if M != e*C(S) + u*S + case.z - case.h*u:
                raise ArithmeticError("Mismatched targets")
            (_, p, _, n), (_, q, _, m) = case.prices(R, S, u)
            if e*p*p >= d*q*q or q != index(e, M):
                continue
            t = 100*row(M)
            if (p*t-191*n)**2*(e*t-191) > (q*t-191*m)**2*(d*t-191):
                yield M, R, S, u


def switches(case, limit):
    for M, R, S, u in matches(case, limit):
        x, y = case.prices(R, S, u)
        offers = tests(M)
        if x not in offers or y not in offers:
            continue
        # If any lower label already beats x at zero, x never wins.
        d, p, _, _ = x
        if any(i < d and ((w == 'I' and q*q*d < p*p*i) or
                          (w == 'P' and (q+1)**2*d < p*p))
               for i, q, w, _ in offers):
            continue
        winners, changes = pieces(M)
        for j, pair in enumerate(zip(winners, winners[1:])):
            if pair == (x, y):
                hits = lists_at(M, x, y)
                yield M, R, S, u, changes[j], len(hits), sum(t == M for t, _ in hits)


def other_endpoints(limit):
    """A pure or noninteger second price at a sixfold right endpoint."""
    def nearby(m):
        p = isqrt(m)
        return min(m-p*p, (p+1)**2-m)

    case = SIX[0]
    for R in range(1, isqrt(2*limit//7)+1):
        M = case.target(R)
        if not C(1000) < M <= limit:
            continue
        if not any(nearby(8*e*M) <= 24*e for e in (1, 2, 3, 5, 6)):
            continue
        if M != C(row(M)+1) and all(w in ('I', 'P') for _, _, w, _ in tests(M)):
            continue
        winners, _ = pieces(M)
        if winners[0][0] == 7 and winners[1][2] != 'I':
            hits = lists_at(M, *winners[:2])
            if len(hits) == 6 and all(t == M for t, _ in hits):
                yield M


def verify():
    for name, cases, limit, counts in (
        ('Eleven, 6 to 3', ELEVEN[:1], 2254595376659, (11, 6)),
        ('Eleven, 6 to 5', ELEVEN[1:2], 81130449746026579, (11, 6)),
        ('Eleven, 7 to 6', ELEVEN[2:], 1383768491788584540, (11, 7)),
        ('Eight exact', (EIGHT,), 4356482679491024543660, (10, 8)),
        ('Six at a jump', SIX, 115649366528476, (6, 6)),
    ):
        results = [hit for case in cases for hit in switches(case, limit)]
        if len(results) != 1 or results[0][0] != limit or results[0][-2:] != counts:
            raise ArithmeticError((name, results))
        if cases == SIX and list(other_endpoints(limit)):
            raise ArithmeticError("Unexpected noninteger switch")
        M, R, S, u, root, A, E = results[0]
        print(f'{name}   M = {M}   (R,S,u) = {R,S,u}   c {root.display(14)}   (A,E) = {A,E}')


if __name__ == '__main__':
    verify()
