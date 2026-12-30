"""Finite reductions in sharp/four-hits.md and sharp/four-hits-shifts.md.

Run with python -B four_hits.py from inverse. No downloaded tables.
"""

from math import gcd, isqrt

from compact import _digits, index
from curves import C, lists_at, pieces, row


PATTERNS = ((6, 5, 2), (6, 6, 3), (7, 5, 2))


def candidates(limit):
    for d, U, j in PATTERNS:
        R = 1
        while (M := d*C(R)+U*R-j) <= limit:
            if M > 66:
                yield M, d, R, U, j
            R += 1


def first_events():
    # The pure price overshoots by more than three at every four-hit switch.
    small, consecutive, tested = [], [], 0
    for M, d, R, U, j in candidates(3_831_673_120):
        if M > C(1000) and not any(
            _digits(e, index(e, M), M, True)[1]-M == 5-j
            for e in (2, 3, 5, 6) if e < d
        ):
            continue
        tested += 1
        w, roots = pieces(M)
        if w[0] != (d, d*R+U, 'I', R+U):
            continue
        offsets = tuple(sorted(x-M for x, _ in lists_at(M, *w[:2])))
        if len(set(offsets)) != 4:
            continue
        event = M, w[:2], roots[0].poly, offsets
        if M <= C(1000):
            small.append(event)
        if offsets[-1] == 3:
            consecutive.append(event)
    print("Envelope tests, small events, consecutive events", tested, len(small), len(consecutive))
    print(min(small))
    print(min(consecutive))


def divisors(n):
    for i in range(1, isqrt(n)+1):
        if n % i == 0:
            yield i
            if i*i != n:
                yield n//i


def check_cubic(M, d, p, n, e, q, m):
    W, V, f = d*n-p, e*m-q, d-e

    def F(a, b):
        return -V*a**3+(W-f*n)*a*a*b+(V+f*m)*a*b*b-W*b**3

    if V <= 0 or F(1, 3) <= 0 or F(-3, 1) >= 0:
        return False
    if W == 25 and p % 5 == q % 5 == m % 5 == 0:
        R2 = 6*(n//5-1)
        M2 = 6*C(R2)+6*R2-3
        q2 = index(e, M2)
        m2, J = _digits(e, q2, M2, True)
        if q2 == 6*q//5 and m2 == 6*m//5 and J-M2 not in (0, 1, 3):
            return False
    if F(1, V) > 0 and W-f*n < -W*V and 191*W*W < 100*row(M):
        return True
    return all(F(a, b) and F(-a, b)
               for a in divisors(W) for b in divisors(V) if gcd(a, b) == 1)


def finite_cubics():
    retained = checked = flagged = 0
    for M, d, R, U, j in candidates(C(2_000_000)):
        if M < 15_263:
            continue
        p, n = d*R+U, R+U
        if p*p >= d*(row(M)+1)**2:
            continue
        labels = (2, 3, 5) if d == 6 else (2, 3, 5, 6)
        if any(d*(1+(e+isqrt(8*e*M-1))//2)**2 <= e*p*p for e in labels):
            continue
        retained += 1
        for e in labels:
            q = index(e, M)
            m, J = _digits(e, q, M, True)
            if J-M in (0, 1, j) or d*q*q <= e*p*p:
                continue
            checked += 1
            if not check_cubic(M, d, p, n, e, q, m):
                flagged += 1
                w, _ = pieces(M)
                if w[:2] == [(d, p, 'I', n), (e, q, 'I', m)]:
                    raise ArithmeticError((M, d, e, p, q))
    print("Rows, potential crossings, exclusions by envelope", retained, checked, flagged)


def first_double():
    for r in range(1, 138):
        found = []
        for i in (5, 6):
            M = 6*C(i*r)+i*i*r-(i-3)
            if M < 15_263:
                break
            w, roots = pieces(M)
            if w[0] != (6, i*(6*r+1), 'I', i*(r+1)) or w[1][2] != 'P':
                break
            found.append((M, row(M)+1, roots[0].poly))
        if len(found) == 2:
            print("First repeated shift", r, found)
            return
    raise ArithmeticError("Missing repeated shift")


def row_candidate(K, d):
    """Only possible higher index in C(K-1) < M <= C(K)."""
    p = isqrt(d*K*K)
    U = p % d or d
    if (d, U, U-3) not in PATTERNS:
        return None
    R = (p-U)//d
    M = d*C(R)+U*R-(U-3)
    if M < 15_263 or row(M)+1 != K:
        return None
    for e in (2, 3, 5, 6):
        if e < d and d*(1+(e+isqrt(8*e*M-1))//2)**2 <= e*p*p:
            return None
    return M, (d, p, 'I', R+U)


def both_rows(K):
    candidates = [row_candidate(K, d) for d in (7, 6)]
    if not all(candidates):
        return None
    out = []
    for M, high in candidates:
        w, roots = pieces(M)
        if w[0] != high:
            return None
        hits = {s for s, v in lists_at(M, *w[:2])}
        if len(hits) != 4:
            return None
        out.append((M, hits, roots[0].poly))
    return out if max(x[0] for x in out) <= min(max(x[1]) for x in out) else None


def overlaps():
    for K in range(176, 56_511):
        z = both_rows(K)
        if z:
            print("Common row", K, [sorted(x[1]) for x in z])
    l = 1_834_743_961_076
    a, b = both_rows(5*l), both_rows(6*l)
    if not a or not b or a[1][2] != b[1][2]:
        raise ArithmeticError("Missing four-plateau example")
    print("Four-plateau example", [[t[0] for t in pair] for pair in (a, b)])

if __name__ == "__main__":
    first_events()
    finite_cubics()
    first_double()
    overlaps()
