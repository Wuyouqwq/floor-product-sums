"""Exact intervals with M times the first change of label at most h.

Use h > 0 and M > 66. See sharp/critical.md. No floating point.
"""
import argparse
from fractions import Fraction as F
from math import ceil, isqrt, lcm

from compact import _digits, solve
from curves import minimum, point, row, tests
from sharp.all_paths import rank
from sharp.count_below import C, CELLS, H
from sharp.path_law import ROOT, ZERO


def _offsets():
    """Zero-shift costs p/sqrt(d) + offset. I includes the pure price."""
    R = ROOT
    out = {d: {'I': ZERO} for d in R if d != 4}
    out[1].update(T=13*R[5]/5-5, V=4*R[5]-8)
    out[4] = {'B': R[1]/6, 'D': R[1]/3}
    for s in (3, 4, 5, 6):
        v = int(s <= 4)
        out[2]['A'+str(s)] = (5*s+2*v)*R[5]/5-(3*s+v)*R[2]/2
    for d in (3, 5, 6):
        unit = R[d]/(d*(d-1))
        if d != 6:
            out[d]['B'] = unit
        if d != 3:
            out[d]['D'] = 2*unit
    out[3]['G'] = 7*R[6]/3-3*R[3]
    for s in (3, 4):
        out[5]['E'+str(s)] = s*(R[2]-3*R[5]/5)
    return out


def _domain(d, p, w):
    """Targets selecting this index and price type, from row 64 onward."""
    if d == 1:
        if w == 'I':
            return C(p-1)+3, C(p)
        M = C(p)+(1 if w == 'T' else 2)
        return M, M
    if d == 4:
        if not p % 2:
            return 1, 0
        M = C(p//2)+(1 if w == 'B' else 2)
        return M, M
    cell = CELLS[d][p%d].split()
    if w == 'I':
        before = len(CELLS[d][(p-1)%d].split())
        return H(d, p-1)+before+1, H(d, p)+cell.count('I')
    goals = [H(d, p)+g for g, t in enumerate(cell, 1) if t.startswith(w)]
    return (goals[0], goals[-1]) if goals else (1, 0)


def _convergents(d, e, K):
    """A convergent a/b to sqrt(e/d) for each successive dyadic scale."""
    N = d*e
    r = isqrt(N)
    a, b, u, v = 1, 0, 0, 1
    m, s = 0, d
    while True:
        while b < K:
            z = (m+r)//s
            a, b, u, v = z*a+u, z*b+v, a, b
            m = z*s-m
            s = (N-m*m)//s
        yield a, b, v*(a*v-b*u)
        K *= 2


def _tables(K, Q):
    """Precompute radical bounds once at the largest row scale Q."""
    costs = _offsets()
    roots = {}
    S, Z = 4096*Q, 8*4096*Q*Q

    def offset(beta):
        den = lcm(*(x.denominator for x in beta.terms.values()))
        terms = [(n, int(x*den)) for n, x in beta.terms.items()]
        assert sum(abs(t) for _, t in terms) < 4096*den
        for n, _ in terms:
            if n not in roots:
                roots[n] = isqrt((4096*S)**2*n)
        return sum(t*roots[n] for n, t in terms)//(4096*den)

    for d in range(2, 8):
        last = isqrt(d*(2*Q)**2)
        for e in range(1, d):
            if (d, e) == (4, 1):
                continue
            types = [(w, z, offset((x-y)*ROOT[e]))
                     for w, x in costs[d].items() for z, y in costs[e].items()]
            yield d, e, last, isqrt(Z*Z*e//d), types, _convergents(d, e, K)


def _tasks(K, X, h, pairs, shift):
    """Every potentially close pair for K <= k < 2K, with harmless extras."""
    scale = 4096
    S, Z = scale*K, 8*scale*K*K
    left, right = C(K)+1, min(X, C(2*K))
    for d, e, last0, A0, types, stream in pairs:
        a, b, inv = next(stream)
        last = last0 >> shift
        first = last//2-2
        A = A0 >> (2*shift)
        # Enclose Z*(b*sqrt(e/d)-a)*p over the whole index range.
        R = b*A-a*Z
        low = min(R*first, R*last)
        high = max((R+b)*first, (R+b)*last)
        # gap/S approximates q - p*sqrt(e/d) - beta.
        cap = (F(2, e) if K >= 4096 else 4)*h*scale
        top = 1+isqrt(e*cap.numerator**2//cap.denominator**2)
        unit = 8*b*K
        for w, z, B0 in types:
            B = B0 >> shift
            # m = b*q-a*p. Each m leaves just one residue class for p.
            m1 = (low+unit*(B-2))//Z+1
            m2 = (high+unit*(B+2+top))//Z
            for m in range(m1, m2+1):
                start = first+(-inv*m-first)%b
                for p in range(start, last+1, b):
                    q = (a*p+m)//b
                    gap = S*q-p*A//(8*K)-B
                    if not -4 <= gap <= top+4:
                        continue
                    l, r = _domain(d, p, w)
                    if r < max(left, l) or l > right:
                        continue
                    f, g = _domain(e, q, z)
                    L, J = max(l, f, left), min(r, g, right)
                    if L <= J:
                        yield d, p, e, q, L, J, w == z == 'I'


def _hit(M, h):
    if M <= C(64):
        prices = tests(M)
        x = minimum(prices, F(0))
        c = min(h/M, F(1, 4))
        return any(rank(y)<rank(x) and point(y, x, c.numerator, c.denominator)<=0
                   for y in prices)
    initial = solve(M)._winners[0]
    if initial.kind in ('equal', 'stable'):
        return False
    # Each nonpure selected test has one set of counts throughout its piece.
    key = (initial.kind, initial.counts)
    now = solve(M, min(h/M, F(1, 4)))
    return any((x.kind, x.counts) != key for x in now._winners)


def _cut(d, p, e, q, a, t):
    """First M with B sqrt(X_e) - A sqrt(X_d) >= t on X_d >= 0.

    The return value need only be correct after clipping to the domain.
    """
    P = (2*p-d)**2
    T = d*(2*q-e)**2-e*P
    A, B = a*e*e*p*(d-1), a*d*d*q*(e-1)
    u, v, w = d*A*A-e*B*B, d*t*A, d*t*t-B*B*T
    assert T > 0 and u > 0
    if t > 0 and w > 0:
        return P//(8*d)+1
    # Largest allowed X_d is the square of the larger root of
    # u*y**2+2*v*y+w=0. Round the cross term down with its sign.
    disc = v*v-u*w
    z = 4*v*v*disc
    cross = -1-isqrt(z-1) if v > 0 and z else isqrt(z)
    limit = (v*v+disc+cross)//(u*u)
    return (P-limit+8*d-1)//(8*d)


def _lattice(d, p, e, q, L, J, h):
    """All hits for two integer prices, in order, without bisection."""
    delta = d*q*q-e*p*p
    if delta <= 0:
        return
    s = solve(J)
    if s.cost != (F(p*p, d), 0):
        return
    L = max(L, s.first)
    a, b = h.numerator, h.denominator
    step = b*delta
    # Bound the terms after a*V-step*M in b*M times the cubic.
    den = b*L
    z = p*p+q*q
    w = e*p*p+d*q*q+2*z
    error = (a*a*(w*den+a*z)+den*den-1)//(den*den)

    def at(M):
        n, r = _digits(d, p, M, True)
        m, t = (q, J) if e == 1 else _digits(e, q, M, True)
        return n, m, min(r, t)

    def linear(n, m):
        return a*(q*q-p*p+2*(d*q*m-e*p*n))

    u, v, _ = at(L)
    n, m, _ = at(J)
    if linear(n, v)+error < step*L:
        return
    if linear(u, m)-error >= step*J:
        yield L, J
        return

    def scan(left, right):
        # Only boundedly many changes of length in the uncertain band.
        while left <= right:
            n, m, last = at(left)
            r = min(last, right)
            V = linear(n, m)
            whole = min(r, (V-error)//step)
            if left <= whole:
                yield left, whole
            W = e*n*n-d*m*m+2*(p*n-q*m)
            Z = m*m-n*n
            for M in range(max(left, whole+1), min(r, (V+error)//step)+1):
                t = b*M
                if (V-step*M)*t*t+a*a*(W*t+a*Z) >= 0:
                    yield M, M
            left = r+1

    # The last one or two scores can have negative X_d.
    H0 = min(J, H(d, p))
    if L <= H0:
        # Approximate d*e*b*M times the cubic by a constant plus
        # B sqrt(X_e) - A sqrt(X_d), with uniform error R.
        base = d*e*(a*(q*q-p*p)-step*L)+2*a*((d*q)**2-(e*p)**2)
        R = d*e*(step*(H0-L)+error+4*a*(d*q*(e-1)+e*p*(d-1)))
        start = max(L, _cut(d, p, e, q, a, -R-base))
        sure = max(L, _cut(d, p, e, q, a, R-base))
        yield from scan(start, min(H0, sure-1))
        if sure <= H0:
            yield sure, H0
    yield from scan(max(L, H0+1), J)


def _merge(ranges):
    """Join touching runs in increasing order of their first target."""
    out = []
    for a, b in ranges:
        if not out or a > out[-1][1]+1:
            out.append((a, b))
        else:
            out[-1] = (out[-1][0], max(out[-1][1], b))
    return out


def intervals(X, h=F(1, 2)):
    """All maximal runs of 66 < M <= X with M*tau_1(M) <= h."""
    h = F(h)
    if type(X) is not int or X < 1 or h <= 0:
        raise ValueError("Use a positive integer X and a positive rational h.")
    K = max(64, ceil(64*h))
    out = [(M, M) for M in range(67, min(C(K), X)+1) if _hit(M, h)]
    levels = (row(X)//K).bit_length()  # K doubles at every step
    if not levels:
        return _merge(out)
    pairs = list(_tables(K, K << (levels-1)))
    for shift in reversed(range(levels)):
        block = []
        special = set()
        for d, p, e, q, L, J, both in _tasks(K, X, h, pairs, shift):
            if both:
                block.extend(_lattice(d, p, e, q, L, J, h))
            else:
                special.update(range(L, J+1))
        block.extend((M, M) for M in special if _hit(M, h))
        out.extend(sorted(block))
        K *= 2
    return _merge(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('X', type=int)
    parser.add_argument('h', type=F, nargs='?', default=F(1, 2))
    parser.add_argument('--power', action='store_true', help='use 10 raised to X as the upper limit')
    parser.add_argument('--ranges', action='store_true', help='show the runs')
    args = parser.parse_args()
    if args.X < 1 or args.h <= 0:
        parser.error('X and h must both be positive')
    result = intervals(10**args.X if args.power else args.X, args.h)
    print('Targets', sum(b-a+1 for a, b in result), 'Runs', len(result))
    if args.ranges:
        for a, b in result:
            print(a, b)


if __name__ == '__main__':
    main()
