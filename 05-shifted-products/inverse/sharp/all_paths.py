"""Verify all finite cases of all-paths.md. Run with Python 3.10+ and assertions."""

from collections import Counter
from itertools import combinations
from math import comb

if __package__:
    from .count_below import C, S, ZERO, diff, less, offers, price, shift
else:
    from count_below import C, S, ZERO, diff, less, offers, price, shift


def rank(x):
    # The exceptional list for 213 precedes the ordinary labels.
    return x[0] or 8


def early(M):
    tests = [(2, 21, 'I', 13) if M == 93 and x[0] == 2 else x for x in offers(M)]
    return tuple(sorted(tests, key=rank))


def late(k, M):
    # All possible winners for 12 <= k <= 38 at 1/20 <= c <= 1/8.
    yield 1, k, 'P', k+1
    if M == C(k)+1:
        yield 1, k, 'a', 0
    for d in (2, 3):
        for h in range(1, k+1):
            ell = max(0, (M-d*C(h)+h-1)//h)
            p, n = d*h+ell, h+ell
            if (20*p-n)**2 <= (k+1)**2*19*(20*d-1):
                yield d, p, 'I', n
    if M == 93:
        yield 3, 25, 'B3', 0


def point(x, y, A, B):
    # Exact sign of x-y at c=A/B.
    def ev(P):
        return sum(v*A**i*B**(len(P)-1-i) for i, v in enumerate(P))

    def sign(t):
        return (t > 0)-(t < 0)

    a, v, z, w = diff(x, y)
    h = ev(a)
    if v is None:
        return sign(h)
    if h < 0:
        return -1 if ev(z) > 0 else sign(ev(w))
    if h > 0:
        return 1 if ev(v) > 0 else -sign(ev(w))
    return sign(ev(v))


def equation(x, y):
    # A necessary polynomial for equality.
    a, v, z, w = diff(x, y)
    if v is None:
        return a
    if price(x)[1] == ZERO:
        return v
    if price(y)[1] == ZERO:
        return z
    return w


def coeff(P, A, B):
    # [B(1+t)]^n P(At/[B(1+t)]).
    n = len(P)-1
    q = [v*A**i*B**(n-i) for i, v in enumerate(P)]
    return tuple(sum(q[i]*comb(n-i, j-i) for i in range(j+1)) for j in range(n+1))


def cubic(x, y, A, B):
    # Fast path for the two integer tests, including the pure ones.
    d, p, _, n = x
    e, q, _, m = y
    if e == 1:
        q = m
    a = (p*p*e-q*q*d)*B**3
    b = (q*q-p*p+2*q*m*d-2*p*n*e)*A*B*B
    c = (n*n*e-m*m*d+2*p*n-2*q*m)*A*A*B
    t = (m*m-n*n)*A*A*A
    return a, 3*a+b, 3*a+2*b+c, a+b+c+t


def one_change(v):
    previous = 0
    changes = 0
    for i in v:
        if i:
            changes += i*previous < 0
            previous = i
    assert previous and changes <= 1, v


def reverse(M, t, x, y, A, B):
    # x is the higher label. It becomes cheaper, but loses to a third price.
    l, r = 0, A*S//B+1
    while r > l+1:
        m = (l+r)//2
        if point(x, y, m, S) < 0:
            r = m
        else:
            l = m
    assert r*B < A*S and point(x, y, l, S) > 0 > point(x, y, r, S)
    pure = t[0]
    assert pure[2] == 'P'
    inside = not less(pure, x, l, r)
    if inside:
        assert less(x, pure, l, r)
        lower = [z for z in t if z not in (x, y) and less(z, x, l, r)]
        assert (4 if M == 212 else 2) in [rank(z) for z in lower]
        if M == 212 and rank(x) == 5:
            assert [rank(z) for z in lower] == [4]
            assert all(z in (x, y) or z in lower or less(x, z, l, r) for z in t)
    return rank(x), rank(y), l, inside


def check_late(k, M):
    t = list(late(k, M))
    left, right = set(t), set(t)
    L, R = S//20, S//8
    for y, x in combinations(t, 2):
        if rank(x) == rank(y):
            continue
        one_change(shift(equation(x, y), L, R))
        a, b = point(x, y, L, S), point(x, y, R, S)
        assert a and b and a <= b
        left.discard(x if a > 0 else y)
        right.discard(x if b > 0 else y)
    assert {rank(x) for x in right} in ({1}, {2})
    return {rank(x) for x in left}


def check_early(k, M, t, copies):
    A, B = (1, 20) if k <= 38 else (191, 100*k)
    right = set(t)
    back = []
    for y, x in combinations(t, 2):
        if rank(x) == rank(y):
            continue
        if x[2] in ('I', 'P') and y[2] in ('I', 'P'):
            q = cubic(x, y, A, B)
            one_change(q)
            a, b = q[0], q[-1]
            assert a
        else:
            f = equation(x, y)
            if f == ZERO:
                assert (rank(x), rank(y)) == (5, 2)
                assert diff(x, y)[:2] == (ZERO, None)
                assert any(less(z, x, 0, A*S//B+1) for z in t if z not in (x, y))
                copies.append(M)
                continue
            q = coeff(f, A, B)
            one_change(q)
            a, b = point(x, y, 0, 1), point(x, y, A, B)
            if not a:
                assert M in (74, 75) and b < 0 and all(v <= 0 for v in q)
                assert less(t[0], x, 0, 0)
        assert b
        right.discard(x if b > 0 else y)
        if a > 0 > b:
            back.append(reverse(M, t, x, y, A, B))
    return {rank(x) for x in right}, back


def main():
    # Neither row-2 choice at 93 can win in the early interval.
    other = next(z for z in offers(93) if z[0] == 3)
    for t in (offers(93), early(93)):
        assert less(other, next(z for z in t if z[0] == 2), 0, S//20)

    copies = []
    events = []
    targets = set()
    for k in range(12, 1000):
        prev = None
        for M in range(C(k)+1, C(k+1)+1):
            t = early(M)
            if t != prev:
                win, back = check_early(k, M, t, copies)
                assert len(win) == 1
                prev = t
            if k <= 38:
                assert win == check_late(k, M)
            else:
                assert win in ({1}, {2})
            for event in back:
                events.append((M, *event))
                targets.add(M)
    assert copies == [73, 83, 101, 102, 122, 135, 159]
    assert len(events) == 140 and len(targets) == 138
    assert events[-1] == (340221, 6, 5, 2115996722, False)
    assert [e[:4] for e in events if e[-1]] == [
        (172, 5, 4, 43905446376), (212, 3, 2, 11475484344),
        (212, 5, 2, 6042794009), (3242, 5, 4, 5033309282),
        (4755, 5, 4, 500813291)]
    print('Reversed crossings:', Counter((d, j) for M, d, j, l, ok in events))
    print('Last:', events[-1])
    print('At or below the ceiling:')
    for M, d, j, l, ok in events:
        if ok:
            print(M, d, j, l)
    print('Verified.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    main()
