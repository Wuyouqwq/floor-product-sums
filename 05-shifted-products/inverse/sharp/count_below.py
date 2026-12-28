"""Verify the exact two-multiplicity count in count-below.md (Python 3.10+)."""

from collections import defaultdict
from functools import lru_cache
from itertools import combinations
from math import comb, isqrt

if __package__:
    from .longest import longest
else:
    from longest import longest


def C(k):
    return k*(k-1)//2


def row(M):
    return (1+isqrt(8*M-7))//2


def H(d, p):
    q, r = divmod(p, d)
    return q*(p+r-d)//2


def first(d, M):
    # Least p with H_d(p) >= M.
    p = (d+isqrt(8*d*M))//2
    while H(d, p) < M:
        p += 1
    return p


CELLS = {
    2: ('A3 A6 A6', 'A5 A4'),
    3: ('B4 G', 'B3', 'B2'),
    5: ('I D7', 'B5 E3+', 'B4 D5 E4', 'B3 D4', 'B2 E3 E4+'),
    6: ('I I', 'I D7', 'I D6', 'I D5', 'I D4', 'I D3'),
    7: ('I I', 'I', 'I', 'I', 'I', 'I', 'I'),
}


def offers(M):
    # (label, index or row, test name, length for the integer test)
    k = row(M)
    j = M-C(k)
    yield 1, k, 'P', k+1
    if j <= 2:
        for w in ('Ta', 'Vb')[j-1]:
            yield 1, k, w, 0
        yield 4, 2*k+1, ('B' if j == 1 else 'D')+str(j+(1 if k%2 else 3)), 0
    if M == 213:
        yield 0, 0, 'X', 0
    for d in CELLS:
        p = first(d, M)-1
        g = M-H(d, p)
        cell = CELLS[d][p%d].split()
        if g > len(cell) or d == 6 and M == 67 or d == 2 and M in (213, 1894, 1895):
            p, w = p+1, 'I'
        else:
            w = cell[g-1]
        yield d, p, w, sum(longest(d, p, M)[0]) if w == 'I' else 0


# Polynomials in c, coefficients in increasing order.
def add(*args):
    out = [0]*max(map(len, args))
    for a in args:
        for i, v in enumerate(a):
            out[i] += v
    while len(out) > 1 and not out[-1]:
        out.pop()
    return tuple(out)


def mul(*args):
    out = (1,)
    for a in args:
        if type(a) == int:
            a = (a,)
        t = [0]*(len(out)+len(a)-1)
        for i, v in enumerate(out):
            for j, w in enumerate(a):
                t[i+j] += v*w
        out = tuple(t)
    return add(out)


def sq(a):
    return mul(a, a)


u = [(i, -1) for i in range(8)]
ZERO, ONE = (0,), (1,)
S = 10**12
END = S//80


def terms(d, p, w, n):
    # Squared original sum = (sqrt(L)+sqrt(R))**2 / D.
    if w == 'L':  # Small-target square root used in ../curves.py.
        return (p, -n), ONE, ZERO
    x, y = u[d], u[5]
    if w == 'P':
        return mul((p+1)**2, x), ONE, ZERO
    if w == 'I':
        return sq((p, -n)), x, ZERO
    if w[0] in 'BD':
        h = u[d-1]
        a, j = int(w[1]), 1+(w[0] == 'D')
        m, r = divmod(p-(d-1)*a-j, d)
        assert r == 0 and m >= 0
        z = add(mul(m, x, h), mul(a, h, h), mul(j, x, u[1]))
        return sq(z), mul(x, h, h), ZERO
    if w == 'G':
        m, r = divmod(p-9, 3)
        assert r == 0
        D = mul(u[1], u[2], u[3])
        z = add(mul(u[2], x), mul(2, u[1], x), mul(u[1], u[2]))
        return mul(m*m, x, D), D, sq(z)
    if w[0] == 'E':
        a, b = int(w[1]), int('+' in w)
        m, r = divmod(p-3*a-2*b, 5)
        assert r == 0
        return sq(add(mul(m, y), mul(b, u[2]))), y, mul(a*a, y, u[2])
    if w == 'a':
        return mul((p-2)**2, u[1]), ONE, mul(4, u[2])
    if w == 'b':
        return mul((p-4)**2, u[1], u[2]), u[2], sq((7, -3))
    if w == 'X':
        a, b, g = u[3], u[5], u[7]
        return sq(add(mul(7, a, b), mul(4, a, g), mul(b, g))), mul(a, b, g), ZERO
    if w == 'T':
        m, a, b, v = p-5, 2, 1, u[3]
    elif w == 'V':
        m, a, b, v = p-8, 4, 0, u[3]
    else:
        assert w[0] == 'A'
        a = int(w[1])
        b = int(a <= 4)
        m, r = divmod(p-3*a-b, 2)
        assert r == 0
        v = u[2]
    return mul(m*m, x, y), y, sq(add(mul(a, y), mul(b, v)))


@lru_cache(maxsize=8192)
def price(x):
    L, D, R = terms(*x)
    return add(L, R), mul(4, L, R), D


@lru_cache(maxsize=16384)
def diff(x, y):
    # Sign of the squared price difference = sign of a + sqrt(b) - sqrt(e).
    A, B, C = price(x)
    D, E, F = price(y)
    a = add(mul(A, F), mul(-1, D, C))
    b, e = mul(B, F, F), mul(E, C, C)
    if b == e:
        return a, None, None, None
    v = add(sq(a), b, mul(-1, e))
    z = add(sq(a), e, mul(-1, b))
    w = add(sq(v), mul(-4, a, a, b))
    return a, v, z, w


def shift(P, l, r, scale=S):
    # [scale(1+t)]**n * P((l+r*t)/(scale*(1+t))).
    n = len(P)-1
    A = [P[n]]
    for i in range(n-1, -1, -1):
        a = P[i]*scale**(n-i)
        A = [a*comb(n-i, j)+l*v+r*w
             for j, (v, w) in enumerate(zip(A+[0], [0]+A))]
    return A


def less(x, y, l, r):
    # Sufficient strict test over the entire closed interval.
    a, v, z, w = diff(x, y)
    if v is None:
        return max(shift(a, l, r)) < 0
    if max(shift(v, l, r)) < 0 and min(shift(w, l, r)) > 0:
        return True
    return (max(shift(a, l, r)) < 0 and
            (min(shift(z, l, r)) > 0 or max(shift(w, l, r)) < 0))


def root(M, d, j):
    # Left winner d, right winner j.
    t = list(offers(M))
    x, = (x for x in t if x[0] == d)
    y, = (y for y in t if y[0] == j)
    a, v, z, w = diff(x, y)
    b, e = price(x)[1], price(y)[1]
    assert b == ZERO or e == ZERO
    f = a if v is None else z if e == ZERO else v
    A = [i for i in shift(f, 0, END) if i]
    assert sum(i*j < 0 for i, j in zip(A, A[1:])) == 1, (M, A)
    l, r = 0, END
    assert less(x, y, l, l) and less(y, x, r, r)
    while r > l+1:
        m = (l+r)//2
        if less(x, y, m, m):
            l = m
        else:
            r = m
    assert less(x, y, l, l) and less(y, x, r, r)
    print(f'{M:9}  {d} -> {j}  {l} < 10^12 c < {r}')
    return l, r, x, y


JUMPS = {
    7: [(335885, 2), (1483630, 2), (3446640, 2), (1009023, 1),
        (193171, 1), (193170, 1), (193167, 1)],
    6: [(33708, 2), (7400, 1), (15764, 2), (1899, 2),
        (1897, 2), (1896, 2), (534, 2), (785, 1)],
    5: [(4101, 1)]
}
OTHER = [(2088035, 5, 1), (19325, 3, 1), (7397, 2, 1),
         (8650, 3, 2), (8650, 2, 1), (213, 0, 2)]

# Only these integer tests and the small test at 38 enter the lower bounds.
LOWER = {
    5: {4100, 4101},
    6: {534, 785, 1896, 1897, 1899, 4295, 7400, 15763, 15764, 15769,
        33708, 35534, 52009},
    7: {193167, 193168, 193170, 193171, 326045, 326046, 335885, 1009023,
        1483630, 3446640, 3446699, 9721944, 9721945},
}


def score(v):
    return sum(m*(n-(i == j))*(i*j//len(v)) for i, m in enumerate(v, 1)
               for j, n in enumerate(v, 1))//2


def indices(d, c):
    # c/S is just below the first deletion in this row.
    B = C(191*S//(100*c)+1)
    for p in range(first(d, 67)-1, first(d, B)+1):
        M = H(d, p)+2
        n = (p+(d-1)*(d+isqrt(2*p+6*d)))//d
        for j in (1, 2, 3, 5, 6, 7):
            if j >= d:
                yield p, B
                break
            q = row(M)+1 if j == 1 else first(j, M)
            a = p*(d+j)-2*d*j*n
            if (min(a, 80*a+n*(d+j)-2*p) >= 0 and
                    (j*(p*S-n*c))**2 > q*q*(d*S-c)*(j*S-c)):
                break


def tests(d, c):
    for p, B in indices(d, c):
        for U in range(p%d, d+isqrt(2*p+6*d)+1, d):
            r = (p-U)//d
            if r < 0:
                break
            for g in range(4):
                M = d*C(r)+r*U+g
                if not max(66, H(d, p-1)) < M <= B:
                    continue
                t = list(offers(M))
                x, = (x for x in t if x[0] == d)
                if x[1:3] != (p, 'I'):
                    continue
                G = longest(d, p, M)
                # Use the U of the winning length to deduplicate.
                if U == p-d*((p-x[3])//(d-1)) and score(G[-1]) == M:
                    yield M, x, [y for y in t if y != x], G


def cover(groups, n):
    # One bit per budget. Keep all possibilities for the two free entries.
    bits = defaultdict(int)
    for i, group in enumerate(groups):
        for v in group:
            for a, b in combinations(range(len(v)), 2):
                key = a, b, v[:a]+v[a+1:b]+v[b+1:]
                bits[key] |= 1 << i
    masks = []
    for m in sorted(set(bits.values()), key=int.bit_count, reverse=True):
        if not any(q & m == m for q in masks):
            masks.append(m)
    by = [[m for m in masks if m >> i & 1] for i in range(len(groups))]
    order = sorted(range(len(groups)), key=lambda i: len(by[i]))

    @lru_cache(None)
    def search(left, k):
        if not left:
            return True
        if k == 0:
            return False
        i = next(i for i in order if left >> i & 1)
        return any(search(left & ~m, k-1) for m in by[i])

    return search((1 << len(groups))-1, n)


def counted(d):
    stages = [root(M, d, j) for M, j in JUMPS[d]]
    V = list(tests(d, stages[0][0]))
    print('integer row', d, 'tests', len(V))
    for i, (l, r, a, b) in enumerate(stages):
        above, below = [], []
        n = len(stages)-i+(d == 5)
        for M, x, Y, G in V:
            if M in LOWER[d] and all((x, y) == (a, b) or less(x, y, 0, r) for y in Y):
                assert 100*row(M)*r < 191*S
                assert all(sum(m > 0 for m in v) >= 2 for v in G)
                if d == 5:
                    assert all(v[-1] >= 15 and v[3] == 0 and v[:4] != (0, 1, 0, 0)
                               for v in G)
                below.append(G)
            if not any((x, y) == (a, b) or less(y, x, l, END) for y in Y):
                above.append(G)
        if d == 6:
            small = ((0, 1, 2, 1, 0, 2),)
            if r < 8_800_000_000:
                below.append(small)
            if l < 8_805_000_000:
                above.append(small)
        print(n, 'required below, tests', len(below), len(above))
        if d == 7 and i == 0:
            reduced = [(1, ''), (1, '24'), (1, '224'), (4, '22'),
                       (5, '3333'), (2, '4444')]
            assert all(any(matches(v, f) for v in G for f in reduced)
                       for G in above)
        assert not cover(below, n-1)
        assert cover(above, n-1)


def fixed(d, names, l, r, skip):
    B = C(191*S//(100*l)+1)
    cnt = 0
    for p in range(first(d, 67)-1, first(d, B)+1):
        for g, w in enumerate(CELLS[d][p%d].split(), 1):
            if w not in names or w == 'A6' and g == 2:
                continue
            M = H(d, p)+g
            if M in skip or not 66 < M <= B or d == 2 and M in (213, 1895):
                continue
            k = row(M)
            if (4*p+1)**2 >= 16*d*(k+1)**2:
                continue
            x = d, p, w, 0
            t = list(offers(M))
            assert x in t
            cnt += 1
            ends = (l, 7*S//1000, r) if M == 4097 and l < 7*S//1000 < r else (l, r)
            for a, b in zip(ends, ends[1:]):
                assert any(less(y, x, a, b) for y in t if y != x), (M, x)
    print('fixed', d, names, l, cnt)


def witness(M, d, l=0, r=END, omit=()):
    assert 100*row(M)*r < 191*S
    t = list(offers(M))
    x, = (x for x in t if x[0] == d)
    for y in t:
        if y != x and y not in omit:
            assert less(x, y, l, r), (M, x, y)


def fixed_tests():
    D, G, end, start, last, X = [root(*t) for t in OTHER]
    for M, d in ((157, 5), (381, 2), (212, 4), (632, 5)):
        witness(M, d)
    for M, (l, r, x, y) in ((2088035, D), (19325, G), (213, X)):
        witness(M, x[0], 0, r, (y,))
    witness(54290, 2, 0, S//500)
    witness(7397, 2, S//500, end[1], (end[3],))
    witness(8650, 2, start[0], last[1], (start[2], last[3]))
    assert start[3] == last[2]
    fixed(5, ('D4', 'D5', 'D7'), D[0], END, (2088035,))
    fixed(3, ('G',), G[0], END, (19325,))
    for l, r, skip in ((end[0], start[1], (7397, 8650)), (last[0], END, (8650,))):
        fixed(2, ('A5', 'A6'), l, r, skip)
        fixed(5, ('E3', 'E4'), l, r, ())


def supports():
    # All squared coordinates of the lower-bound lists, after identifying
    # common symbols. Include every integer digit of rows 2, 3, 5, 6, 7.
    L = [(ONE, ONE), ((2,), ONE), (ONE, (2,))]
    for d in CELLS:
        L.extend((sq(u[i]), mul(u[1], u[d])) for i in range(1, d+1))
    L.extend((sq(u[i]), mul(u[1], u[4])) for i in (3, 4))
    L.extend((mul(u[1], u[d]), sq(u[d-1])) for d in (3, 4, 5))
    L.extend([(sq(u[3]), mul(u[1], u[2])),
              (u[2], u[3]), (u[3], u[2]), (mul(u[2], u[3]), sq(u[1]))])
    for i, j, k in ((3, 5, 7), (3, 7, 5), (5, 7, 3)):
        L.append((mul(u[i], u[j]), mul(u[1], u[k])))
    for p, r, e in ((1, 2, 1), (1, 2, 2), (1, 3, 2), (2, 4, 1)):
        a, b = add(mul(p, u[2]), mul(e, u[1])), mul(r, u[1])
        L.extend([(a, b), (b, a), (mul(sq(u[2]), b), mul(sq(u[1]), a))])
    for (a, b), (g, h) in combinations(L, 2):
        f = add(mul(a, h), mul(-1, b, g))
        v = shift(f, 0, END)
        assert v[-1] and (min(v) >= 0 or max(v) <= 0), (a,b,g,h,f)
    print(len(L), 'distinct coordinates')


def matches(v, f):
    free, word = f
    return all(i == free or n == word.count(str(i)) for i, n in enumerate(v[:-1], 1))


def old_table():
    # Each of the old seven families is indispensable within that table.
    t = S//12500
    original = [(1, ''), (1, '24'), (1, '224'), (4, '22'),
                (3, '5'), (4, '222'), (4, '2')]
    targets = [193167, 3446639, 3446640, 193170, 193171, 9721944, 1483630]
    for M, f in zip(targets, original):
        witness(M, 7, 0, t)
        p, = (x[1] for x in offers(M) if x[0] == 7)
        G = longest(7, p, M)
        assert [h for h in original if any(matches(v, h) for v in G)] == [f]


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    supports()
    # Narrow brackets for the two known stable switches.
    for l, a, b in ((2_750_303_122, 'V', 'b'), (10_096_269_261, 'T', 'a')):
        x, y = (1, 100, a, 0), (1, 100, b, 0)
        assert less(x, y, l, l) and less(y, x, l+1, l+1)
    # Small test V at 38 versus the reciprocal test from row 3.
    v, z = (6, 24, 'I', 6), (3, 17, 'I', 9)
    assert less(v, z, 0, 8_800_000_000) and less(z, v, 8_805_000_000, END)
    for label in JUMPS:
        counted(label)
    fixed_tests()
    old_table()
    print('Verified.')
