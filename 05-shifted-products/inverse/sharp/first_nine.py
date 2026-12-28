"""Find and verify the first nine-piece target. See pieces.md for the sieve."""

from collections import Counter, defaultdict
from itertools import product
from math import isqrt

from all_paths import C, early, point


K = 49_917_069_244
P = 10**16
R = {d: isqrt(d*P*P) for d in (2, 3, 5, 6, 7)}
HIGH = (5, 6, 7)
STEP = 200_000
BINS = 40


def fits(k, d):
    # An integer multiple of 1000 P must lie in the specified window.
    r = R[d]
    b = 1000*k*r
    if d in HIGH:
        return (-b-822*r) % (1000*P) <= 12*r
    if (-b-833*r) % (1000*P) <= 112*r:
        return True
    mid = 500*(d*P-r)
    return (-b-mid+5*P) % (1000*P) <= 10*P


def cells(h, d):
    # Bins meeting [-(h+.834)r, -(h+.822)r] modulo P.
    a = -(1000*h+834)*R[d]*BINS//(1000*P)
    b = -(1000*h+822)*R[d]*BINS//(1000*P)
    return [j % BINS for j in range(a, b+1)]


def candidates():
    buckets = defaultdict(list)
    for i in range(STEP):
        key = tuple((BINS*i*R[d]//P) % BINS for d in HIGH)
        buckets[key].append(i)
    for h in range(0, K+1, STEP):
        for key in product(*(cells(h, d) for d in HIGH)):
            for i in buckets.get(key, ()):
                k = h+i
                if 1000 <= k <= K and all(fits(k, d) for d in (5, 6, 7, 3, 2)):
                    yield k


def excluded(k, x, y, z):
    # Prove y cannot win on an open interval by finding one shift
    # where the two neighboring labels x,z are both no dearer.
    a, b = 0, 191 << 18
    denominator = (100*k) << 18
    while a <= b:
        m = (a+b)//2
        if point(x, y, m, denominator) > 0:
            b = m-1
        elif point(z, y, m, denominator) > 0:
            a = m+1
        else:
            return True
    return False


def verify_example():
    M = C(K)+2
    assert M == 1_245_856_900_930_186_831_148
    t = early(M)
    print('M =', M)
    for d, b in zip(range(7, 0, -1), (20, 70, 150, 205, 220, 275, 400)):
        winner, = [x for x in t if all(point(x, y, b, 1000*K) < 0 for y in t if x != y)]
        assert winner[0] == d
        if d == 1:
            assert winner[2] == 'V'
        print(b, winner)


def main():
    for k in range(12, 1000):
        t = early(C(k)+2)
        assert t[-1][0] == 7
        assert any(point(t[-1], y, 0, 1) > 0 for y in t[:-1])

    hits = []
    counts = Counter()
    for k in candidates():
        counts['windows'] += 1
        t = early(C(k)+2)
        by = {x[0]: x for x in t if x[0] != 1 or x[2] == 'V'}
        v = [by[d] for d in range(7, 0, -1)]
        if any(point(x, y, 0, 1) >= 0 for x, y in zip(v, v[1:])):
            continue
        counts['ordered'] += 1
        for x, y, z in zip(v, v[1:], v[2:]):
            if excluded(k, x, y, z):
                counts[y[0]] += 1
                break
        else:
            hits.append(k)
    print(counts)
    assert hits == [K]
    verify_example()
    print('Verified.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Run without -O.')
    main()
