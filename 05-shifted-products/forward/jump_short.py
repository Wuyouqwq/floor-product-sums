"""Checks for the finite jump sizes in XX D and the 69 corrections of XXIII."""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt
import shifted as sh


def partitions(d, p, j=1, v=()):
    if j == d:
        if p % d == 0:
            yield v+(p//d,)
        return
    for k in range(p//j+1):
        yield from partitions(d, p-j*k, j+1, v+(k,))


def corrections(d, r, a, j):
    m = 1+(12+d)//d
    u = m*d+r
    best = {}
    for v in partitions(d, 6*d+u):
        score = sum((i*i//d)*b*(b-1)//2
                    + sum((j*i//d)*c*b for j,c in enumerate(v[:i-1],1))
                    for i,b in enumerate(v,1))
        if score >= d*15+6*u+1:
            best[score] = max(best.get(score,0), sum(v))
    result = []
    for kind, v in enumerate((a, j, 1)):
        n = longest = 0
        freq = {}
        for score in range(max(best), d*15+6*u+v-1, -1):
            length = best.get(score, 0)
            longest = max(longest, length)
            n += (length == longest)
            freq[longest] = freq.get(longest, 0)+1
        result.append((n, len(freq), sum(x > 1 for x in freq.values()))[kind]-v*m)
    return tuple(result)


SIGMA = {
    2: ((-1, 0), (-1, 0), (-1, -1)),
    3: ((-3, -2, -1), (-1, 0, 0), (-1, -1, 0)),
    5: ((-4, -4, -3, -2, -2), (-2, -2, -1, -1, -1), (-1, -1, -1, 0, 0)),
    6: ((-4, -5, -4, -3, -2, -1), (-3, -3, -3, -2, -1, -1), (-1, -1, 0, 0, 0, 0)),
    7: ((-5, -5, -4, -3, -2, -1, -2), (-3, -3, -3, -2, -1, -1, -1),
        (-1, -1, 0, 0, 0, 0, 0)),
}


def check_blocks(d, ell):
    found = []
    for r in range(d):
        p = 90*d+r

        def base(n):
            return (p*p-d*p+d*n-n*n)//(2*d)

        current = base(13+(r-13) % d)+ell
        for n in reversed(range(r or d, 13, d)):
            for s in range(min(n-1, d-2)+1):
                q, word = sh.correction(d, s, n, p)
                b = base(n)-n*q-d*sh.C(q)+sum(x*y//d for x, y in combinations(word, 2))
                if b >= current+2:
                    found.append((n, s, b-current))
                current = max(current, b)
        assert current == base(r)+(d >= 6)+(d >= 5 and r == 0)
    starts = {2: 2, 3: 2, 5: 3, 6: 5, 7: 4}
    expected = [(n, 0, n-ell) for n in range(starts[d], 13)]
    expected += {6: [(8, 3, 2), (9, 4, 2), (10, 4, 2)],
                 7: [(9, 4, 2), (10, 5, 2)]}.get(d, [])
    assert sorted(found) == sorted(expected)
    return len(found)


def check_hole():
    for b, side in ((818067800445, 1), (818067800446, -1)):
        c = F(b, 10**15)
        L = 343**2*(1-c)-233**2*(2-c)-36*(5-c)
        assert L > 0 and side*(L*L-(12*233)**2*(2-c)*(5-c)) > 0
    # Ordinary tests of the first two holes. D=1 is also included.
    holes = []
    for s in range(233, 2076):
        m = s*s+17*s+74
        for d in (1, 3, 5, 6, 7):
            p = isqrt(d*(2*s*s+180)+isqrt(1440*d*d*s*s))
            n, r = divmod(p, d)
            bonus = 1 if d in (3, 7) and r else 2
            if d*sh.C(n)+n*r+bonus >= m:
                break
        else:
            holes.append(s)
    assert holes == [233, 2075]
    return holes


def verify():
    if not __debug__:
        raise RuntimeError("Run without -O")
    total = count = 0
    for d, a, j in zip((2, 3, 5, 6, 7), (1, 2, 3, 4, 4), (1, 1, 2, 3, 3)):
        rows = tuple(zip(*(corrections(d, r, a, j) for r in range(d))))
        assert rows == SIGMA[d], (d, rows)
        total += 3*d
        count += check_blocks(d, j-1)
    print(f"Endpoint corrections: {total}, nonunit short jumps: {count}")
    print('First two hole indices and the last crossing verified:', check_hole())


if __name__ == "__main__":
    verify()
