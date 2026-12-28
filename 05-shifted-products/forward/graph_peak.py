"""Part XXVII. Count explicit graphs at the strict first cap in 26 rows.

For 0 < c <= 10^-6 this gives a certified lower bound on G(c).
Equality holds for all sufficiently small c by the peak theorem.
No effective threshold for this last assertion is used or claimed.
"""
import argparse
from fractions import Fraction as F
from math import isqrt

from jumps import Mass, bisect, build
from shifted import C, pack, score, shift


def thresholds(c):
    return [F(0)] + [(i-c)/(1-c) for i in range(1, 6)]


def stable_cap(k, a):
    return Mass.of(pack((k-5, 1), (2, a[5]), (1, a[3]**2/a[5])))


def center(c, a):
    # E is the largest even k with k*z4/2+1/z4 < k+L.
    def past(n):
        return Mass((n*a[4]+1)**2/a[4]) >= stable_cap(2*n, a)
    hi = 1+1//c
    assert past(hi)
    return 2*(bisect(3, hi+1, past)-1)


def star(k, i, m, a):
    t = int(i == 2)
    n = k-2*m-i-t
    D, B = a[2*i+1], a[i+1]
    h, q = m+t*B/D, n*a[2]+D
    b = max(a[4], min(a[2]**2, q/h))
    return pack((m, b), (n, a[2]**2/b), (1, D**2/b), (t, B**2*b/D**2))


def stars(k, i, a, c, cap, exhaustive):
    # The cost at every y has slope y-2a2/y > 0 in m.
    hi = (k-i-int(i == 2))//2

    def past(m):
        w = star(k, i, m, a)
        return Mass.of(w) >= cap

    ans = bisect(1, hi+1, past)-1
    assert not ans or score(star(k, i, ans, a), c) == C(k)
    if exhaustive:
        assert ans == sum(not past(m) for m in range(1, hi+1))
    return ans


def nonsquare(k, d, a, c, cap):
    # Ordinary numerator immediately to the left of cap, including equality.
    def past(i):
        return Mass(a[d]*i*i/(d*d)) >= cap

    p = bisect(k, d*(k+1)+1, past)-1
    r = p % d
    ordinary = extra = 0

    def check(w):
        assert score(w, c) == C(k)
        return int(Mass.of(w) < cap)

    if (p*(p-d)+r*(d-r))//(2*d) == C(k):
        words = {2: (('', '11', '13'), ('1',)),
                 3: (('', '111', '222', '12', '42'), ('1', '22'), ('2', '11'))}
        for word in words[d][r]:
            u = list(map(int, word))
            t = [a[b] for b in u]
            if word == '13':
                t[0] = a[2]**2/a[3]
            elif word == '42':
                t[1] = a[3]**2/a[4]
            ordinary += check(pack(((p-sum(u))//d, a[d]), *((1, x*x/a[d]) for x in t)))

    P = p+1
    square = (2*P-d)**2-4*d*k*(k-1)
    if square > 0:
        q = isqrt(square)
        if q*q == square and (q-2*P+d) % (2*d) == 0:
            n = (q+d)//2
            m = (P-n)//d
            if n >= 14 and m >= k//3:
                extra += check(pack((m, a[d]), (n, 1/a[d])))
                if d == 3:
                    extra += check(pack((m, a[d]), (n-2, 1/a[d]), (1, a[2]**2/a[d])))
    return ordinary, extra


def row(k, c, a, exhaustive=False):
    table = build(k, c)
    previous, event = table.jump(1)
    cap = event.price
    assert previous == C(k) and cap <= stable_cap(k, a)
    ans = [stars(k, i, a, c, cap, exhaustive) for i in range(3)]
    h = 1 if k % 2 else 3
    triangle = pack((k-6, 1), (3, a[5]))
    odd = pack(((2*k+1-3*h)//4, a[4]), (3, a[h]**2/a[4]))
    ans.append(1)      # all ones
    for w in (triangle, odd):
        assert score(w, c) == C(k)
        ans.append(int(Mass.of(w) < cap))
    for d in (2, 3):
        ans.extend(nonsquare(k, d, a, c, cap))
    return sum(ans), tuple(ans), cap


def search(c, show=False):
    if not 0 < c <= F(1,10**6):
        raise ValueError('Use an exact shift in (0, 10^-6].')
    a = thresholds(c)
    E = center(c, a)
    out = {}
    assert E > 800000
    for k in range(E-8, E+18):
        out[k] = row(k, c, a)
        if show:
            print(k, out[k][0], *out[k][1])
    top = max(val[0] for val in out.values())
    return top, {k: (parts, cap) for k,(n,parts,cap) in out.items() if n == top}


def verify():
    # Cross-check every star against bisection on smaller rows.
    nrows = 0
    for den in (1000, 5000, 10000):
        c = F(1, den)
        a = thresholds(c)
        E = center(c, a)
        for k in (E-3, E, E+2):
            row(k, c, a, exhaustive=True)
            nrows += 1
    print('All star prices checked in', nrows, 'rows.')
    for den in (10**6, 10**12, 10**24):
        top, rows = search(F(1,den))
        if den == 10**6:
            from shifted import row as value
            c = F(1, den)
            a = thresholds(c)
            assert top == 950521 and sorted(rows) == [836742, 836745]
            for k, (parts, cap) in rows.items():
                assert parts == (418371, 418370, 113777, 1, 1, 1, 0, 0, 0, 0)
                lo, hi = F('.81377888'), F('.81377889')
                assert value(k, lo, c)[0] == C(k)
                assert value(k, hi, c)[0] == C(k)+1
                T = Mass((k+lo)**2)
                assert T < cap == stable_cap(k, a)
                assert tuple(stars(k, i, a, c, T, False) for i in range(3)) == parts[:3]
                h = 1 if k % 2 else 3
                assert Mass.of(pack((k-6, 1), (3, a[5]))) < T
                assert Mass.of(pack(((2*k+1-3*h)//4, a[4]), (3, a[h]**2/a[4]))) < T
        print('1/'+str(den), top, sorted(rows))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('shift', help='positive rational c or verify')
    parser.add_argument('--list', action='store_true', help='show all rows in the window')
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit('Enable assertions.')
    if args.shift == 'verify':
        verify()
        return
    c = shift(args.shift)
    print('columns: k total Z O D units triangle three-odd ordinary2 extra2 ordinary3 extra3')
    top, best = search(c, args.list)
    print('certified lower bound', top)
    for k, (parts, cap) in best.items():
        print(k, top, *parts)
        print('strict cap on normalized total:', cap)


if __name__ == '__main__':
    main()
