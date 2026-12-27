"""Count targets 1≤M≤X by the minimum number of exceptions E(M), plateau by plateau. Use the standard library only and write no tables to disk.

From lab run python -B -X utf8 -m math_ai.theory.exception_counts 10000 1000000000000
"""
import argparse
from array import array
from collections import Counter
from itertools import accumulate
from math import isqrt

from math_ai.frontier.compare_unrestricted import records
from math_ai.theory.exceptions import exceptions, fewest_exceptions
from math_ai.theory.prices import FAMILIES, grid, H


def _mark(a, i):
    a[i >> 3] |= 1 << (i & 7)


def _bits(a, lo, width):
    """Extract the bits in [lo, lo+width) from a set packed into a byte string."""
    q, r = divmod(lo, 8)
    return (int.from_bytes(a[q:q+(width+r+7)//8], 'little') >> r) & ((1 << width)-1)


def _integers(max_h):
    """For integral g(M)=k mark the two possible modes separately, indexed by h or h-⌊k/2⌋+1."""
    n = (max_h+9)//8
    a1, a2 = bytearray(n), bytearray(n)
    b1, b2 = [bytearray(n) for _ in range(2)], [bytearray(n) for _ in range(2)]
    # The two integers of A and the two nonintegral half-integers of C use the same pair of triangular numbers.
    for x in range(2+isqrt(2*max_h)):
        t = x*(x-1)//2
        if t > max_h:
            break
        _mark(a1, t)
        for y in range(x+1):
            h = t+y*(y-1)//2
            if h > max_h:
                break
            _mark(a2, h)
            _mark(b2[(x+y+1)%2], h+1)
    # In B, one integer gives a square L+1, while two integers give a sum of two squares L+2.
    for x in range(isqrt(2*max_h+1)+1):
        _mark(b1[(x+1)%2], (x*x+2)//2)
        for y in range(x+1):
            s = x*x+y*y
            if s > 2*max_h+1:
                break
            _mark(b2[s%2], (s+1)//2)
    def prefix(a):
        entries = ((a[i>>3] >> (i&7)) & 1 for i in range(max_h+1))
        return array('i', accumulate(entries, initial=0))
    return [(a, b, prefix(a)) for a,b in ((a1,b1), (a2,b2))]


def _integer_band(hist, flags, k, a, b):
    """Count targets with E≤1 and E≤2 separately for a≤h≤b. Use bit operations only in the second half where overlap is possible."""
    shift = k//2-1
    left = max(a, shift)
    width = b-left+1
    count = int(a == 0)+int(k%2 == 0 and a <= k//2 <= b)
    hist[0] += count
    for i, (x,y,pre) in enumerate(flags, 1):
        value = pre[b+1]-pre[a]
        if width > 0:
            value += (_bits(y[k%2], left-shift, width) & ~_bits(x,left,width)).bit_count()
        hist[i] += value-count
        count = value
    hist[3] += b-a+1-count


def _grids(d, height):
    """Enumerate two numerators, allowing zeros. Use one column per residue and shift the index by 2 to include negative h."""
    rows = [bytearray([3])*(height+3) for _ in range(d)]
    if d in (6,7):
        rows[0][0] = 4
    for b in range(d+isqrt(2*d*height+d*d)+1):
        for a in range(b+1):
            s = a+b
            h = H(d, s)-a*b//d
            if h <= height:
                e = (a != 0)+(b != 0)
                r = rows[s%d]
                if r[h+2] > e:
                    r[h+2] = e
    return rows


def _changes(out, start, stop, hist, cases, prefix=None):
    """If the endpoint absolute differences sum to more than the interval length, the difference cannot change sign. Bisect other intervals."""
    def margins(m,a,b):
        return b-a, 2*b-m

    def visit(lo,hi,v,a,b):
        u = margins(hi,a,b)
        if all(abs(x)+abs(y) > hi-lo for x,y in zip(v,u)):
            return
        if hi == lo+1:
            for k in range(2):
                if (v[k]>0) != (u[k]>0):
                    out[k].append((hi,a,b))
            return
        mid = (lo+hi)//2
        t = prefix(mid)
        x,y = hist[2]+t[2], hist[3]+t[3]
        visit(lo,mid,v,x,y)
        visit(mid,hi,margins(mid,x,y),a,b)

    a,b = hist[2],hist[3]
    visit(start-1,stop,margins(start-1,a,b),a+cases[2],b+cases[3])


def _regular(flags, rows, d, p, a, b):
    band = [0]*9
    if d == 1:
        _integer_band(band,flags,p,a,b)
    else:
        if a < -2 or b > 10**6:
            raise ArithmeticError(("Outside the verified three-term range",d,p,a,b))
        u,v = rows[d][p%d]
        x = u[b+3]-u[a+2]
        y = v[b+3]-v[a+2]
        band[0] = int(p%d == 0 and a <= 0 <= b)
        band[1] = x-band[0]
        band[2] = y-x
        band[4] = int(a == -2)
        band[3] = b-a+1-y-band[4]
    return band


def _lookup(d, bound):
    """Precompute prefix counts by h for the bounds ≤1 and ≤2."""
    return [(array('i',accumulate((e<=1 for e in col),initial=0)),
             array('i',accumulate((e<=2 for e in col),initial=0)))
            for col in _grids(d, bound)]


def frequencies(limit, changes=None):
    """Return frequencies for E=0,...,8. The key None counts targets with no exact optimizer."""
    if not 1 <= limit <= 10**12:
        raise ValueError("The upper bound must be between 1 and 10^12")
    hist = Counter()
    for m in range(1,min(limit,381)+1):
        e = exceptions(fewest_exceptions(m))
        if changes is not None:
            _changes(changes,m,m,hist,Counter([e]))
        hist[e] += 1
    if limit <= 381:
        return hist
    # If f.cost(2) lies on a zero-offset lattice, its numerator grows linearly with the repetition count. Targets M≤381 were counted separately.
    forms = [grid(f.cost(2)) for f in FAMILIES]
    flags = _integers(isqrt(2*limit)+3)
    rows = {d:_lookup(d,min(10**6,isqrt(2*limit//d)+5)) for d in (2,3,5,6,7)}
    prev = 0
    for _, _, i, n, end in records(limit):
        start, stop, prev = max(382,prev+1), min(end,limit), end
        if start > stop:
            continue
        f = FAMILIES[i]
        if forms[i] is None:
            band = [0]*9
            if end-start not in (0,1):
                raise ArithmeticError(("Positive offset",start,end))
            hist[None] += end-start
            if stop == end:
                band[len(f.tail)] = 1
        else:
            d, base = forms[i]
            p = base+(n-2)*f.main[0]
            t = H(d, p)
            band = _regular(flags, rows, d, p, t-stop, t-start)
        if changes is not None and (abs(hist[3]-hist[2]) <= stop-start+1 or
                                    abs(2*hist[3]-(start-1)) <= stop-start+1):
            # On a two-target positive-offset plateau the left endpoint has no exact optimizer. Its proper prefix contributes to no value of E.
            def prefix(mid):
                if forms[i] is None:
                    return [0]*9
                return _regular(flags, rows, d, p, t-mid, t-start)
            _changes(changes,start,stop,hist,band,prefix)
        for e,num in enumerate(band):
            if num:
                hist[e] += num
    if sum(hist.values()) != limit or min(hist.values()) < 0:
        raise ArithmeticError((limit,hist))
    return hist


def main():
    ap = argparse.ArgumentParser(description="Count targets 1≤M≤X by the minimum number of exceptions E(M)=0,...,8. Count targets with no exact optimizer separately.")
    ap.add_argument("limit", nargs="+", type=int)
    ap.add_argument("--changes",action="store_true",help="report the first and last changes in whether the E=3 count exceeds the E=2 count or exceeds X/2")
    args = ap.parse_args()
    print('X / E', *range(9), 'N=0', sep='\t')
    for limit in args.limit:
        changes = [[],[]] if args.changes else None
        row = frequencies(limit, changes)
        print(limit, *(row[e] for e in range(9)), row[None], sep='\t', flush=True)
        if changes:
            for label,log in zip(['count(E=3) > count(E=2)','count(E=3) > X/2'],changes):
                print(label, ' |  Changes', len(log), ' |  First and last (X, count(E=2), count(E=3)), or [] for no change', log[:1], log[-1:])


if __name__ == "__main__":
    main()
