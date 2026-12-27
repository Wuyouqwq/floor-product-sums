"""Count targets by D, the minimum number of distinct positive values, E, the minimum number of exceptions, and D_E, the minimum number of distinct positive values at E.

Work by plateau without a table of individual targets. D_E=D exactly when one exact optimizer attains both minima.
From lab run python -B -X utf8 -m math_ai.theory.joint_counts 381 10000 1000000
"""
import argparse
import sys
from array import array
from collections import Counter
from itertools import accumulate
from math import isqrt

from math_ai.frontier.compare_unrestricted import records
from math_ai.theory.exceptions import exceptions, fewest_exceptions
from math_ai.theory.prices import FAMILIES, H, grid, simple_witness
from math_ai.theory.exception_counts import _mark, _bits


# Priority runs from left to right. Pairs denote (E,D_E). The complement gives three distinct exceptions.
ORDER = ((0,1), (1,2), (2,2), (2,3), (3,2), (3,3))


def _tails(d, Hmax):
    """Build bit masks by main numerator d and total residue j. Bit h+2 represents lattice deficit h."""
    cap = (1 << (Hmax+3))-1
    masks = [[0]*len(ORDER) for _ in range(d)]
    masks[0][0] = 1 << 2
    # The increment for numerator r+dt is independent of the quotients of other entries in the same residue class.
    inc = [[r*t+d*t*(t-1)//2 for t in range(3+isqrt((2*Hmax+4)//d))]
           for r in range(d)]
    one = [sum(1<<v for v in set(a) if v<=Hmax+2) for a in inc]
    for r in range(d):
        for v,i in [(1,1),(2,2),(3,4)]:
            h = H(d,v*r)-v*(v-1)//2*(r*r//d)
            masks[v*r % d][i] |= sum(1 << (h+2+v*t) for t in set(inc[r])
                                      if h+v*t<=Hmax)
        for s in range(d):
            # Use each numerator once, or repeat the first.
            for v,i in [(1,3),(2,5)]:
                if v==1 and s<r:
                    continue
                h = H(d,v*r+s)-v*(v-1)//2*(r*r//d)-v*(r*s//d)
                b = 0
                for t in inc[r]:
                    if h+v*t>Hmax:
                        break
                    b |= one[s] << (h+2+v*t)
                masks[(v*r+s)%d][i] |= b & cap
    return masks


def _two_kinds(d, height):
    """Test for an exact optimizer with at most two distinct positive values. For integral g(M) combine the d=1 and d=4 results."""
    bits = [bytearray((height+10)//8) for _ in range(d)]
    if d == 1:
        # Treat 2h<=k separately. Also check whether T_b divides h.
        for b in range(3,2+isqrt(2*height)):
            q = b*(b-1)//2
            for h in range(q,height+1,q):
                _mark(bits[0],h+2)
    elif d == 4:
        # The index here is h-⌊k/2⌋ and L=2h-k. Only L>0 needs checking.
        def mark(L):
            _mark(bits[2*(L%2)],(L+1)//2+2)
        for b in range(3,2+isqrt(2*height+1)):
            q = b*(b-2)
            for L in range(q,2*height+1,q):
                mark(L)
        for v in range(1,2+isqrt(2*height+1)):
            a = 1
            while (L := v*(v-2)+2*v*a*(a-1)) <= 2*height:
                if L>0:
                    mark(L)
                a += 1
    else:
        for h in range(0,height+1,d):
            _mark(bits[0],h+2)
        for r in range(1,d):
            for v in range(1,2+d*d//4+isqrt(2*d*height)):
                h = H(d,v*r)-v*(v-1)//2*(r*r//d)
                if h>height:
                    continue
                t = 0
                line = bits[v*r%d]
                while h<=height:
                    _mark(line,h+2)
                    h += v*(r+d*t)
                    t += 1
    return [int.from_bytes(b,"little") for b in bits]


def _partition(mask, two, width):
    """Combine the six candidate conditions for an interval of h with the D≤2 test, counting each position once."""
    unclaimed = (1 << width)-1
    for (e,k),v in zip(ORDER+((3,4),),(*mask,unclaimed)):
        here = unclaimed & v
        unclaimed ^= here
        if not here:
            continue
        if k<=2:
            yield (k,e,k), here
        else:
            yield (2,e,k), here & two
            yield (3,e,k), here & ~two


class _Prefix:
    """Store one prefix count per 64 bits and use hardware population count on the final partial word."""
    def __init__(self, bits, length):
        self.words = memoryview(bits.to_bytes(8*(length//64+1),"little")).cast("Q")
        if sys.byteorder != "little":
            self.words = [int.from_bytes(x.to_bytes(8,"big"),"little") for x in self.words]
        self.cum = array("I",accumulate((x.bit_count() for x in self.words),initial=0))

    def count(self, end):
        q,r = divmod(end,64)
        return self.cum[q]+(self.words[q] & ((1<<r)-1)).bit_count()


def _grid_columns(d, bound):
    result = []
    for j,(mask,two) in enumerate(zip(_tails(d,bound),_two_kinds(d,bound))):
        row = {}
        for key,values in _partition(mask,two,bound+3):
            if d==6 and j==3:
                values &= ~2
            if values & ~1:
                row[key] = values & ~1
        if j==0 and d in (6,7):
            k = 4 if d==6 else 3
            row[(k,4,k)] = 1
        if j==3 and d==6:
            row[(4,3,4)] = 2
        result.append([(key,_Prefix(v,bound+3)) for key,v in row.items()])
    return result


def _integer_columns(height):
    """Take the union where the two index ranges overlap in the second half. Only main term 1 is needed in the first half."""
    def pack(values):
        return tuple(x.to_bytes((height+10)//8,"little") for x in values)
    a = _tails(1,height)[0]
    halves = _tails(4,height)
    divs = _two_kinds(4,height)
    prefix = [(key,_Prefix(v,height+3)) for key,v in
              _partition(a,(1<<(height+3))-1,height+3) if v]
    a = pack([*a,_two_kinds(1,height)[0]])
    halves = [pack([*halves[j],divs[j]]) for j in (0,2)]
    return prefix,a,halves


def _integer_band(flags,k,lo,hi):
    prefix,left,right = flags
    shift = k//2
    start = max(lo,shift-2)
    counts = Counter()
    if lo<start:
        end = min(hi+1,start)
        for key,col in prefix:
            counts[key] = col.count(end+2)-col.count(lo+2)
    if start<=hi:
        width = hi-start+1
        m = [_bits(x,start+2,width) | _bits(y,start+2-shift,width)
             for x,y in zip(left,right[k%2])]
        two = m.pop()
        if start<=shift:
            two |= (1<<(shift-start+1))-1
        for key,v in _partition(m,two,width):
            counts[key] += v.bit_count()
    return counts


def census(limits, *, transitions=False):
    """In order of increasing bound return (bound, counts by triple, first targets by class, changes in whether the share with D_E>D exceeds half)."""
    limits = sorted(set(limits))
    if not limits:
        raise ValueError("Specify at least one upper bound")
    limit = max(limits)
    if limits[0]<1 or limit>10**12:
        raise ValueError("Upper bounds must lie between 1 and 10^12")
    counts, first, changes = Counter(), {}, []
    balance = 0
    missing = (0,0,0)
    marks = iter(limits)
    goal = next(marks)

    def margin(row):
        return sum(n*(1 if k>d else -1) for (d,e,k),n in row.items() if d)

    def update(lo, hi, row, query_band=None):
        nonlocal balance
        if sum(row.values())!=hi-lo+1 or min(row.values())<0:
            raise ArithmeticError((lo,hi,row))
        for key,n in row.items():
            if not n:
                continue
            counts[key] += n
            if key not in first:
                a,b = lo,hi
                while a<b:
                    mid = (a+b)//2
                    if query_band(lo,mid).get(key,0):
                        b = mid
                    else:
                        a = mid+1
                first[key] = a
        if not transitions:
            return
        def visit(a,b,before,after):
            if abs(before)+abs(after)>b-a+1:
                return
            if a==b:
                if (before>0)!=(after>0):
                    changes.append((a,after))
                return
            mid = (a+b)//2
            now = before+margin(query_band(a,mid))
            visit(a,mid,before,now)
            visit(mid+1,b,now,after)
        value = balance+margin(row)
        if abs(balance)<=hi-lo+1:
            visit(lo,hi,balance,value)
        balance = value

    for m in range(1,min(limit,381)+1):
        g = fewest_exceptions(m)
        update(m,m,{(len(simple_witness(m)),exceptions(g),len(g)):1})
        if m==goal:
            yield m,counts.copy(),first.copy(),changes.copy()
            goal = next(marks,None)
    if limit<=381:
        return
    hmax = {d:min(10**6,isqrt(2*limit//d)+5) for d in (2,3,5,6,7)}
    grids = {d:_grid_columns(d,h) for d,h in hmax.items()}
    ints = _integer_columns(isqrt(2*limit)+4)
    forms = [grid(f.cost(2)) for f in FAMILIES]
    prev = 0
    for _,_,i,n,end in records(limit):
        a,prev = max(382,prev+1),end
        if a>end:
            continue
        f = FAMILIES[i]
        if forms[i] is None:
            k = 1+len(set(f.tail))
            row_key = (k,len(f.tail),k)
            def band(x,y):
                assert end-x<=1
                return {missing:int(x<end),row_key:int(y==end)}
        else:
            d,base = forms[i]
            p = base+(n-2)*f.main[0]
            top = H(d,p)
            if d==1:
                def band(x,y):
                    return _integer_band(ints,p,top-y,top-x)
            else:
                assert -2<=top-end<=top-a<=hmax[d]
                columns = grids[d][p%d]
                def band(x,y):
                    hi,lo = top-x+3,top-y+2
                    return {key:col.count(hi)-col.count(lo) for key,col in columns}
        while a<=min(end,limit):
            b = min(end,goal)
            update(a,b,band(a,b),band)
            if b==goal:
                yield goal,counts.copy(),first.copy(),changes.copy()
                goal = next(marks,None)
                if goal is None:
                    return
            a = b+1


def main():
    ap = argparse.ArgumentParser(description="Count targets 1≤M≤X by D_E−D. Here D is the minimum number of distinct positive values and D_E is the minimum under the additional requirement of the fewest exceptions E.")
    ap.add_argument("limits",type=int,nargs="+")
    ap.add_argument("--changes",action="store_true",help="track when the fraction with D_E>D among targets having an exact optimizer crosses one half")
    ap.add_argument("--table",action="store_true",help="list the count and least target for each (D,E,D_E). The triple (0,0,0) denotes N=0 only")
    args = ap.parse_args()
    print('Upper bound X','D_E=D','D_E=D+1','D_E=D+2','N=0','D_E=4',sep='\t')
    for x,counts,first,changes in census(args.limits,transitions=args.changes):
        add = Counter()
        for (d,e,k),n in counts.items():
            if d:
                add[k-d] += n
        print(x,add[0],add[1],add[2],counts[0,0,0],
              sum(n for (d,e,k),n in counts.items() if k==4),sep='\t',flush=True)
        if args.table:
            print("D","E","D_E","Targets","Least target M",sep='\t')
            for key in sorted(counts):
                print(*key,counts[key],first[key],sep='\t')
        if args.changes:
            print("Fraction with D_E>D among targets with N>0  |  Crossings of one half",len(changes)," |  First and last (X, count(D_E>D) minus count(D_E=D)), or [] for no change",changes[:1],changes[-1:])


if __name__=='__main__':
    main()
