"""Compare the forward implementation with the companion inverse theorem.

Run python -B crosscheck.py in forward/. Keep inverse/ beside forward/.
No third-party packages, floating point or generated inputs are needed.
"""
import argparse
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys

sys.dont_write_bytecode = True


def configure():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path,
                        default=Path(__file__).resolve().parent.parent)
    parser.add_argument("--forward", "--atlas", dest="atlas", type=Path,
                        default=Path(__file__).resolve().parent)
    opts = parser.parse_args()
    sys.path[:0] = [str(opts.atlas), str(opts.root / "inverse")]
    if not __debug__:
        raise RuntimeError("Disable -O to run the checks.")
    import shifted, inverse
    from stability import query_catalogue
    assert Path(shifted.__file__).resolve().parent == opts.atlas.resolve()
    return shifted, inverse, query_catalogue


def convert(v):
    return tuple((n, x) for x, n in v)


def bracket(price, bits=196):
    """Bracket the squared price by rationals. Include a rational threshold exactly."""
    x, y = price
    z = 1 << bits
    q = x*y
    n = isqrt(q.numerator*q.denominator)
    if n*n == q.numerator*q.denominator:
        hi = x+y+2*F(n, q.denominator)
        return hi-F(1,z), hi
    a = isqrt(q.numerator*z*z//q.denominator)
    lo = x+y+2*F(a,z)
    return lo, lo+F(2,z)


def check_fixed():
    count = 0
    for c in (F(1,10**9), F(1,65), F(1,8), F(1,3)):
        a = {i:(i-c)/(1-c) for i in range(1,8)}
        expected = {(d,convert(v)) for d,v in ref.fixed_tails(a)}
        actual = {(d,tail) for d in (2,3,5,6) for r in range(d)
                  for _,_,tail in s.special(d,r,a)}
        actual.update((4,s.paired(i,1+i%2,a[3]**2/a[4])) for i in (2,3,4,5))
        assert actual == expected and len(actual) == 28, expected ^ actual
        for d,tail in expected:
            for n in (0,1,19,10**110):
                w = s.pack((n,a[d]), *tail)
                cost = inv.price(convert(w))
                lo,hi = bracket(cost)
                assert not s.fits(w,lo) and s.fits(w,hi)
                assert s.padded(a[d],tail,hi) == w, (c,d,n,w)
                prev = s.pack((n-1,a[d]), *tail) if n else None
                assert s.padded(a[d],tail,lo) == prev, (c,d,n,w)
                count += 1
    print("fixed tails", count)


def index_score(d, P, word, ones):
    left = P-sum(word)-ones
    assert left>=0 and not left%d and ones>=0
    main = left//d
    return (d*s.C(main)+main*(P-left)+
            sum(i*j//d for i,j in combinations(word,2)))


def check_integer():
    """Check the 38 templates by main count and length."""
    count = 0
    overrides = set()
    small = set()
    c = F(1,2001)
    for d,menu in ref.TABLE.items():
        a = (d-c)/(1-c)
        for P in range(1,181):
            best = [-1]*(P+1)
            for digits in menu:
                word = tuple(map(int,digits))
                Q = P-sum(word)
                for n in range(Q//d+1):
                    ones = Q-n*d
                    length = n+ones+len(word)
                    best[length] = max(best[length],index_score(d,P,word,ones))
            running = -1
            for length in range(P,(P-1)//d,-1):
                running = max(running,best[length])
                need = d*length-P
                if not need:
                    word = tuple(map(int,s.BASES[d][0])) if d in s.BASES else ()
                    points = index_score(d,P,word if sum(word)<=P else (),0)
                else:
                    n = (need+d-2)//(d-1)
                    n += (P-n)%d
                    slack = ((d-1)*n-need)//d
                    t2 = (P-length*c)**2 / ((1-c)*(d-c))
                    assert s.levels(d,t2,a,c/(1-c)) == (P-1,P,n,slack)
                    q,word = s.correction(d,slack,n,P)
                    total = n+d*q
                    assert ((P-total)//d + len(word)+total-sum(word))>=length
                    points = index_score(d,P,word,total-sum(word))
                    if q:
                        overrides.add((d,n,q,slack))
                if not need and points!=running and P<14:
                    small.add((d,P,points,running))
                    continue
                assert points == running, (d,P,length,points,running)
                count += 1
            j = P%d
            plain = tuple(map(int,s.BASES[d][j])) if d in s.BASES else ()
            if d not in s.BASES or sum(plain)>P:
                plain = (j,) if j else ()
            points = index_score(d,P,plain,0)
            if points!=max(best):
                small.add((d,P,points,max(best)))
    assert small <= {(6,6,0,1),(7,7,0,1)}, small
    print("integer budgets",count,"distinct corrections",len(overrides),
          "small-index bonus omissions",sorted(small))


def check_exact(M,c):
    """Check the threshold for meeting or exceeding M, including overshoots."""
    k,_,rows,wins = inv.solve(M,c)
    optimum = inv.price(rows[wins[0]])
    lo,hi = bracket(optimum)
    assert inv.compare((lo,0),optimum)<0<=inv.compare((hi,0),optimum)
    got = []
    for t2 in (lo,hi):
        val,w,name,reason,upper = s.evaluate(t2,c)
        assert val==ref.score(c,convert(w)) and val<=upper, (M,c,t2,val)
        assert reason and upper==val, (M,c,t2,val,upper,reason)
        assert inv.compare(inv.price(convert(w)),(t2,0))<=0
        got.append((val,w,name,reason))
    assert got[0][0]<M<=got[1][0], (M,c,k,wins,got)
    if inv.compare(inv.price(convert(got[1][1])),optimum)>0:
        assert any(s.score(w,c)>=M and inv.compare(inv.price(convert(w)),optimum)<=0
                   for _,w in s.candidates(s.floor_sqrt(hi),hi,c)), (M,c,got)
    return tuple(wins),got[1][2],int(not got[1][3])


def check_exceptions():
    for M,n,l,win,left,right in [
            (93,8,5,F(1,16),92,96), (213,12,7,F(1,50),212,216),
            (1894,38,13,F(3,500),1893,1900), (1895,38,13,F(3,500),1893,1900)]:
        q = ref.main_index(M,2)
        assert q==2*n+l and inv.inverse_word(2,q,M)==("",l)
        for c in (F(1,10**9),F(1,100),F(1,20),F(1,8)):
            a=(2-c)/(1-c)
            w=s.paired(n,l,a)
            t2=(n*a+l)**2/a
            assert s.score(w,c)>=M and s.fits(w,t2)
            assert s.evaluate(t2,c)[0]>=M
        a=(2-win)/(1-win)
        t2=(n*a+l)**2/a
        w=s.paired(n,l,a)
        assert s.levels(2,t2,a,win/(1-win))==(q-1,q,l,0)
        assert ("d=2 extra",w) in s.candidates(s.floor_sqrt(t2),t2,win)
        assert check_exact(M,win)[0]==(2,)
        assert s.evaluate(t2-F(1,10**50),win)[0]==left
        assert s.evaluate(t2,win)[0]==right
    print("four corrected integer words passed")


def check_inverse():
    count = gaps = 0
    examples = {}
    shifts = (F(1,10**11),F(1,1000),F(1,65),F(1,20),F(1,8),F(1,5),
              F(1,3),F(1,2),F(999,1000))
    extra = (67,68,91,92,93,94,125,211,212,213,214,380,381,382,
             1893,1894,1895,1896)
    for c in shifts:
        for M in (*range(1,67),*extra):
            wins,branch,uncertain = check_exact(M,c)
            count += 1
            gaps += uncertain
            if M in (67,93,213,381,1894,1895):
                examples.setdefault(M,set()).add((wins,branch))
    for c in (F(1,10**25),F(1,100),F(1,12)):
        for M in range(67,221):
            _,_,uncertain = check_exact(M,c)
            count += 1
            gaps += uncertain
    print("target thresholds",count,"unproved",gaps)
    for M,branches in examples.items():
        print(M,sorted(branches))


if __name__ == "__main__":
    s,inv,ref = configure()
    check_fixed()
    check_integer()
    check_exceptions()
    check_inverse()
