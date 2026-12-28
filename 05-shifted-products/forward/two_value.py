"""Parts IV and V. Exact onset, witness and finite certificate. Python 3.9+.

    python -B two_value.py            # verify and print the certificate
    python -B two_value.py .0115      # return the last (k,n,l) or None

Use exact input strings or fractions. The last witness is one attaining
an excess over the stable answer, possibly after an earlier such excess.
None means the last exceptional row is 4 (a binary construction).
"""
from fractions import Fraction
from math import isqrt

FULL = [(6,4,1), (8,5,2), (11,7,2), (13,8,3), (20,12,5),
        (23,15,3), (28,19,2), (30,19,5), (45,31,2), (74,51,3)]
FIRST = [(16,11,1), (18,11,4)]
SECOND = [(115,79,5), (132,92,3), (161,113,2), (260,183,2)]
D = 10**6

# k, N, L, B and lower numerator. Each endpoint solves N*q + L/q = B.
RECORDS = (
    (16, 9, 1, 14, 161002),
    (18, 9, 4, 16, 153286),
    (20, 12, 5, 21, 129189),
    (23, 15, 3, 24, 123821),
    (28, 19, 2, 29, 102230),
    (30, 19, 5, 31, 93217),
    (35, 23, 4, 36, 80536),
    (40, 27, 3, 41, 72127),
    (45, 31, 2, 46, 66145),
    (47, 31, 5, 48, 58653),
    (52, 35, 4, 53, 54948),
    (57, 39, 3, 58, 52112),
    (59, 39, 6, 60, 45448),
    (64, 43, 5, 65, 43841),
    (69, 47, 4, 70, 42551),
    (74, 51, 3, 75, 41493),
    (76, 51, 6, 77, 36070),
    (81, 55, 5, 82, 35618),
    (86, 59, 4, 87, 35237),
    (98, 67, 5, 99, 30389),
    (103, 72, 2, 104, 29582),
    (115, 75, 6, 111, 26520),
    (127, 87, 6, 128, 23759),
    (132, 88, 4, 128, 23220),
    (144, 100, 4, 145, 21247),
    (156, 108, 5, 157, 19223),
    (161, 109, 3, 157, 18872),
    (173, 121, 3, 174, 17681),
    (185, 128, 6, 186, 16457),
    (202, 141, 4, 203, 15405),
    (214, 149, 5, 215, 14234),
    (231, 162, 3, 232, 13514),
    (243, 169, 6, 244, 12724),
    (255, 177, 7, 256, 11848),
    (260, 179, 3, 256, 11584),
    (272, 190, 5, 273, 11407),
    (284, 198, 6, 285, 10676),
    (301, 211, 4, 302, 10359),
)

def score(k,n,l):
    return n*(n+l-1)-k*(k-1)//2

def affordable(v, a, denominator=D):
    # q^2 = (2*denominator-a)/(denominator-a), n*q + l/q < b
    n,l,b = v
    x,y = 2*denominator-a,denominator-a
    return (n*x+l*y)**2 < b*b*x*y

def cut(v):
    # The first grid point at which the strict quadratic test fails.
    n,l,b = v
    assert 2*n>l and n>0 and l>=0 and b>0
    low,high = -1,D-1
    assert not affordable(v,high)
    while high-low>1:
        mid = (low+high)//2
        if affordable(v,mid):
            low = mid
        else:
            high = mid
    return high

def test(u):
    k,n,l = u
    if u in FIRST:
        return n-2,l,k-2
    if u in SECOND:
        return n-4,l+1,k-4
    return n,l,k+1

def minimum(k,n,j):
    return max(0, (k*(k-1)//2+j+n-1)//n-n+1)

def possible(k,n,l):
    # n*sqrt(2)+2*l/3 < k+1
    b = 3*(k+1)-2*l
    return b>0 and 18*n*n < b*b

def certified_ranges():
    """Yield (first k,last k,j,N,L,B,lower numerator) for 14..301.

    For each integer k in that interval the last two-value witness is
    < k iff c >= c0, within .01 <= c < .2. The exact c0 is determined by
    N*q + L/q = B (larger root), c0=(q*q-2)/(q*q-1).
    D=1_000_000 and numerator/D < c0 <= (numerator+1)/D.
    """
    cases = []
    for u in FULL+FIRST+SECOND:
        if u[0]>=14:
            cases.append((u[0],*test(u)))
    for k in range(14,351):
        for n in range(1,isqrt((k+1)**2//2)+1):
            l = minimum(k,n,3)
            if possible(k,n,l):
                cases.append((k,n,l,k+1))
    rows = sorted((cut((n,l,b)),k,n,l,b) for k,n,l,b in cases
                  if affordable((n,l,b),10000))
    start = 14
    while start<=301:
        a,k,n,l,b = max(row for row in rows if row[1]>=start)
        for v,j,x,y,w in rows:
            if j>=start and v==a:
                assert (x,y,w)==(n,l,b), (start,a,k,n,l,b,j,x,y,w)
        yield start,k,k,n,l,b,a-1
        start = k+1

def _two_radicals_floor(x,y):
    b = isqrt(x)+isqrt(y)
    d = (b+1)**2-x-y
    return b + int(d<=0 or d*d<=4*x*y)

def _pell_candidates(u,v):
    """One-percent inversion, c=u/v. Yield at most 68 candidate triples."""
    a = (6*v-_two_radicals_floor(8*v*v,25*u*v)+u-1)//u
    low = max(a,300,(293*v+100*u-1)//(100*u))
    high = (6*v-isqrt(8*v*v)-1)//u
    P,Q = 1,0
    while 100*u*Q*Q<169*v:
        P,Q = P+2*Q,P+Q
    L = isqrt(2*Q*Q*(2*a-1)**2)//2
    inv = pow(P,-1,Q)
    for h in range(-1,16):
        k0 = a+(-L-h)*inv%Q
        for k in range(k0,high+1,Q):
            if k<low:
                continue
            target = 2*k*(k-1)+12
            m = isqrt(target-1)+1
            d = isqrt(m*m-target)
            l = d+1-(d-m)%2
            yield k,(m+1-l)//2,l

def last_witness(c):
    """Largest witnessed row k>=5, with high and low counts, or None."""
    c = Fraction(c)
    if not 0<c<1:
        raise ValueError("The shift must lie strictly between 0 and 1.")
    u,v = c.numerator,c.denominator
    if 100*u>v:
        special = {row[0]: row for row in FULL + FIRST + SECOND}
        for k, n, l, b, _ in reversed(RECORDS):
            if affordable((n, l, b), u, v):
                return special.get(k, (k, n, l))
        for row in reversed(FULL[:4]):
            if affordable(test(row), u, v):
                return row
        return None
    candidates = list(_pell_candidates(u,v))
    assert len(candidates)<=68
    return max(row for row in candidates if affordable(test(row),u,v))


def onset(c):
    """Least nonnegative k from which every normalized row is stable."""
    hit = last_witness(c)
    return 5 if hit is None else 1 + hit[0]


def first_win(c):
    """Earliest strict winner on the last row. None means the binary row 4."""
    c = Fraction(c)
    hit = last_witness(c)
    if hit is not None and hit[0] == 173 and affordable(
            (116, 6, 169), c.numerator, c.denominator):
        return (173, 120, 5)
    return hit


def check_cover():
    """Check the 32 intervals covering the upper end of the 68-test range."""
    k_prev = 293
    gaps = []
    for k in (301,313,330,342,354,371,383,400,
              412,429,441,470,499,511,540,569,
              598,610,639,668,709,738,779,837,
              878,919,977,1018,1076,1146,1216,1286):
        z = 2*k*(k-1)+12
        m = isqrt(z-1)+1
        ell = isqrt(m*m-z)
        ell += 1-(ell-m)%2
        assert m+1 > 2*ell
        u, v = 293, 100*k_prev
        gap = 4*(k+1)**2*(v-u)*(2*v-u)-((2*v-u)*(m+1)-u*ell)**2
        gaps.append((gap, k))
        k_prev = k
    assert min(gaps) == (2645876336, 470)


def check_alternative():
    fixed={k:(n,l) for k,n,l in FULL+FIRST+SECOND}
    hi=(D+699)//700
    exceptions=[]
    for k in range(2450,12,-1):
        z=2*k*(k-1)+12
        m=isqrt(z-1)+1
        L=isqrt(m*m-z)
        L-=(L-m)%2
        n,l=(m-L)//2,L+1
        g=(m*m-L*L-2*k*(k-1))//4
        b=cut((n,l,k+1))
        if k in fixed:
            r,s=fixed[k]
            assert r*(r+s-1)-k*(k-1)//2<=s
            assert b<cut(test((k,r,s)))
            b=cut(test((k,r,s)))
        elif g>l:
            assert g-l<=2
            v=(n-3,l+2,k-2) if g-l==1 else (n-5,l+3,k-4)
            if cut(v)>=hi:
                exceptions.append((k,n,l,g,hi,cut(v),b))
        hi=max(hi,b)
    assert exceptions==[(173,121,3,5,16458,17463,17682)]


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the proof checks.")
    check_cover()
    check_alternative()
    blackspots = []
    expected = []
    for start, last, k, n, l, b, low in certified_ranges():
        assert k == last
        expected.append((k, n, l, b, low))
        # Uniform constants in Part IV, Sections 4 and 5.
        if k >= 35:
            assert max(35, start)*low >= 2596572 and low < 100000
        if k != 74:
            gap = 260 if k < 74 else 367
            assert 317157000 > (low + 1)*(100*k + gap)
        if (start-1)*low < 2590000 and start-1 >= 35:
            blackspots.append(start-1)
        assert (start-1)*low >= 2000000
    assert tuple(expected) == RECORDS
    assert blackspots == [35, 47, 59]
    large = []
    for k in range(5,30):
        for n in range(1,(2*(k+1)-1)//3+1):
            l = minimum(k,n,1)
            if 4*l<=9*n:
                stays = 9*n+4*l < 6*(k+1)
            else:
                stays = 4*n*l < (k+1)**2
            if stays:
                assert 4*(l+1)<=9*n and 9*n+4*(l+1)>=6*(k+1)
                large.append((k,n,l))
    assert large==[(5,3,2),(6,4,1),(8,5,2),(11,7,2)]
    active = sorted(FULL+FIRST+SECOND)
    fixed = []
    for u in active:
        k,n,l = u
        assert score(*u) == (1 if k in (6,11,16,18) else 2)
        b = cut(test(u))
        fixed.append((k,b))
        if k>=13:
            if u in FIRST:
                # at 0.10 the cost is below k + 0.74
                assert affordable((100*n,100*l,100*k+74),100000)
            elif u in SECOND:
                assert affordable((100*n,100*l,100*k+87),10000)
                assert 10000<b<31000
            else:
                assert affordable((100*n,100*l,100*k+81),31000)
                assert b>31000
    assert all(k<j and b>d for (k,b),(j,d) in zip(fixed,fixed[1:]))

    thirds = []
    lower = []
    for k in range(13,351):
        for n in range(1,isqrt((k+1)**2//2)+1):
            l = minimum(k,n,3)
            if possible(k,n,l):
                b = cut((n,l,k+1))
                if b>0:
                    thirds.append((k,b,n,l))
            if k<14 or k>260:
                continue
            for j in (1,2):
                l = minimum(k,n,j)
                if not possible(k,n,l) or score(k,n,l)!=j:
                    continue
                assert 2*n-l>=18
                if (k,n,l) in active:
                    continue
                upper = cut((n,l,k+1))
                extra = cut((n-2,l,k-2) if j==1 else (n-4,l+1,k-4))
                b = min(upper,extra)
                if b>0:
                    lower.append((k,b,n,l))

    refs = fixed+[(k,b) for k,b,_,_ in thirds]
    for k,b,n,l in lower:
        assert any(j>=k and d>b for j,d in refs), (k,n,l,b)
    # Every listed addition is necessary. Test at (b-1)/D near its upper end.
    for k,b in fixed:
        assert 351*(b-1)>35*D//10
        if k>=13:
            assert all(j<k or d<b for j,d,_,_ in thirds), k
    # The next three-point record is exactly k=272 with (190,5).
    key=(272,cut((190,5,273)),190,5)
    assert key in thirds
    assert all(j<260 or (j,d,n,l)==key or d<key[1]
               for j,d,n,l in thirds)
    assert 351*(key[1]-1)>35*D//10
    # D_*=17 cannot occur in the required gap.
    for k in range(261,936):
        m=isqrt(2*k*(k-1))+1
        assert 2*m*m-(2*k-1)**2 != 17
    print("fixed",fixed)
    print("discarded positive upper endpoints",len(lower))
    print("next three-point record",key)
    assert len(list(certified_ranges())) == 38
    for k,b in fixed:
        assert last_witness(Fraction(b-1,D))[0] == k
    assert last_witness(".0115") == (260,183,2)
    assert last_witness(".01") == (301,211,4)
    assert first_win(".0165") == (173,120,5)
    assert onset("1/65") == 203
    assert onset(".2") == 12
    print("PASS: all 38 threshold intervals, 16 corrections and 32 covering intervals")

if __name__=="__main__":
    import sys
    if len(sys.argv)==1:
        main()
    else:
        print("k0 =",onset(sys.argv[1]))
        print("witness =",last_witness(sys.argv[1]))
        print("earliest =",first_win(sys.argv[1]))
