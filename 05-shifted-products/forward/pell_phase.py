"""Finite torus certificates using exact rational arithmetic."""
from fractions import Fraction as F
from math import ceil, floor, isqrt

N = 600
TESTS = [
    (234, [(11,5), (7,3)]),
    (270, [(9,3), (13,5), (7,1)]),
    (270, [(11,3), (9,1)]),
]


def grid(levels):
    forms = [(a, sign*b, low) for (a,b), low in levels.items() for sign in (1,-1)]
    # Does the whole open cell force a phase into (low/N,1-1/N)?
    def forced(i, j):
        for a, b, low in forms:
            left = (a*i+b*j+min(b,0)) % N
            if low <= left and left+a+abs(b) <= N-1:
                return True
        return False
    cells = {(i,j) for i in range(N) for j in range(N) if not forced(i,j)}
    offsets = [(a,b) for a in range(11) for b in range(19)
               if -7 < 7*a-4*b < 5 and -7 < 7*b-12*a < 13]
    def next_cells(i,j):
        return [((7*i+4*j+a) % N, (12*i+7*j+b) % N) for a,b in offsets]
    counts = [len(cells)]
    while True:
        edges = [(c,t) for c in cells for t in next_cells(*c) if t in cells]
        keep = {c for c,t in edges} & {t for c,t in edges}
        if keep == cells:
            break
        cells = keep
        counts.append(len(cells))
    return cells, edges, counts


def verify(low, seeds):
    levels = {p:low[p] for p in seeds} if isinstance(low, dict) else dict.fromkeys(seeds, low)
    cells, _, counts = grid(levels)
    for i,j in cells:
        if any(v % 25 not in (0,24) for v in (i,j)):
            raise ArithmeticError("not close to a rational point", i,j)
    print(levels if isinstance(low, dict) else low, counts)


def norm22():
    # The four pairs of recurrence digits determine the outgoing edges.
    states = {(h,q) for h in range(-2,3) for q in range(-1,3)}
    counts = [len(states)]
    while True:
        edges = {((h,q), (2*h-3*q-d+4*e, -h+2*q+2*d-3*e))
                 for h,q in states for d in (0,1) for e in (0,1)}
        edges = {(x,y) for x,y in edges if y in states}
        keep = {x for x,y in edges} & {y for x,y in edges}
        if keep == states:
            break
        states = keep
        counts.append(len(states))
    cycle = [(-1,0), (1,0), (1,1), (-1,1)]
    want = set(zip(cycle, cycle[1:]+cycle[:1])) | {((0,q),(0,q)) for q in (0,1)}
    if counts != [20,8,6] or edges != want:
        raise ArithmeticError("norm 22 state graph")
    print("norm 22", counts)


def interior():
    A,B,C,D,E,G = (7,3),(11,5),(9,3),(11,3),(7,1),(13,5)
    levels = {A:230, B:230, C:258, D:270, E:258, G:258}
    for pair in [(A,B), (A,D), (B,C), (A,E), (A,G), (C,E)]:
        verify(levels, pair)

    # The exceptional mixed graph uses a lift modulo (1/2,1/2).
    cells, edges, counts = grid({A:230, C:240})
    def lift(cell):
        i,j = cell
        d = 300*((i+1)//300)
        return i-d, (j-d+300)%600-300
    sites = {(i,min(abs(j),abs(j+1))) for i,j in map(lift,cells)}
    if len(cells) != 56 or sites != {
        (-1,0),(0,0),(3,5),(3,6),(7,0),
        (49,85),(49,86),(50,85),(53,79),(53,80),
        (92,0),(93,0),(199,0),(200,0)
    }:
        raise ArithmeticError("mixed graph sites")
    def label(i,j):
        if i < 49:
            return "O"
        if i < 92:
            return "P" if j >= 0 else "N"
        return "Z" if i < 199 else "R"
    moves = set()
    for x,y in edges:
        i,j = lift(x)
        u,v = lift(y)
        # The translation is a multiple of 1/2. Record twice each component.
        a = (7*i+4*j-u+150)//300
        b = (12*i+7*j-v+150)//300
        moves.add((label(i,j)+label(u,v), a,b))
    if moves != {("OO",0,0), ("OP",0,0), ("NO",0,0), ("NP",0,0),
                 ("PZ",2,4), ("ZN",2,4), ("RR",4,8)}:
        raise ArithmeticError("mixed graph translations")
    print("mixed graph", counts, len(edges), "edges")


def threshold(j):
    scale = 10**14
    (q,s,r) = (F(isqrt(i*scale**2), scale) for i in (2,3,5))
    d = F(1,scale)
    low = [0, 13/(r+d)-5, 4*r-8, 1][j]
    high = [0, 13/r-5, 4*(r+d)-8, 1][j]
    return q*(3*s+1+2*low)/8-1, (q+d)*(3*(s+d)+1+2*high)/8-1


def exclude_equality(j, a, b):
    low, high = threshold(j)
    # u=(h+alpha-b*v)/a. Retain possible v in [l,r] after one more form C*u+D*v.
    def restrict(intervals, C, D):
        out = []
        slope = a*D-C*b
        if not slope:
            raise ArithmeticError("parallel form")
        for h,l,r in intervals:
            x,y = sorted((C*(h+low), C*(h+high)))
            lo,hi = sorted((l*slope,r*slope))
            for n in range(ceil((x+lo)/a-high),floor((y+hi)/a)+1):
                left,right = sorted(((a*n-y)/slope,(a*(n+high)-x)/slope))
                if max(l,left) <= min(r,right):
                    out.append((h,max(l,left),min(r,right)))
        return out
    cells = restrict([(h,F(0),F(1)) for h in range(a)],a,-b)
    counts = [len(cells)]
    A,B = 1,0
    for i in range(1,6):
        A,B = 7*A+12*B,4*A+7*B
        for d in (b,-b):
            for w in (B,-B):
                cells = restrict(cells, a*A+3*d*w, d*A+a*w)
        counts.append(len(cells))
        if not cells:
            print(j, (a,b), counts)
            return
    raise ArithmeticError("unresolved phase")


if __name__ == "__main__":
    for low, seeds in TESTS:
        verify(low, seeds)
    for data in [(1,11,5), (2,9,3), (2,13,5), (3,11,3)]:
        exclude_equality(*data)
    norm22()
    interior()
