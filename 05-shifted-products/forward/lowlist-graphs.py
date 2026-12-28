"""Certificate of the 32 graphs in 28-two.md.  Standard library only."""
from pathlib import Path
from runpy import run_path
from math import isqrt

if not __debug__:
    raise SystemExit("Assertions are required")

grid = run_path(str(Path(__file__).with_name("lowlist-search.py")))
# The 32 tails, in order of increasing scaled coordinate.
groups = [
    "- A Bh AA Ch Dh BAh Bhh CCh ADh Lww GhF Dhh CChh ChhF wwww",
    "oo rr Rww ooh Arr VXt Mww AArr LLww oohh AJDh Lwww JDhh wwwww",
    "Lwwww",
    "wwwwww"
]
ties = {
    (0,"1333","125255"), (0,"33333","4555555555"),
    (1,"13333","1252552555"), (1,"13333","2242552555"),
    (1,"133335","225255255538888"), (1,"333333","445555555555555"),
    (2,"333333","455555555555555")
}

# Squared coordinates are products of rational powers (in fact, integer
# powers) of a_2,a_3,a_4,a_5 and a_2+a_4=2a_3.  Use exponent vectors
# on the multiplicative basis 2,a_2,a_3,a_4,a_5.
def combine(x,y,p=1):
    return tuple(a+p*b for a,b in zip(x,y))
O=(0,)*5
a={1:O, **{i:tuple(int(i==j) for j in range(1,6)) for i in range(2,6)}}
d={1:O, **{i:combine(v,v) for i,v in a.items()}}
y={'o':O, 'z':a[2], 'r':a[3], 'w':a[5], 't':combine((1,0,0,0,0),a[3])}
for char,index,divisor in [
    ('h',3,'z'), ('A',1,'z'), ('B',1,'h'), ('C',2,'h'),
    ('D',4,'h'), ('F',5,'h'), ('G',4,'F'), ('J',3,'D'),
    ('R',1,'w'), ('L',2,'w'), ('M',4,'w'), ('V',2,'t'), ('X',4,'t')
]:
    y[char]=combine(d[index],y[divisor],-1)

def value(x):
    # Numerator and denominator at delta=0.
    l=r=1
    for i,j in zip((2,2,3,4,5),x):
        l*=i**max(j,0)
        r*=i**max(-j,0)
    return l,r

def score(i,j):
    x=combine(y[i],y[j])
    a,b=value(x)
    v=isqrt(a//b)
    if a==b*v*v:
        assert x==d[v]     # exact threshold identity at all small shifts
    return v

def table():
    out=set()
    for g,group in enumerate(groups):
        for word in group.split():
            w=word.replace('-','')
            b=tuple(score('z',i) for i in w)
            q=tuple(score(w[i],w[j]) for j in range(len(w)) for i in range(j))
            assert sum(q)-(sum(b)-1)**2//4==g
            # Strict cost clearance at delta=0, measured in 1/1000.
            v=-1000*sum(b)
            for i in w:
                a,b0=value(y[i])
                v+=isqrt(2*10**6*a//b0)+1
            assert v<grid['R'][min(g,2)][sum(b)%2]-1
            assert len(set(w+'z'))<=5
            out.add((g,b,q))
    assert len(out)==32
    return out

def digits(s):
    return tuple(map(int,s))

def verify():
    valid=table()
    tie={(g,digits(b),digits(q)) for g,b,q in ties}
    found=set(grid['enumerate_graphs']())
    assert valid.isdisjoint(tie) and valid|tie<=found
    stars=found-valid-tie
    assert len(stars)==9
    for g,b,q in stars:
        assert g==2 and b[-1]==3 and sum(b[:-1])>=4
        assert q[1-len(b):]==tuple(2*i for i in b[:-1])
    print('graphs:',len(valid),'ties:',len(tie),'stars:',len(stars))

if __name__=='__main__':
    verify()
