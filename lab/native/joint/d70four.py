from math import gcd
from itertools import combinations, combinations_with_replacement
from math import isqrt
from subprocess import run
from tempfile import TemporaryDirectory
from sys import platform
from pathlib import Path
I=(1,0,0,0,1,0,0,0,1)
def edges(data):
    E={}
    for line in data.splitlines():
        x,*rows=line.split('|')
        def decode(row):
            t=list(map(int,row.split()))
            assert len(t)%10==0
            return [(t[i],tuple(t[i+1:i+10])) for i in range(0,len(t),10)]
        assert len(rows) in (4,6) and int(x) not in E
        E[int(x)]=[decode(row) for row in rows]
        assert all(E[int(x)]) and all(len(row)==1 for row in E[int(x)][:2])
    return E
def mm(A,B):
    return tuple(sum(A[3*i+k]*B[3*k+j] for k in range(3)) for i in range(3) for j in range(3))
def axis(A):
    z=(A[7]-A[5],A[2]-A[6],A[3]-A[1])
    d=gcd(*z)
    assert d
    return tuple(x//d for x in z)
def norm(v):return sum(x*x for x in v)
def tracepath(E,start,p):
    seen={};s=start;M=I;prev=None;edges=[]
    idx=0
    while (s,prev) not in seen:
        seen[s,prev]=len(edges)
        ok=[row[0]for row in E[s][idx:idx+2]if len(row)==1 and (prev==None or any(x%p for x in mm(row[0][1],prev)))]
        if not ok:return None
        s,prev=ok[0]
        edges.append(prev)
    cyc=edges[seen[s,prev]:]
    for M_ in cyc:
        M=mm(M_,M)
    assert (M[0]+M[4]+M[8])%p
    return len(cyc),norm(axis(M))
def norms(E,p):
    R=[tracepath(E,u,p) for u in E]
    assert all(R)
    return {n for l,n in R}

def direct(h):
    for r in combinations_with_replacement(range(7),3):
        if sum(r)%7:continue
        n=sum(r)//7
        t=h-7*n*(n-1)//2+sum(x*y//7 for x,y in combinations(r,2))
        if t<0:continue
        def vals(x):
            return {a*x+7*a*(a-1)//2:x+7*a for a in range(isqrt(2*t//7)+3)}
        X,Y,Z=map(vals,r)
        for x in X:
            for y in Y:
                if x+y>t:break
                z=t-x-y
                if z in Z:
                    b=(X[x],Y[y],Z[z])
                    n,j=divmod(sum(b),7)
                    assert j==0 and 7*n*(n-1)//2-sum(x*y//7 for x,y in combinations(b,2))==h
                    return b
    raise ValueError(h)


# 行内每一项是常数 c 和模 7 的标签乘数 f
rows={
'A':[(19,2)],
'C':[(52,2),(76,3),(124,1)],
'E':[(68,1),(108,2),(132,3)],
'B':[(99,1),(123,3)],
'E11':[(68,1)],
'Z':[(91,1)],
'RA':[(19,2)],'RC':[(76,3)]
}
spec={
'A':'115 S 17353', 'C':'112 S 17353', 'E':'333 S 17353',
'B':'25 B 1353','Z':'124 Z 1353','E11':'333 E11 1733',
'RA':'115 R 175','RC':'112 R 175'
}
def mult(key):
    return 2 if key in ('C','E','E11','RC') else 1
def split(n,p):
    return pow(-n,(p-1)//2,p)==1
def fits(k,c,h):
    n=(56*h+c)//mult(k)
    if k=='B':return split(n,3) and split(n,5) and (split(n,11) or n%11==0)
    if k=='Z':return split(n,3) and split(n,5) and n%7==0
    if k=='E11':return all(split(n,p) for p in (3,7,11))
    if k.startswith('R'):return n%3==0 and all(split(n,p) for p in (5,7,11))
    return all(split(n,p) for p in (3,5,7))

def cover():
    for k,P in rows.items():
        d=mult(k)
        for c,f in P:
            assert c%8==(4 if d==2 else 3)
            assert (f*f*c//d)%7==(0 if k=='Z' else 1 if k=='B' else 6)
            if d==1:
                goals=[(1,1,5)] if k in ('A','RA') else [(0,2,5)] if k=='B' else [(1,2,4)]
            else:
                a,b,l=(1,2,-1) if k in ('C','RC') else (3,3,-3)
                goals=[(a+b,a-b,l)]
            for g in goals:
                for sign in (1,-1):
                    x,y,z=[sign*i*pow(f,-1,7)%7 for i in g]
                    r=[t*4%7 for t in ([x,y]+[z]*d)]
                    assert sum(r)%7==0 and c==49*len(r)-8*sum(a*b%7 for a,b in combinations(r,2))
    for h in range(165):
        assert any(fits(k,c,h) for k,P in rows.items() for c,f in P),h

def report(data,k):
    E=edges(data)
    p=5 if k.startswith('R') else 3
    for A in E.values():
        for ((t,M),) in A[:2]:
            assert t in E and mm(M,tuple(M[3*j+i] for i in range(3)for j in range(3)))==tuple(p*p*v for v in I)
    L=norms(E,p)
    H=set()
    for n in L:
        for c,f in rows[k]:
            h,r=divmod(mult(k)*n-c,56)
            if not r and h>=0 and fits(k,c,h):H.add(h)
    for h in sorted(H):direct(h)
    print(k,len(E),len(L),max(L),sorted(H),flush=True)
    assert (len(E),len(L),max(L))==expected[k]
    return H

expected={
'A':(582,34,41849),'C':(1143,38,66611),'E':(355,18,21209),
'B':(107,9,1691),'E11':(1395,43,163754),'Z':(63,7,5579),
'RA':(847,42,55446),'RC':(1116,36,57441)
}
if __name__=='__main__':
    assert __debug__, '请保留断言'
    cover()
    H=set()
    with TemporaryDirectory() as d:
        exe=Path(d)/('d70four.exe' if platform=='win32' else 'd70four')
        run(['g++','-std=c++17','-O3',str(Path(__file__).with_suffix('.cpp')),'-o',exe.name],cwd=exe.parent,check=True)
        for k in rows:
            result=run([str(exe),*spec[k].split()],stdout=-1,check=True,encoding='ascii')
            H.update(report(result.stdout,k))
    assert len(H)==36 and max(H)==777
    print('OK',len(H),max(H))
