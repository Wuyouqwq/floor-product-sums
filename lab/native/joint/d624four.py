from math import gcd
from pathlib import Path
from itertools import combinations, combinations_with_replacement
from math import isqrt
from tempfile import TemporaryDirectory
from subprocess import run
from sys import platform

ROOT=Path(__file__).resolve().parent

def edges(path):
    E={}
    for line in Path(path).read_text(encoding='utf-8-sig').splitlines():
        x,*rows=line.split('|')
        def decode(row):
            t=list(map(int,row.split()))
            assert len(t)%10==0
            return [(t[i],tuple(t[i+1:i+10])) for i in range(0,len(t),10)]
        assert int(x) not in E
        E[int(x)]=[decode(row) for row in rows]
    return E
def mm(A,B):
    return tuple(sum(A[3*i+k]*B[3*k+j] for k in range(3)) for i in range(3) for j in range(3))
def axis(A):
    z=(A[7]-A[5],A[2]-A[6],A[3]-A[1])
    d=gcd(*z)
    assert d
    return tuple(x//d for x in z)
def norm(v):return sum(x*x for x in v)

def norms(E,p,k):
    def step(w):
        u,A=w
        for row in E[u][k:k+2]:
            if len(row)!=1:continue
            z,B=row[0]
            if A is None or any(x%p for x in mm(B,A)):return z,B
        raise ValueError((p,w))
    done=set()
    L=set()
    for i in E:
        w=(i,None)
        seen={}
        while w not in seen and w not in done:
            seen[w]=len(seen)
            w=step(w)
        if w in seen:
            t=step(w)
            M=t[1]
            while t!=w:
                t=step(t)
                M=mm(t[1],M)
            assert (M[0]+M[4]+M[8])%p
            L.add(norm(axis(M)))
        done.update(seen)
    return L

def direct(h,j):
    for r in combinations_with_replacement(range(6),3):
        if sum(r)%6!=j:continue
        n=sum(r)//6
        t=h-6*n*(n-1)//2-j*n+sum(x*y//6 for x,y in combinations(r,2))
        if t<0:continue
        def vals(x):
            return {a*x+6*a*(a-1)//2:x+6*a for a in range(int(x==0),isqrt(2*t//6)+3)}
        X,Y,Z=map(vals,r)
        for x in X:
            for y in Y:
                if x+y>t:break
                z=t-x-y
                if z in Z:
                    b=(X[x],Y[y],Z[z])
                    n,r0=divmod(sum(b),6)
                    assert r0==j and min(b)>0
                    assert 6*n*(n-1)//2+n*j-sum(x*y//6 for x,y in combinations(b,2))==h
                    return b
    raise ValueError(h,j)


# 每行记录检验编号、第二素数、提升顺序、N 的斜率与常数、终图大小和轴范数统计。
ROWS=[
    (28,5,'135335', 6,14,21,7,554),
    (14,5,'135335', 6,-7,116,17,28694),
    (11,5,'135335',12,11,109,18,570251),
    (22,7,'137337', 6,11,6,3,122),
    (8, 7,'137337', 6,-4,20,5,125),
    (2, 7,'137337', 6,-1,236,31,17153),
    (22,5,'135335', 6,11,2,2,14),
    (17,7,'13373', 12,17,1139,55,405929),
    (114,7,'1575',  6, 7,34,8,1021),
]
def choice(h):
    if h%2==0:return [28,14,28,14,11][h%5],5
    if h%7!=2:return [8,22,0,2,8,22,22][h%7],7
    return [(22,5),(17,7),(17,7),(22,5),(114,7)][h%5]

def primes(k,q):
    return [3,7,5] if k==17 else [5 if k==114 else 3,q]

def check():
    data={r[:2]:r[3:5] for r in ROWS}
    assert set(map(choice,range(140)))==set(data)
    for h in range(140):
        k,q=choice(h)
        a,c=data[k,q]
        N=a*h+c
        parity={2:(1,5),8:(2,6),11:(3,),14:(1,5),17:(5,),22:(1,5),28:(2,6),114:(1,5)}
        assert N>0 and N%8 in parity[k] and N%3==(1 if k==114 else 2)
        assert all(pow(-N,(p-1)//2,p)==1 for p in primes(k,q))
    patterns={28:'335',14:'124 255 522',11:'113',22:'035 302',8:'002 115 424',
              2:'415',17:'344',114:'011 100'}
    for k,q,_,a,c,*_ in ROWS:
        for row in patterns[k].split():
            for j,s in [(2,1),(4,-1)]:
                r=[(3+s*int(x))%6 for x in row]
                if a==6:r.insert(0,r[0])
                assert sum(r)%6==j
                assert c*(12//a)==9*len(r)-8-2*sum(x*y%6 for x,y in combinations(r,2))

def report(E,row):
    k,q,_,a,c,m,n,t=row
    pp=primes(k,q)
    assert len(E)==m
    assert all(len(R)==2*len(pp) and all(len(L)==1 for L in R) for R in E.values())
    L=norms(E,pp[0],0)
    for i,p in enumerate(pp[1:],1):
        assert L==norms(E,p,2*i)
    assert (len(L),max(L))==(n,t)
    H={(v-c)//a for v in L if v>=c and (v-c)%a==0 and choice((v-c)//a)==(k,q)}
    for h in H:
        for j in (2,4):direct(h,j)
    print(k,q,m,n,t,sorted(H),flush=True)
    return H

if __name__=='__main__':
    if not __debug__:raise RuntimeError('请保留断言')
    check()
    with TemporaryDirectory() as tmp:
        exe=Path(tmp)/('verify.exe' if platform=='win32' else 'verify')
        graph=Path(tmp)/'g.txt'
        run(['g++','-std=c++17','-O3',str(ROOT/'d624four.cpp'),'-o',exe.name],cwd=exe.parent,check=True)
        H=set()
        for row in ROWS:
            with graph.open('wb') as out:
                run([str(exe),*map(str,row[:3])],stdout=out,check=True)
            H.update(report(edges(graph),row))
        assert len(H)==25 and max(H)==2859
        print('OK',len(H),max(H))
