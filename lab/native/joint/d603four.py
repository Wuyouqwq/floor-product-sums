from math import gcd
from pathlib import Path
from itertools import combinations, combinations_with_replacement
from math import isqrt
from tempfile import TemporaryDirectory
from subprocess import run
from sys import platform

ROOT=Path(__file__).resolve().parent

def edges(output):
    E={}
    for line in output.splitlines():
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


# 编号映到第二模数、升幂次序、终图状态数、不同轴范数的个数、最大轴范数。
CASES={
    601:(5,'135',11,4,59),
    603:(5,'13533xyxyxx',1142,63,1708194326),
    605:(7,'1337',656,22,172205),
    611:(5,'1',6,1,59),
    612:(5,'13',108,1,59),
    613:(5,'133',8,2,59),
    619:(7,'13xyxy',230,19,7922),
}

# 每行依次为 j、筛选编号（0 表示直接构造）、N=(a*h+b)/d、重数、c、允许的偏移量。
ROWS=[
    (0,601,12,17,1,111,17,'012 045'),
    (0,601,12,23,1,111,23,'135'),
    (0,603,6,-4,1,211,-8,'244 422'),
    (0,0,12,21,9,111,21,'003'),
    (0,0,6,6,1,211,12,'113 202 404 535'),
    (3,601,12,14,1,111,14,'123 345'),
    (3,603,24,-22,1,211,-11,'214 425'),
    (3,613,12,14,1,111,14,'015 123 345'),
    (3,605,24,-22,1,211,-11,'214 425'),
    (3,611,12,14,1,111,14,'015 123 345'),
    (3,612,12,14,1,111,14,'015 123 345'),
    (3,619,24,-10,1,211,-5,'125 514'),
]

def split(N,p):
    return pow(-N,(p-1)//2,p)==1

def choice(j,h):
    if j==0:
        if h%5 in (1,2):return 0
        if h%2:return 1 if h%5 in (3,4) else 2
        return 3 if h%3==2 else 4
    if h%5 in (0,1):return 5
    if h%5 in (2,4):return 6
    if h%7 in (1,2,4):return 7
    if h%7 in (0,6):return 8
    N=12*h+14
    if split(N,19):return 9
    return 10 if N%19==0 else 11

def check_rows():
    for j,k,a,b,d,m,c,S in ROWS:
        for pat in S.split():
            R=[(3+int(x))%6 for x,t in zip(pat,str(m)) for _ in range(int(t))]
            assert sum(R)%6==j
            assert c==9*len(R)-j*(6-j)-2*sum(x*y%6 for x,y in combinations(R,2))
        assert 12*b==a*c
    done=set()
    for h in range(4*3*5*7*19):
        for j in (0,3):
            i=choice(j,h)
            done.add(i)
            j0,k,a,b,d,*_=ROWS[i]
            N,rem=divmod(a*h+b,d)
            assert j0==j and not rem and N>0
            if i==3:
                assert N%8 in (1,5)
            elif i==4:
                assert N%8 in (2,6) and N%3==0 and N%9 and N%5 in (0,1,4)
            else:
                assert N%3==2
                assert N%8 in {0:(1,5),1:(3,),6:(2,),8:(2,),11:(6,)}.get(i,(2,6))
                if k in (601,603):assert split(N,5)
                if k in (605,613,619):assert split(N,7)
                if k in (605,611,612,613):assert N%5==0
                if k in (611,619):assert split(N,19)
                if k==612:assert N%19==0
    assert done==set(range(len(ROWS)))

def compute(exe,k):
    q,plan,m,c,t=CASES[k]
    cmd=[str(exe),str(k),str(q),plan]
    E=edges(run(cmd,check=True,text=True,stdout=-1).stdout)
    primes=(3,) if k in (611,612,613) else (3,q)
    assert len(E)==m
    assert all(len(row)==2*len(primes) and all(len(col)==1 for col in row) for row in E.values())
    L=norms(E,3,0)
    if len(primes)>1:assert norms(E,q,2)==L
    assert (len(L),max(L))==(c,t)
    print('case',k,len(E),len(L),max(L),flush=True)
    return L

def main():
    if not __debug__:raise RuntimeError('请保留断言')
    check_rows()
    with TemporaryDirectory(dir=ROOT,prefix='d603four.') as tmp:
        exe=Path(tmp)/('d603four.exe' if platform=='win32' else 'd603four')
        run(['g++','-std=c++17','-O3','-pipe',str(ROOT/'d603four.cpp'),'-o',exe.name],cwd=exe.parent,check=True)
        axes={k:compute(exe,k) for k in CASES}
    W=[]
    for i,(j,k,a,b,d,*_) in enumerate(ROWS):
        if not k:continue
        H=[]
        for N in sorted(axes[k]):
            h,rem=divmod(d*N-b,a)
            if h<0 or rem or choice(j,h)!=i:continue
            H.append(h)
            W.append((j,h,direct(h,j)))
        print('row',i+1,H)
    assert len(W)==43 and max(h for j,h,t in W)==284699055
    for j,h,t in W:print(j,h,*t)
    print('OK',len(W),max(h for j,h,t in W))

if __name__=='__main__':
    main()
