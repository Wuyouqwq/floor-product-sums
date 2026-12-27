"""分母 5，余数 2 和 3 同时只需四个正分子。使用同目录的 d523four.cpp 和 cones.hpp。
旧行复用六项证明、四素数补证中给出的轴范数上界。"""
from math import gcd
from pathlib import Path
from itertools import combinations, combinations_with_replacement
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
            assert len(row)==1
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

# 旧行列出 N=a*h+c，建图素数和已证的轴范数上界。
rows={
    "124": (40,-21,(3,5),728921),
    "28": (20,14,(3,5,7),10421),
    "52": (20,26,(3,5,7),11861),
    "68": (20,-34,(3,5,7),250661),
    "112.7": (40,-29,(3,5,7),3036806),
    "112.11": (40,-29,(3,5,11),118421),
    "v124": (40,-21,(5,7,11),42286),
    "v28": (20,14,(5,7,11),4210729),
    "v52": (20,26,(5,7,11),146214),
    "s28": (20,-14,(5,7,11),45366),
    "s52": (20,-26,(5,7,11),126726),
    "A": (40,-29,(3,5),6345626),
    "B": (20,-30,(3,7),2432870),
}
def which(h):
    u,v=h%7,h%11
    if h%3==2:return "124"
    if h%3==0:return ("52","28","52","68","28","68","52")[u]
    if u in (0,4,5):return "112.7"
    if v in (2,4,5,6,10):return "112.11"
    if u==3:return "A"
    k=(0,1,3,7,8,9).index(v)
    if u in (1,2):return ("s28","v124","v28","v124","v124","v28")[k]
    assert u==6
    return ("s52","v52","B","B","v52","v52")[k]

def coverage():
    assert {which(h) for h in range(231)}==set(rows)
    for h in range(231):
        w=which(h)
        a,c,P,_=rows[w]
        N=a*h+c
        assert N>0 and (N%8==3 if a==40 else N%4==2)
        assert all(pow(-N,(p-1)//2,p)==1 for p in P)
        if w.startswith("s"):assert N%3==0
        if w=="A":assert N%7==0 and N%5==1
        if w=="B":assert N%5==0 and pow(-N,5,11) in (0,1)
    # 两个新检验，均核对 j=2、3。
    for j,eps in ((3,1),(2,-1)):
        for t,m,c in (((3,4,4),(1,1,1),-29),((1,2,2),(2,1,1),-60),((2,1,1),(2,1,1),-60)):
            r=[3*eps*x%5 for x,k in zip(t,m) for _ in range(k)]
            assert sum(r)%5==j
            assert 25*len(r)-4*j*(5-j)-8*sum(x*y%5 for x,y in combinations(r,2))==c

def triples():
    covered=set()
    for h in range(231):
        u,v,w=h%3,h%7,h%11
        conditions=[
            (u==2,-21,(3,5)),
            (u==1 and v in (0,3,4,5),-29,(3,5)),
            (u==1 and w in (2,4,5,6,10),-29,(3,5,11)),
            (u==1 and v in (1,2,4) and w in (1,4,6,7,8),-21,(5,7,11)),
            (u==1 and v in (1,5,6) and w in (0,1,2,6,9),43,(3,7,11)),
            (u==0 and v in (1,2,4) and w in (0,4,6,7,9,10),35,(3,7))]
        for hit,c,P in conditions:
            if not hit:continue
            covered.add(h)
            N=40*h+c
            assert N>0 and N%8==3 and all(pow(-N,(p-1)//2,p)==1 for p in P)
            if c==35:assert pow(-N,5,11) in (0,1)
            if c==-29 and P==(3,5):assert pow(-N,3,7) in (0,1)
    for c,t,f,target in ((43,(0,3,3),2,[0,1,1]),(35,(0,2,4),-2,[0,1,2])):
        assert sorted(f*x%5 for x in t)==target
        for j,eps in ((3,1),(2,-1)):
            r=[3*eps*x%5 for x in t]
            assert sum(r)%5==j and 51-8*sum(x*y%5 for x,y in combinations(r,2))==c
    assert len(covered)==165

def small(j,H):
    # 位 h 为 1 表示存在恰好三个正分子的解，允许删去分子 5。
    mask=(1<<(H+1))-1
    found=0
    for r in combinations_with_replacement(range(5),3):
        n,e=divmod(sum(r),5)
        if e!=j:continue
        d=5*n*(n-1)//2+j*n-sum(x*y//5 for x,y in combinations(r,2))
        assert d>=0
        bits=1<<d
        for t in r:
            a=int(t==0)
            out=0
            while (v:=a*t+5*a*(a-1)//2)<=H:
                out|=bits<<v
                a+=1
            bits=out&mask
        found|=bits
    assert found==mask

def verify(name,path):
    E=edges(path)
    a,c,primes,upper=rows[name]
    assert E and all(len(r)==4 and all(len(t)==1 for t in r) for r in E.values())
    for r in E.values():
        for k,t in enumerate(r):
            u,T=t[0]
            p=primes[k//2]
            assert u in E
            assert mm(T,tuple(T[3*j+i] for i in range(3) for j in range(3)))==(p*p,0,0,0,p*p,0,0,0,p*p)
    L=norms(E,3,0)
    assert L==norms(E,primes[1],2)
    H=sorted((n-c)//a for n in L if (n-c)%a==0 and which((n-c)//a)==name)
    print(name,len(E),len(L),max(L),H,flush=True)
    assert max(L)==upper
    assert (len(E),len(L),H)=={"A":(4411,139,[31,52,157,514,1312]),"B":(1154,24,[121645])}[name]

def main():
    if not __debug__:raise RuntimeError("请保留断言")
    coverage()
    triples()
    H=max((bound-c)//a for a,c,P,bound in rows.values())
    assert H==210535
    for j in (2,3):small(j,H)
    with TemporaryDirectory() as scratch:
        tmp=Path(scratch)
        exe=tmp/("proof.exe" if platform=="win32" else "proof")
        run(["g++","-O3","-std=c++17",str(ROOT/"d523four.cpp"),"-o",exe.name],cwd=exe.parent,check=True)
        for name in ("A","B"):
            path=tmp/name
            with path.open("wb") as out:
                run([str(exe),name],check=True,stdout=out)
            verify(name,path)
    print("OK",231,H)
if __name__=="__main__":main()
