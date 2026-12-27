"""分母 5、余数 2 和 3 的三分子构造。依次检查同余覆盖、方向终图、周期轴和原式。"""
from math import isqrt,gcd
from pathlib import Path
from itertools import combinations, combinations_with_replacement
from tempfile import TemporaryDirectory
from subprocess import run
from sys import platform,argv
from shutil import copyfile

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

def mixed(E,P):
    # 对每个素数记一个像空间。尚未使用的素数记 None。
    def step(w):
        u,M=w
        for k,row in enumerate(E[u]):
            if len(row)!=1:continue
            z,B=row[0];q=P[k//2];A=[]
            for p,X in zip(P,M):
                if X is None and p!=q:A.append(None);continue
                if X is None:X=next(B[j::3]for j in range(3) if any(a%p for a in B[j::3]))
                else:X=tuple(sum(x*y for x,y in zip(B[i:i+3],X))%p for i in (0,3,6))
                l=next((a%p for a in X if a%p),None)
                if l is None:break
                A.append(tuple((a*pow(l,-1,p))%p for a in X))
            else:return (z,tuple(A)),B,q
        raise ValueError(u)
    done=set();L=set()
    for u in E:
        w=(u,(None,)*len(P));seen=set()
        while w not in done and w not in seen:
            seen.add(w)
            w=step(w)[0]
        if w in seen:
            t,B,p=step(w)
            while t!=w:
                t,A,_=step(t);B=mm(A,B)
            assert (B[0]+B[4]+B[8])%p
            L.add(norm(axis(B)))
        done.update(seen)
    return L

def direct(h,j):
    for r in combinations_with_replacement(range(5),3):
        if sum(r)%5!=j:continue
        n=sum(r)//5
        t=h-5*n*(n-1)//2-j*n+sum(x*y//5 for x,y in combinations(r,2))
        if t<0:continue
        def vals(x):
            return {a*x+5*a*(a-1)//2:x+5*a for a in range(int(x==0),isqrt(2*t//5)+3)}
        X,Y,Z=map(vals,r)
        for x in X:
            for y in Y:
                if x+y>t:break
                z=t-x-y
                if z in Z:
                    b=(X[x],Y[y],Z[z])
                    n,r0=divmod(sum(b),5)
                    assert r0==j and min(b)>0
                    assert 5*n*(n-1)//2+n*j-sum(x*y//5 for x,y in combinations(b,2))==h
                    return b
    raise ValueError(h,j)

# 归一化三平方的目标，c，j=3 的实际正根余数，乘数 f。
SETS={
    '001':(51,(0,0,1),1),'012':(35,(0,2,4),-2),'011':(43,(0,3,3),2),
    '114':(3,(1,1,4),1),'124':(-21,(1,2,3),2),'112':(-29,(3,4,4),-1)}
def props(row):
    s,*q,steps=row.split()
    c,t,f=SETS[s]
    P=[int(p) for p in q]
    if c%5 in (1,4):P.insert(0,5)
    return s,c,t,f,P
def accept(h,row):
    s,c,t,f,P=props(row)
    n=40*h+c
    return n>0 and all(pow(-n,(abs(p)-1)//2,abs(p)) in ((1,) if p>0 else (0,1)) for p in P)
def checkrow(row,path,summary=True):
    s,c,t,f,P=props(row)
    assert sorted(x*f%5 for x in t)==list(map(int,s))
    for j,sign in ((3,1),(2,-1)):
        r=[3*x*sign%5 for x in t]
        assert sum(r)%5==j and 51-8*sum(x*y%5 for x,y in combinations(r,2))==c
    E=edges(path);P=[p for p in P if p>0]
    assert E and all(len(r)==2*len(P) and all(r) for r in E.values())
    for r in E.values():
        for k,t in enumerate(r):
            p=P[k//2]
            for u,T in t:
                assert u in E
                assert mm(T,tuple(T[3*j+i]for i in range(3)for j in range(3)))==(p*p,0,0,0,p*p,0,0,0,p*p)
    L=mixed(E,P)
    H=sorted((n-c)//40 for n in L if n>=c and (n-c)%40==0 and accept((n-c)//40,row))
    if summary:print(row,len(E),len(L),max(L),len(H),max(H,default=-1),flush=True)
    for h in H:
        for j in (2,3):direct(h,j)
    return len(E),len(L),max(L),H

# 首列是正根目标。除 5 外的建图素数用正数，辅助直线用负数。编码见同名文稿。
ROWS=[
    "124 3 -1010101",
    "112 3 -7 -1011101",
    "112 3 11 -10101",
    "012 3 7 -11212",
    "012 3 11 -11111",
    "012 3 13 -11111",
    "012 3 17 -11111",
    "012 3 19 -11111",
    "012 7 11 -3 -112",
    "011 3 7 13 -111",
    "011 3 7 -11 -1112",
    "124 11 -3 -0001",
    "124 13 -3 -0001",
    "124 17 -3 -0001",
    "124 7 -11 -001",
    "001 7 11 -3 -001",
    "001 11 13 -3 -001",
    "001 7 13 -3 -001",
    "001 13 17 -3 -001",
    "001 13 19 -3 -001",
    "001 17 19 -3 -001",
    "112 3 -13 -1011101",
    "112 11 13 -7 -001",
    "112 11 13 -17 -001",
    "112 11 13 -19 -001",
    "112 11 17 -19 -001",
    "114 7 11 13 -*112",
    "114 7 19 -3 -13 -1g1"
]
MOD=3*7*11*13*17*19
def coverage():
    still=[0];mod=1
    for p in (3,7,11,13,17,19):
        relevant=[row for row in ROWS if all(q==5 or (mod*p)%abs(q)==0 for q in props(row)[-1])]
        still=[k for i in still for k in range(i,p*mod,mod) if not any(accept(k,r) for r in relevant)]
        mod*=p
        print("uncovered",mod,len(still),flush=True)
    assert mod==MOD and not still
    for row in ROWS:
        s,c,t,f,P=props(row)
        assert all(40*MOD%abs(p)==0 for p in P)
        assert len(set(map(abs,P)))==len(P) and all(abs(p) in (3,5,7,11,13,17,19) for p in P)
        assert 40*MOD%8==0 and c%8==3

def paircheck(H):
    # 各列分子按顺序配对后，总和均为 5 的倍数。
    def can(h,r,m):
        c=51-8*sum(x*y%5 for x,y in combinations(r,2))
        n=40*h+c
        x,y,z=[2*(m+(a-m)%5)-5 for a in r]
        if n<x*x+y*y+z*z:return False
        Z={t*t for t in range(z,isqrt(n)+1,10)}
        for i in range(x,isqrt(n-y*y-z*z)+1,10):
            d=n-i*i
            for j in range(y,isqrt(d-z*z)+1,10):
                if d-j*j in Z:return True
        return False
    R=[r for r in combinations_with_replacement(range(5),3) if sum(r)%5==3]
    assert len(R)==7
    for m,want in ((1,[]),(2,[1,4]),(3,[0,1,2,4,6,7,10,12,14,49])):
        bad=[]
        for h in sorted(H):
            if not any(can(h,r,m) and can(h,tuple(-x%5 for x in r),m) for r in R):bad.append(h)
        assert bad==want
        print("pairs",m,bad)

def main():
    if not __debug__:raise RuntimeError("请保留断言")
    coverage()
    if argv[1:]==["--coverage"]:return
    assert all(1<=int(n)<=len(ROWS) for n in argv[1:])
    todo=list(map(int,argv[1:])) or list(range(1,len(ROWS)+1))
    H=set()
    with TemporaryDirectory() as scratch:
        tmp=Path(scratch)
        copyfile(Path(__file__).with_suffix(".cpp"),tmp/"proof.cpp")
        exe=tmp/("proof.exe" if platform=="win32" else "proof")
        run(["g++","-std=c++17","-O3","proof.cpp","-o",exe.name],check=True,cwd=tmp)
        for i in todo:
            row=ROWS[i-1]
            print(">",i,row,flush=True)
            path=tmp/"graph.txt"
            with path.open("wb") as out:run([str(exe),*row.split()],cwd=tmp,check=True,stdout=out)
            a,b,c,h=checkrow(row,path)
            H.update(h)
    if set(todo)==set(range(1,len(ROWS)+1)):paircheck(H)
    print("OK",len(todo),len(H),max(H,default=0))
if __name__=="__main__":main()
