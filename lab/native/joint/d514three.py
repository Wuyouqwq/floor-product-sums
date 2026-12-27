"""分母 5，余数 1、4 两列的三分子构造。先验同余覆盖，再逐图提取周期轴并代回原式。"""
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

def sweep(E,P):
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
        return None
    done=set();L=set()
    for u in E:
        w=(u,(None,)*len(P));seen=set()
        while w not in done and w not in seen:
            if step(w) is None:break
            seen.add(w)
            w=step(w)[0]
        if w not in done and w not in seen:continue
        if w in seen:
            t,B,p=step(w)
            while t!=w:
                t,A,_=step(t);B=mm(A,B)
            assert (B[0]+B[4]+B[8])%p
            L.add(norm(axis(B)))
        done.update(seen)
    bad={i for i in E if (i,(None,)*len(P)) not in done}
    
    while bad:
        b={i for i in bad if all(any(y in bad for y,t in w)for w in E[i])}
        if b==bad:break
        bad=b
    return L,bad

def mixed(E,P):
    L=set()
    while E:
        old=len(E)
        for _ in range(len(P)):
            P=P[1:]+P[:1]
            E={i:r[2:]+r[:2]for i,r in E.items()}
            V,W=sweep(E,P)
            L.update(V)
            E={i:[[x for x in r if x[0]in W]for r in R]for i,R in E.items()if i in W}
            assert all(all(r) for r in E.values())
            if not E:break
        if len(E)==old:raise ValueError(len(E))
    return L

def paired(h,m):
    def solve(r,j):
        n=sum(r)//5
        t=h-5*n*(n-1)//2-j*n+sum(x*y//5 for x,y in combinations(r,2))
        if t<0:return None
        def vals(x):
            return {a*x+5*a*(a-1)//2:x+5*a for a in range(int(x<m),isqrt(2*t//5)+3)}
        X,Y,Z=map(vals,r)
        for x in X:
            for y in Y:
                if x+y>t:break
                z=t-x-y
                if z in Z:
                    b=(X[x],Y[y],Z[z])
                    n,r0=divmod(sum(b),5)
                    assert r0==j and min(b)>=m
                    assert 5*n*(n-1)//2+n*j-sum(x*y//5 for x,y in combinations(b,2))==h
                    return b
    for r in combinations_with_replacement(range(5),3):
        if sum(r)%5!=1:continue
        b=solve(r,1)
        if b:
            c=solve([(-a)%5 for a in r],4)
            if c:
                assert all((x+y)%5==0 for x,y in zip(b,c))
                return b,c
    return None

def small_pair(H):
    mask=(1<<(H+1))-1
    def bits(r,j):
        n=sum(r)//5
        base=5*n*(n-1)//2+j*n-sum(x*y//5 for x,y in combinations(r,2))
        b=1
        for x in r:
            a=int(x<3)
            shifted=0
            while (d:=a*x+5*a*(a-1)//2)<=H-base:
                shifted|=b<<d
                a+=1
            b=shifted&((1<<(H-base+1))-1)
        return b<<base if base>=0 else b>>(-base)
    found=0
    for r in combinations_with_replacement(range(5),3):
        if sum(r)%5!=1:continue
        found|=bits(r,1)&bits([(-a)%5 for a in r],4)
    rem=mask&~found
    B=[]
    while rem:
        B.append((rem&-rem).bit_length()-1)
        rem&=rem-1
    return B


# 归一化三平方的目标，c，j=1 的实际正根余数，乘数 f。
SETS={
    '001':(59,(0,0,2),-2),'012':(35,(0,3,4),-1),'011':(27,(0,1,1),1),
    '114':(-13,(2,2,3),-2),'124':(11,(1,2,4),1),'112':(19,(1,3,3),2)}
def props(row):
    s,*q,steps=row.split()
    c,t,f=SETS[s[-3:]]
    P=[int(p) for p in q]
    if c%5 in (1,4):P.insert(0,5)
    return s,c,t,f,P
def accept(h,row):
    s,c,t,f,P=props(row)
    n=40*h+c
    if len(s)>3:
        k=int(s[0]);b=n//5%5
        if b!=k and not(b==0 and k==5+n//25%5):return False
    return n>0 and all(pow(-n,(abs(p)-1)//2,abs(p)) in ((1,) if p>0 else (0,1)) for p in P)
def checkrow(row,path,summary=True):
    s,c,t,f,P=props(row)
    assert sorted(x*f%5 for x in t)==list(map(int,s[-3:]))
    for j,sign in ((1,1),(4,-1)):
        r=[3*x*sign%5 for x in t]
        assert sum(r)%5==j and 59-8*sum(x*y%5 for x,y in combinations(r,2))==c
    E=edges(path);P=[p for p in P if p>0]
    assert (E or len(s)>3) and all(len(r)==2*len(P) and all(r) for r in E.values())
    for r in E.values():
        for k,t in enumerate(r):
            p=P[k//2]
            for u,T in t:
                assert u in E
                assert mm(T,tuple(T[3*j+i]for i in range(3)for j in range(3)))==(p*p,0,0,0,p*p,0,0,0,p*p)
    L=mixed(E,P)
    if len(s)>3 and int(s[0])>=5:L={25*n for n in L}
    H=sorted((n-c)//40 for n in L if n>=c and (n-c)%40==0 and accept((n-c)//40,row))
    if summary:print(row,len(E),len(L),max(L,default=0),len(H),max(H,default=-1),flush=True)
    for h in H:
        assert paired(h,1)
        if h>LIMIT:assert paired(h,3)
    return len(E),len(L),max(L,default=0),H


# 旧图最大本原轴范数。若 h 已归入旧图且在轴上，必落在 small 核验的前缀中。
REF={
    '124 3 -':728921,'112 3 11 -':118421,'112 3 -7 -':6345626,
    '124 11 -3 -0001':9113451,'124 13 -3 -0001':141411219,
    '124 7 -11 -001':945139,'112 3 -13 -1011101':1147211,
    '114 7 11 13 -*112':793558,'001 11 13 -3 -001':22866,
    '112 11 13 -7 -001':884131
}
def verify_goal(row):
    s,c,t,f,P=props(row)
    assert sorted(x*f%5 for x in t)==list(map(int,s[-3:]))
    assert c%8==3 and f*f*c%5==sum(int(x)**2 for x in s[-3:])%5
    for j,sgn in ((1,1),(4,-1)):
        r=[3*x*sgn%5 for x in t]
        assert sum(r)%5==j and 59-8*sum(x*y%5 for x,y in combinations(r,2))==c

LIMIT=max((limit-props(r)[1])//40 for r,limit in REF.items())

def holes(rows):
    M=51051
    allrows=list(REF)+rows
    for row in allrows:verify_goal(row)
    plain=[]
    for row in allrows:
        z=row.split()
        if len(z[0])==4:
            if z[0][0]!='1':continue
            for i in range(1,10):assert any(x.split()[:-1]==[str(i)+'012']+z[1:-1] for x in rows)
            z[0]='012'
        plain.append(' '.join(z))
    for row in plain:
        s,c,t,f,P=props(row)
        assert all(M%abs(p)==0 for p in P if p!=5)
    missed=[h for h in range(M) if not any(accept(h,row) for row in plain)]
    print('coverage',M-len(missed),M,missed,flush=True)
    return missed

ROWS = [
    '011 3 7 -11*2*1*1',
    '012 11 13 -3 -112',
    '011 7 11 13 -11',
    '012 7 13 -3 -*1*1*2',
    '001 7 11 -001',
    '124 11 -7 -001',
    '011 3 11 -13 -1112',
    '011 3 13 -7 -1112',
    '124 11 -13 -001',
    '001 7 13 -0g0g1g0g1',
    '124 7 -13 -0*0*1*0',
    '112 7 11 -3 -001',
    '1012 7 11 -1*1*2',
    '2012 7 11 -1*1*2',
    '3012 7 11 -1*1*2',
    '4012 7 11 -1*1*2',
    '5012 7 11 -*1*1*2',
    '6012 7 11 -*1*1*2',
    '7012 7 11 -*1*1*2',
    '8012 7 11 -*1*1*2',
    '9012 7 11 -*1*1*2',
    '011 3 11 -17 -111g2',
    '011 3 13 -17 -111g2',
    '124 17 -7 -0*0*1',
    '124 11 -17 -0*0*1',
    '1012 7 17 -*1g1g2',
    '2012 7 17 -*1g1g2',
    '3012 7 17 -*1g1g2',
    '4012 7 17 -*1g1g2',
    '5012 7 17 -*1g1g2',
    '6012 7 17 -*1g1g2',
    '7012 7 17 -*1g1g2',
    '8012 7 17 -*1g1g2',
    '9012 7 17 -*1g1g2',
    '112 7 17 -3 -001',
    '124 17 -13 -0*0*1',
    '001 7 17 -0g0g1g0',
    '112 7 -3 -13 -0*0g1',
]
MISSED=[]

def main():
    assert __debug__, '请保留断言'
    assert holes(ROWS)==MISSED
    if argv[1:]==['--coverage']:return
    if not argv[1:] or argv[1:]==['--small']:
        B=small_pair(LIMIT)
        assert B==[0,1,2,3,5,8,10,14,24,31,32]
        assert [h for h in B if not paired(h,2)]==[2]
        assert all(paired(h,1) for h in B)
        print('prefix',LIMIT,'missing at 3',B,flush=True)
    if argv[1:]==['--small']:return
    todo=list(map(int,argv[1:])) or list(range(1,len(ROWS)+1))
    assert all(1<=i<=len(ROWS) for i in todo)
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
    print("OK",len(todo),len(H),max(H,default=0))
if __name__=="__main__":main()
