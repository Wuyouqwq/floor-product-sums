from itertools import permutations,product
from functools import cache
from math import gcd,isqrt
import subprocess,sys
def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]
def mul(M,x):
    return tuple(dot(v,x) for v in M)
def tr(M):
    return tuple(zip(*M))
def mm(A,B):
    return tr(tuple(mul(A,v) for v in tr(B)))
def scale(v,s):
    return tuple(x*s for x in v)
def mod(v,p):
    return tuple(x%p for x in v)
def primitive(v):
    g=gcd(*v)
    return tuple(x//g for x in v)
def cross(a,b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2],
            a[0]*b[1]-a[1]*b[0])


I=((1,0,0),(0,1,0),(0,0,1))
def proj(v,m,p):
    return mod(scale(v,pow(next(a for a in v if a%p),-1,m)),m)
def prim(v):
    y=primitive(v)
    return max(y,scale(y,-1))
def finish(lines,typ):
    p=5 if typ>=10000 else 3
    typ%=1000
    d,f,n=map(int,lines[0].split())
    L=set()
    for row in lines[1:]:
        v=tuple(map(int,row.split()))
        L.add((v[:3],v[3:6],v[6:]))
    assert len(L)==n
    sym=[tuple(scale(v,s)for v,s in zip(Z,e))for Z in permutations(I)
            for e in product((1,-1),repeat=3) if typ==111 or Z[0]==I[0]]
    @cache
    def canon_by_r(r):
        options=[(mod(mul(G,r),7),G)for G in sym]
        a=min(options)[0]
        return tuple(G for b,G in options if b==a)
    def canon(r,u,v):
        return min(((mod(mul(G,r),7),proj(mul(G,u),d,3) if any(u) else u,proj(mul(G,v),f,5) if any(v) else v),G) for G in canon_by_r(mod(r,7)))
    if p==3:
        A=list(product((1,),(1,-1),(1,-1)))
    else:
        A=[tuple(v[j] for j in range(3))for i in range(3) for e in (2,-2)
           for v in [{i:1,(i+1)%3:e,(i+2)%3:0}]]
    T={proj(t,p,p):t for t in A}
    assert len(T)==p+1
    def dirs(k):
        z=[t for t in A if dot(t,k[1 if p==3 else 2])%p==0]
        assert len(z)==2
        return z
    def edges(k,t):
        r,u,v=k
        M=tuple(tuple(p*int(i==j)-2*t[i]*t[j] for j in range(3))for i in range(3))
        b=mul(M,u if p==3 else v)
        assert all(a%p==0 for a in b)
        e1=tuple(y//p for y in b)
        r1=scale(mul(M,r),pow(p,-1,7))
        z1=mul(M,v if p==3 else u)
        for l in range(p):
            e=tuple(y+l*((d if p==3 else f)//p)*x for x,y in zip(t,e1))
            h,G=canon(r1,e,z1) if p==3 else canon(r1,z1,e)
            if h not in L:continue
            back=T[proj(mul(G,t),p,p)]
            assert back in dirs(h)
            t1,=[z for z in dirs(h)if z!=back]
            yield (h,t1),mm(G,M)
    E={(k,t):list(edges(k,t))
       for k in L for t in dirs(k)}
    print('edges',n,sum(map(len,E.values())),max(map(len,E.values()),default=0),flush=True)
    if not E:return set()
    assert all(len(v)==1 for v in E.values())
    def axis(path):
        A=I
        for i in path:A=mm(E[i][0][1],A)
        assert sum(A[i][i]for i in range(3))%p
        s=p**len(path)
        if dot(A[0],cross(A[1],A[2]))<0:s=-s
        Y=[tuple(a-s*b for a,b in zip(v,w))for v,w in zip(A,I)]
        v0=prim(next(v for i in range(3)if any(v:=cross(Y[i],Y[i-1]))))
        assert not any(mul(Y,v0))
        return v0
    W={}
    for h in E:
        k=h
        path=[]
        while k not in W and k not in path:
            path.append(k)
            k=E[k][0][0]
        if k not in W:W[k]=axis(path[path.index(k):])
        for a in path[::-1]:
            b,M=E[a][0]
            x,y,z=M
            adj=tr((cross(y,z),cross(z,x),cross(x,y)))
            W[a]=prim(mul(adj,W[b]))
    U=set()
    fails=0
    for i,e in E.items():
        for j,B in e:
            if not mul(B,W[i]) in (scale(W[j],p),scale(W[j],-p)):fails+=1
        U.add(dot(W[i],W[i]))
    print('fails',fails,'count',len(U),'max',max(U),flush=True)
    assert not fails
    return U
from pathlib import Path
from tempfile import TemporaryDirectory

rows=[
    (111,3,'133n3n3n3n3',1008,64,66611),
    (111,27,'133n3n3n3n3',1446,83,83681),
    (111,59,'133n3n3n3n3',308,27,20051),
    (112,76,'133n3n3n3n3',572,29,13214),
    (112,108,'133n3n3n3n3',608,32,14489),
    (112,124,'133n3n3n3n3',3176,100,589706),
    (9112,-84,'1n3n3n3n33',212,9,146),
    (3112,-28,'13n3n3n3n3n3',265,12,1372826),
    (4112,-28,'13n3n3n3n3n3',365,14,105266),
    (5112,-28,'13n3n3n3n33',483,20,1372826),
    (6112,-28,'13n3n3n3n33',568,19,275786),
    (7112,-28,'13n3n3n3n3333',1376,30,23389394),
    (8112,-28,'135n3n3n333',3034,53,3953306),
    (9112,-28,'1n3n3n3n3n3',31,7,146),
    (11111,59,'1n5n5n5n5',35,11,654),
    (9112,84,'1n3n3n3n33',341,23,6074),
]
allowed={3:[1,13],27:[4,7],59:[0,12],76:[6],84:[8],108:[5,14],124:[3,9],-28:[10],-84:[2,11]}

def divisor(t):
    return (1 if t%1000==111 else 2)*(49 if t//1000==9 else 9 if t//1000==11 else 1)
def choose(h):
    for t,c,*_ in rows:
        if t==11111:
            if h%45==2:return t,c
            continue
        if h%15 not in allowed[c]:continue
        if t>=3000 and (4*h+c//14)%7!=(0 if t//1000==9 else t//1000-2):continue
        return t,c

def check():
    misses=[]
    for h in range(315):
        key=choose(h)
        assert choose(h+315)==key
        if key is None:
            misses.append(h)
            continue
        t,c=key
        n,r=divmod(56*h+c,divisor(t))
        assert not r and n>0
        assert (n%8==3 if t%1000==111 else n%4==2)
        assert (t==11111 or n%3==2) and n%5 in (1,4)
        if t<3000 or t==11111:assert n%7 in (3,5,6)
        elif t//1000!=9:assert n%7==0 and n//7%7==t//1000-2
    assert len(misses)==48
    print('excluded',misses)
    for t,c,*_ in rows:
        cls=[h for h in range(315) if choose(h)==(t,c)]
        assert cls
        print('row',t,c,cls)

def small(h,j):
    # 两个分子从小到大试，第三个先按平方根恢复，最后用原取整公式核验。
    B=7+isqrt(14*max(h,0)+27)
    for a in range(B):
        for b in range(a,B):
            r=(j-a-b)%7
            D=56*h+107-8*(a*b%7+a*r%7+b*r%7)-(2*a-7)**2-(2*b-7)**2
            if D<0:continue
            t=isqrt(D)
            if t*t!=D or not t%2:continue
            for sign in (1,-1):
                z=(7+sign*t)//2
                if z<0 or z%7!=r:continue
                n,k=divmod(a+b+z,7)
                assert k==j and 7*n*(n-1)//2+n*j-a*b//7-a*z//7-b*z//7==h
                return a,b,z
    raise ValueError(h,j)

def prove(exe):
    exc={-1}
    for t,c,pat,size,cnt,top in rows:
        print('case',t,c,pat,flush=True)
        result=subprocess.run([str(exe),str(t),str(c),pat],stdout=subprocess.PIPE,text=True,check=True)
        lines=result.stdout.splitlines()
        assert int(lines[0].split()[2])==size
        U=finish(lines,t)
        assert len(U)==cnt and max(U)==top
        cur=set()
        for n in U:
            h,r=divmod(divisor(t)*n-c,56)
            if not r and h>=0 and choose(h)==(t,c):cur.add(h)
        print('small',len(cur),sorted(cur),flush=True)
        exc.update(cur)
    for h in sorted(exc):
        pair=[small(h,j) for j in (2,5)]
        print('direct',h,*pair)
    assert len(exc)==68 and max(exc)==10628
    print('done',len(exc),max(exc),flush=True)

def main():
    assert __debug__
    check()
    root=Path(__file__).resolve().parent
    with TemporaryDirectory() as td:
        exe=Path(td)/'d725four.exe'
        subprocess.run(['g++','-O3','-std=c++17',str(root/'d725four.cpp'),'-o',exe.name],cwd=exe.parent,check=True)
        prove(exe)
if __name__=='__main__':main()
