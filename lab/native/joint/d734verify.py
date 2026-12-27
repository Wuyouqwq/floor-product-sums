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
def flip(e,t,q):
    a,b=(t,2) if q[1]==1 else (0,t+1)
    s=1 if (e[a]-e[b])%4 else -1
    M=list(tuple(scale(a,2) for a in I))
    M[a]=tuple(x+3*s*y for x,y in zip(I[a],I[b]))
    M[b]=tuple(x-s*y for x,y in zip(I[a],I[b]))
    return tuple(M),a,b

def finish(lines,typ):
    last=typ not in (113,133)
    q=(1,1,1) if last else tuple(map(int,str(typ)))
    p=3 if last else 2
    d,f,n=map(int,lines[0].split())
    L=set()
    for row in lines[1:]:
        v=tuple(map(int,row.split()))
        L.add((v[:3],v[3:6],v[6:]))
    assert len(L)==n
    sym=[tuple(scale(v,s)for v,s in zip(Z,e))for Z in permutations(I)
            for e in product((1,-1),repeat=3) if ((typ in (111,222) or Z[0]==I[0]) if last else mul(Z,q)==q)]
    def canon(r,u,v):
        return min(((mod(mul(G,r),7),proj(mul(G,u),d,p),proj(mul(G,v),f,5) if any(v) else v),G) for G in sym)
    def edges2(k,t):
        r,u,v=k
        M,a,b=flip(u,t,q)
        e1=tuple(y//2 for y in mul(M,u))
        r1=scale(mul(M,r),4)
        z1=mul(M,v)
        for l in range(2):
            e=tuple(y+l*(d//2)*x for x,y in zip(mul(M,I[a]),e1))
            h,G=canon(r1,e,z1)
            if h not in L:continue
            site=a if q[1]==1 else b
            y=next(i for i,row in enumerate(G) if row[site])
            t1=1-y if q[1]==1 else 2-y
            yield (h,t1),mm(G,M)
    def dirs(k):
        return [y for y in product((1,),(1,-1),(1,-1)) if dot(y,k[1])%3==0]
    def edges3(k,t):
        r,u,v=k
        M=tuple(tuple(3*int(i==j)-2*t[i]*t[j] for j in range(3))for i in range(3))
        e1=tuple(y//3 for y in mul(M,u))
        r1=scale(mul(M,r),5)
        z1=mul(M,v)
        for l in range(3):
            e=tuple(y+l*(d//3)*x for x,y in zip(t,e1))
            h,G=canon(r1,e,z1)
            if h not in L:continue
            a=mul(G,t)
            back=scale(a,a[0])
            assert back in dirs(h)
            t1,=[z for z in dirs(h)if z!=back]
            yield (h,t1),mm(G,M)
    E={(k,t):list(edges3(k,t) if last else edges2(k,t))
       for k in L for t in (dirs(k) if last else range(2))}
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
        U.add(sum(x*x*y for x,y in zip(W[i],q)))
    print('fails',fails,'norms',len(U),max(U,default=0),flush=True)
    assert not fails
    return U

tests=[(111,75,'133n3n3n3n'),
       (111,19,'133n3n3n3n'),
       (112,-36,'133n3n3n3n'),
       (112,124,'133n3n3n3n'),
       (112,-44,'133n3n3n3n'),
       (112,-4,'133n3n3n3n'),
       (112,52,'135n3n3n3n'),
       (112,132,'135n3n3n3n'),
       (123,-194,'133n3n3n3n'),
       (123,214,'133n3n3n3n'),
       (123,46,'135s3s3s3n3n'),
       (133,-137,'125n2n2n2n2n')]
from pathlib import Path
from tempfile import TemporaryDirectory

def small(j,h):
    for a,b in product(range(96), repeat=2):
        r=(j-a-b)%7
        delta=56*h+99-8*(a*b%7+a*r%7+b*r%7)-(2*a-7)**2-(2*b-7)**2
        if delta<0:continue
        t=isqrt(delta)
        if t*t!=delta or t%2==0:continue
        c=(7+t)//2
        if c%7!=r:continue
        n=(a+b+c)//7
        assert 7*n*(n-1)//2+n*j-a*b//7-a*c//7-b*c//7==h
        return a,b,c
    raise ValueError(j,h)

def factor(t):
    return {111:1,112:2,113:1,114:1,122:1,123:6,133:1}[t]

def valid(t,n):
    if t==113:return n%9 not in (0,6) and n%5 in (2,3) and n%7 in (1,2,4)
    if t==133:return n%9 in (1,3,7) and n%5 in (1,4) and n%7 in (3,5,6)
    if n%3!=2 or n%5 not in (1,4) or n%7 not in (3,5,6):return False
    return ((t==111 and n%8==3) or (t==112 and n%4==2) or (t==114 and n%8==6)
            or (t==122 and n%8==5) or (t==123 and n%4==1))

def choose(h):
    for t,c,pat in tests:
        n,r=divmod(56*h+c,factor(t))
        if not r and valid(t,n):return t,c
    raise ValueError(h)

def main():
    if not __debug__:
        raise SystemExit("请用未关闭断言的 Python 运行")
    for h in range(90):choose(h)
    root=Path(__file__).resolve().parent
    exc=set(range(5))
    with TemporaryDirectory() as td:
        compiled={}
        for t,c,pat in tests:
            name='d734weight' if t in (113,133) else 'd734close'
            if name not in compiled:
                exe=Path(td)/(name+'.exe')
                subprocess.run(['g++','-std=c++17','-O3',str(root/(name+'.cpp')),'-o',exe.name],cwd=exe.parent,check=True)
                compiled[name]=exe
            print('case',t,c,flush=True)
            z=subprocess.check_output([str(compiled[name]),str(t),str(c),pat],text=True)
            U=finish(z.splitlines(),t)
            for n in U:
                h,r=divmod(factor(t)*n-c,56)
                if not r and h>=0 and choose(h)==(t,c):exc.add(h)
    assert (len(exc),max(exc))==(81,18775)
    print('checked',len(exc),sorted(exc))
    for h in sorted(exc):print(h,small(3,h),small(4,h))
if __name__=='__main__': main()
