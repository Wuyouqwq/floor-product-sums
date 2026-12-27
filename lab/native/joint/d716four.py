"""分母 7、余数 1 和 6 的四项构造。与两份 C++ 程序、cones.hpp 和 direction.hpp 同目录。"""
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import permutations,product
from functools import cache
from math import gcd,isqrt
import subprocess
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
def finish(lines,allperm=False,by5=False):
    p=5 if by5 else 3
    d,f,H,n=map(int,lines[0].split())
    L=set()
    for row in lines[1:]:
        v=tuple(map(int,row.split()))
        L.add((v[:3],v[3:6],v[6:]))
    assert len(L)==n
    sym=[tuple(scale(v,s)for v,s in zip(Z,e))for Z in permutations(I)
            for e in product((1,-1),repeat=3) if (allperm or Z[0]==I[0])]
    @cache
    def reps(r):
        opts=[(mod(mul(G,r),7),mod(mul(G,r),H),G) for G in sym]
        a,b,_=min(opts)
        return b,tuple(G for x,y,G in opts if (x,y)==(a,b))
    def canon(r,u,v):
        r,L=reps(mod(r,H))
        return min(((r,proj(mul(G,u),d,3) if any(u) else u,proj(mul(G,v),f,5) if any(v) else v),G) for G in L)
    def dirs(k):
        if by5:
            return [v for s in (-2,2) for v in ((0,1,s),(s,0,1),(1,s,0)) if dot(v,k[2])%5==0]
        return [y for y in product((1,),(1,-1),(1,-1)) if dot(y,k[1])%3==0]
    def edges3(k,t):
        r,u,v=k
        M=tuple(tuple(p*int(i==j)-2*t[i]*t[j] for j in range(3))for i in range(3))
        e1=mul(M,u)
        r1=scale(mul(M,r),pow(p,-1,H))
        z1=mul(M,v)
        for l in range(p):
            y=(z1 if by5 else e1)
            q0=(f if by5 else d)
            assert all(a%p==0 for a in y)
            step=tuple(a//p+l*(q0//p)*x for x,a in zip(t,y))
            h,G=canon(r1,e1 if by5 else step,step if by5 else z1)
            if h not in L:continue
            a=mul(G,t)
            assert len(dirs(h))==2
            t1,=[w for w in dirs(h) if any(mod(cross(w,a),p))]
            yield (h,t1),mm(G,M)
    E={(k,t):list(edges3(k,t)) for k in L for t in dirs(k)}
    print('edges',n,sum(map(len,E.values())),max(map(len,E.values()),default=0),flush=True)
    assert E and all(len(v)==1 for v in E.values())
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
    print('fails',fails,'norms',len(U),max(U),flush=True)
    assert not fails
    return U


def small(h,j):
    if h==0:return (j,)
    for a,b in product(range(min(isqrt(56*h+123)+8,256)),repeat=2):
        r=(j-a-b)%7
        D=56*h+123-8*(a*b%7+a*r%7+b*r%7)-(2*a-7)**2-(2*b-7)**2
        if D<0:continue
        t=isqrt(D)
        if t*t!=D or not t%2:continue
        c=(t+7)//2
        if c%7!=r:continue
        n=(a+b+c)//7
        assert 7*n*(n-1)//2+j*n-a*b//7-a*c//7-b*c//7==h
        return a,b,c
    raise ValueError(h,j)


# 编号千位为 0 表示三处分裂或 7 仅记录余数，为 1 表示 3 恰除范数，
# 为 3 表示先把范数除以 9。其余三位是重数。
tests=[
 (112,28,'135s3n3n3n3',[0,9]),
 (111,19,'137n3n3n3n33',[2,5]),
 (111,83,'13n3n3n3n3n',[3,6]),
 (3111,83,'15n5n5n',[8]),
 (112,-4,'135a3a3a3a',[1,7]),
 (112,68,'135a3a3a3a',[4,10]),
 (112,76,'135a3a3a3a',[12]),
 (111,115,'135a3a3a3a',[11,14]),
 (112,164,'135n3n3n3n3',[13]),
]
def fits(m,A,h):
    return h%(45 if m>1000 else 15) in A

def check(m,c,h):
    s=1 if m%1000==111 else 2
    n,r=divmod(56*h+c,s)
    assert not r and n>0
    assert n%5 in (1,4)
    assert n%7 in ((0,) if c==28 else (3,5,6))
    assert n%8==3 if s==1 else n%4==2
    if m//1000==3:assert n%9==0
    elif m//1000==1:assert n%9 in (3,6)
    else:assert n%3==2


remaining=[
 (3111,83,'157n5tn5t5t',[0,1,2,4,7]),
 (5112,132,'137n3tn3tn3t3t',[3,5,9]),
 (5112,12,'137n3tn3tn3t3t',[8]),
 (3112,164,'157n5tn5t5t',[6,10]),
]

def applies(m,A,h,other):
    if other:return h%45 in (23,38) and h%11 in A
    return fits(m,A,h)

def check_extra(m,c,h):
    s=1 if m%1000==111 else 2
    n,r=divmod(56*h+c,s)
    assert not r and n>0 and (n%8==3 if s==1 else n%4==2)
    assert n%7 in (3,5,6)
    assert (-n)%11 in (1,3,4,5,9)
    if m//1000==3:assert n%9 in (3,6) and n%5 in (1,4)
    if m//1000==5:assert n%3==2 and n%5==0

def solve(exe,other,m,c,pat,A):
    print('case',m,c,pat,flush=True)
    out=subprocess.check_output([str(exe),str(m),str(c),pat],text=True)
    U=finish(out.splitlines(),m%1000==111,m//1000==3)
    extra=set()
    s=(1 if m%1000==111 else 2)*(9 if m//1000==3 and not other else 1)
    for n in U:
        h,r=divmod(s*n-c,56)
        if not r and h>=0 and applies(m,A,h,other):extra.add(h)
    print('extra',sorted(extra),flush=True)
    return extra

def main():
    assert __debug__
    for h in range(495):
        (t,m,c),=[(t,m,c) for t,L in [(False,tests),(True,remaining)]
                for m,c,pat,A in L if applies(m,A,h,t)]
        (check_extra if t else check)(m,c,h)
    root=Path(__file__).resolve().parent
    exc=set()
    with TemporaryDirectory() as td:
        for other,stem,L in [(False,'d716four',tests),(True,'d716four.lines',remaining)]:
            exe=Path(td)/(stem+'.exe')
            subprocess.run(['g++','-std=c++17','-O3',str(root/(stem+'.cpp')),'-o',exe.name],cwd=exe.parent,check=True)
            for spec in L:exc.update(solve(exe,other,*spec))
    print('checked',len(exc),max(exc))
    for h in sorted(exc):
        B=[small(h,j) for j in (1,6)]
        for j,b in zip((1,6),B):
            a,r=divmod(sum(b),7)
            assert r==j and all(y>=0 for y in b) and len(b)<=3
            assert 7*a*(a-1)//2+a*j-sum(x*y//7 for i,y in enumerate(b) for x in b[:i])==h
        print(h,*B)
if __name__=='__main__':main()
