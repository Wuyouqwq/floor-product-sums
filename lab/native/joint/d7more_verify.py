"""分母 7、余数 1 和 6 的有限整数核验。与 d7more.cpp、d7more3.cpp、cones.hpp 同目录。"""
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
def flip(e,t,q):
    a,b=(t,2) if q[1]==1 else (0,t+1)
    s=1 if (e[a]-e[b])%4 else -1
    M=list(tuple(scale(a,2) for a in I))
    M[a]=tuple(x+3*s*y for x,y in zip(I[a],I[b]))
    M[b]=tuple(x-s*y for x,y in zip(I[a],I[b]))
    return tuple(M),a,b

def finish(lines,q,last=False,allperm=False,by5=False):
    p=5 if by5 else 3 if last else 2
    if last:d,f,H,n=map(int,lines[0].split())
    else:d,f,n=map(int,lines[0].split());H=7
    L=set()
    for row in lines[1:]:
        v=tuple(map(int,row.split()))
        L.add((v[:3],v[3:6],v[6:]))
    assert len(L)==n
    sym=[tuple(scale(v,s)for v,s in zip(Z,e))for Z in permutations(I)
            for e in product((1,-1),repeat=3) if (allperm or Z[0]==I[0] if last else mul(Z,q)==q)]
    @cache
    def reps(r):
        opts=[(mod(mul(G,r),7),mod(mul(G,r),H),G) for G in sym]
        a,b,_=min(opts)
        return b,tuple(G for x,y,G in opts if (x,y)==(a,b))
    def canon(r,u,v):
        r,L=reps(mod(r,H))
        return min(((r,proj(mul(G,u),d,p) if any(u) else u,proj(mul(G,v),f,5) if any(v) else v),G) for G in L)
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
    E={(k,t):list(edges3(k,t) if last else edges2(k,t))
       for k in L for t in (dirs(k) if last else range(2))}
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
        U.add(sum(x*x*y for x,y in zip(W[i],q)))
    print('fails',fails,'norms',len(U),max(U),flush=True)
    assert not fails
    return U


groups=[
 (113,29,1,[3,4,9,13,14,18,19,23,24,28,33,34,39,43]),
 (113,37,1,[0,1,5,6,10,11,15,20,21,26,30,35,36,41]),
 (112,-4,2,[7,16,22,31,37]),
 (112,76,2,[12,27,42]),
 (112,68,2,[25,40]),
 (111,115,1,[29,44]),
 (123,-82,6,[38]),
 (112,-4,2,[2]),
 (123,158,6,[8,17]),
 (123,254,6,[32]),
]
def mode(h,m,c,s):
    # 0 对应 5 处分裂，1 对应 5 恰除，3 或 5 表示先把起点范数除以相应平方。
    n,r=divmod(56*h+c,s)
    assert not r and n>0 and n%7!=0
    if m==113:
        assert n%8==5 and n%9 not in [0,6] and n%5 in (2,3)
        assert (-3*n)%7 in (1,2,4)
        return 0
    if h%45==2:
        assert (m,c,s)==(112,-4,2) and n%9==0
        assert n//9%4==2 and n//9%5 in (1,4) and (-n//9)%7 in (1,2,4)
        return 3
    assert n%3==2 and (-n)%7 in (1,2,4)
    if m==112:assert n%4==2
    if m==123:assert n%4==1
    if m==111:assert n%8==3
    if n%5:
        assert n%5 in (1,4)
        return 0
    return 5 if n%25==0 else 1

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

def solve(m,c,s,H,k,exe,pat):
    print('case',m,c,k,pat,flush=True)
    ordinary=m!=113
    code=str(10*m+k if ordinary else m)
    z=subprocess.check_output([str(exe),code,str(c),pat],text=True)
    v=finish(z.splitlines(),(1,1,1) if ordinary else (1,1,3),ordinary,m==111,k==3)
    exc=set()
    for n in v:
        h,r=divmod(s*(k*k if k in (3,5) else 1)*n-c,56)
        if not r and h>=0 and h%45 in H and mode(h,m,c,s)==k:exc.add(h)
    print('extra',sorted(exc),flush=True)
    for h in exc:
        for j in [1,6]:small(h,j)
    return exc


def path(m,c,k):
    # 1 初始化，2、3、5、7 对应提高一位，n 表示做方向检查和相容性删除。
    if m==113:return '125n2n2n2n' if c==29 else '12252n2n2n2n'
    if k==3:return '17n5n5n5n'
    if k==5:return '13n3n3n3n'
    if k==1 or c==254:return '137n3n3n3n3n'
    return '135n3n3n3n'

def main():
    if not __debug__:
        raise SystemExit("请用未关闭断言的 Python 运行")
    assert sorted(a for *_,H in groups for a in H)==list(range(45))
    root=Path(__file__).resolve().parent
    exc={0}
    with TemporaryDirectory() as td:
        for stem in ['d7more','d7more3']:
            exe=Path(td)/(stem+'.exe')
            subprocess.run(['g++','-std=c++17','-O3','-fopenmp',str(root/(stem+'.cpp')),'-o',exe.name],cwd=exe.parent,check=True)
            for m,c,s,H in groups:
                if (m==113)!=(stem=='d7more'):continue
                for k in sorted({mode(h+45*a,m,c,s)for h in H for a in range(5)}):
                    exc.update(solve(m,c,s,H,k,exe,path(m,c,k)))
    assert (len(exc),max(exc))==(91,606662)
    print('checked',len(exc),max(exc))
    for h in sorted(exc):
        B=[small(h,j) for j in (1,6)]
        for j,b in zip((1,6),B):
            a,r=divmod(sum(b),7)
            assert r==j and all(y>=0 for y in b) and len(b)<=3
            assert 7*a*(a-1)//2+a*j-sum(x*y//7 for i,y in enumerate(b) for x in b[:i])==h
        print(h,*B)
if __name__=='__main__':main()
