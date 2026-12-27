"""根号 7 分子余 0 时，验证全部分差的构造。只保留复算源码，在临时目录中编译。"""
from itertools import permutations,product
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

def finish(lines,q,last=False):
    p=3 if last else 2
    d,f,n=map(int,lines[0].split())
    L=set()
    for row in lines[1:]:
        v=tuple(map(int,row.split()))
        L.add((v[:3],v[3:6],v[6:]))
    assert len(L)==n
    sym=[tuple(scale(v,s)for v,s in zip(Z,e))for Z in permutations(I)
            for e in product((1,-1),repeat=3) if (Z[0]==I[0] if last else mul(Z,q)==q)]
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
    print('fails',fails,'norms',sorted(U),flush=True)
    assert not fails
    return U
from pathlib import Path
from tempfile import TemporaryDirectory

def target(q,c):
    out=set()
    for v in product(range(7), repeat=3):
        r=[4*x%7 for x,s in zip(v,q) for _ in range(s)]
        if sum(r)%7:continue
        if 49*len(r)-8*sum(x*y%7 for i,x in enumerate(r) for y in r[:i])==c:
            out.add(v)
    return out

# 第一个可用条件优先。六种选项外只剩模 45 为 1。
options=[('113',-59,1),('113',-27,2),('113',-75,3),
         ('133',199,1),('133',-233,1),('133',223,2)]


def choose(h):
    for g,c,l in options:
        n=56*h+c
        if g=='113':
            if n%9 in (0,6) or n%5 not in (2,3):continue
        else:
            if n%9 not in (1,3,7) or n%5 not in (1,4):continue
        return g,c,l
    assert h%45==1

def small(h):
    for a,b in product(range(48),repeat=2):
        r=(-a-b)%7
        D=56*h+147-8*(a*b%7+a*r%7+b*r%7)-(2*a-7)**2-(2*b-7)**2
        if D<0:continue
        t=isqrt(D)
        if t*t!=D or not t%2:continue
        c=(t+7)//2
        if c%7!=r:continue
        n=(a+b+c)//7
        assert 7*n*(n-1)//2-a*b//7-a*c//7-b*c//7==h
        return a,b,c
    raise ValueError(h)

def main():
    for h in range(45):choose(h)
    root=Path(__file__).resolve().parent
    exc=set(range(5))
    with TemporaryDirectory() as td:
        for name,tests in [('d7cycles',[('113',-59),('133',199),('133',-233)]),
                           ('d7last',[('1',-26),('5',-26)])]:
            exe=Path(td)/(name+'.exe')
            subprocess.run(['g++','-std=c++17','-O3',str(root/(name+'.cpp')),'-o',exe.name],cwd=exe.parent,check=True)
            last=name=='d7last'
            pat='13n3n3n3n' if last else '1225n2n2n2n'
            for g,c0 in tests:
                print('case',g,c0,flush=True)
                z=subprocess.check_output([str(exe),g,str(c0),pat],text=True)
                q=(1,1,1) if last else tuple(map(int,g))
                U=finish(z.splitlines(),q,last)
                if last:
                    for n in U:
                        h,r=divmod(6*int(g)**2*n+26,56)
                        if not r and h%45==1:exc.add(h)
                else:
                    T=target(q,c0)
                    assert T
                    for h0 in range(45):
                        s=choose(h0)
                        if s is None or s[0]!=g:continue
                        _,c,l=s
                        if (l*l*c-c0)%7:continue
                        if g=='133' and (c0==-233)!=(c==-233):continue
                        assert {mod(scale(v,l),7) for v in target(q,c)}==T
                        for n in U:
                            h,r=divmod(n-c,56)
                            if not r and h>=0 and h%45==h0:exc.add(h)
    print('checked',sorted(exc))
    for h in sorted(exc):print(h,small(h))
if __name__=='__main__':
    if not __debug__:
        raise SystemExit("请用未关闭断言的 Python 运行")
    main()
