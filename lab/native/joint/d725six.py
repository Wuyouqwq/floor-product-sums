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
    a,b=t,2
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
    @cache
    def canon_by_r(r):
        options=[(mod(mul(G,r),7),G)for G in sym]
        a=min(options)[0]
        return tuple(G for b,G in options if b==a)
    def canon(r,u,v):
        return min(((mod(mul(G,r),7),proj(mul(G,u),d,p),proj(mul(G,v),f,5) if any(v) else v),G) for G in canon_by_r(mod(r,7)))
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
            site=a
            y=next(i for i,row in enumerate(G) if row[site])
            t1=1-y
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
    print('fails',fails,'count',len(U),'max',max(U),flush=True)
    assert not fails
    return U
from pathlib import Path
from tempfile import TemporaryDirectory



rows=[(113,-59),(113,-83),(111,3),(111,27),
      (112,124),(222,54),(222,174),(123,-26),(123,-194)]
divisor={111:1,112:2,113:1,123:6,222:2}
def allowed(h,m,c):
    n,r=divmod(56*h+c,divisor[m])
    if r:return False
    if m==113:return n%9 not in (0,6) and n%5 in (2,3)
    if m==222 and n%8!=3:return False
    return n%3==2 and n%5 in (1,4)
def choose(h):
    return next(k for k in rows if allowed(h,*k))
def check():
    for k in rows:
        z=[h for h in range(90) if choose(h)==k]
        assert z
        print('row',k,z)
    for h in range(360):
        m,c=choose(h)
        assert choose(h+90)==(m,c)
        n=(56*h+c)//divisor[m]
        assert {111:n%8==3,112:n%4==2,113:n%8==5,123:n%4==1,222:n%8==3}[m]
        assert (-n*{111:1,112:1,113:3,123:1,222:1}[m])%7 in (1,2,4)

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
def prove(exe,group):
    exc=set(range(-1,8))
    for m,c in group:
        print('case',m,c,flush=True)
        result=subprocess.run([str(exe),str(m),str(c)],stdout=subprocess.PIPE, text=True,check=True)
        ordinary=m!=113
        q=(1,1,1) if ordinary else tuple(map(int,str(m)))
        U=finish(result.stdout.splitlines(),q,ordinary)
        cur=set()
        for n in U:
            h,r=divmod(divisor[m]*n-c,56)
            if not r and h>=8 and choose(h)==(m,c):cur.add(h)
        print('small',sorted(cur),flush=True)
        exc.update(cur)
    for h in sorted(exc):
        pair=[small(h,j) for j in (2,5)]
        print('direct',h,*pair)
    assert (len(exc),max(exc))==(116,28156)
    print('done',len(exc),max(exc),flush=True)

def main():
    if not __debug__:raise SystemExit("请用未关闭断言的 Python 运行")
    check()
    root=Path(__file__).resolve().parent
    with TemporaryDirectory() as td:
        exe=Path(td)/'d725six.exe'
        subprocess.run(['g++','-O3','-std=c++17',str(root/'d725six.cpp'),'-o',exe.name],cwd=exe.parent,check=True)
        prove(exe,rows)
if __name__=='__main__':main()
