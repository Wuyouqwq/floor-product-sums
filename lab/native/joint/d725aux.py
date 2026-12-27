from itertools import product
from math import gcd,isqrt
import subprocess,tempfile
from pathlib import Path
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
def prim(v):
    y=primitive(v)
    return max(y,scale(y,-1))

def finish(lines):
    p=5
    f,d,n=map(int,lines[0].split())
    L=set()
    for row in lines[1:]:
        v=tuple(map(int,row.split()))
        L.add((v[:3],v[3:6],v[6:]))
    assert len(L)==n and (f,d,n)==(125,49,2007)
    def norm(v,m):
        return tuple((x+m//2)%m-m//2 for x in v)
    def canon(r,u,v):
        r,u,v=norm(r,d),norm(u,f),norm(v,11)
        out=None
        for a,b in product((1,-1),repeat=2):
            W=[]
            for i in range(3):
                s=1 if (r[i],a*u[i],b*v[i])>=(0,0,0) else -1
                W.append((s*r[i],s*a*u[i],s*b*v[i],i,s))
            W.sort()
            k=tuple(zip(*(x[:3] for x in W)))
            if out is None or k<out[0]:
                out=(k,tuple(scale(I[x[3]],x[4]) for x in W))
        return out
    A=[tuple(v[j]for j in range(3))for i in range(3)for e in [-2,2]for v in [{i:0,(i+1)%3:1,(i+2)%3:e}]]
    def dirs(k):
        return [y for y in A if dot(y,k[1])%p==0]
    def edges5(k,t):
        r,u,v=k
        M=tuple(tuple(p*int(i==j)-2*t[i]*t[j] for j in range(3))for i in range(3))
        e1=tuple(y//p for y in mul(M,u))
        r1=scale(mul(M,r),pow(p,-1,d))
        z1=scale(mul(M,v),pow(p,-1,11))
        for l in range(p):
            e=tuple(y+l*(f//p)*x for x,y in zip(t,e1))
            h,G=canon(r1,e,z1)
            if h not in L:continue
            a=mul(G,t)
            back,=[s for s in dirs(h)if mod(cross(s,a),p)==(0,0,0)]
            t1,=[z for z in dirs(h)if z!=back]
            yield (h,t1),mm(G,M)
    assert all(len(dirs(k))==2 and canon(*k)[0]==k for k in L)
    E={(k,t):list(edges5(k,t))
       for k in L for t in dirs(k)}
    print('edges',n,sum(map(len,E.values())),max(map(len,E.values()),default=0),flush=True)
    if not E:return set()
    assert all(len(row)==1 for row in E.values())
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
    print('fails',fails,'norms',len(U),max(U,default=0),flush=True)
    assert not fails
    return U

def small(h,j):
    # 两个分子从小到大试，第三个先按平方根恢复，最后用原取整公式核验。
    B=7+isqrt(14*max(h,0)+27)
    for a in range(1,B):
        for b in range(a,B):
            r=(j-a-b)%7
            D=56*h+107-8*(a*b%7+a*r%7+b*r%7)-(2*a-7)**2-(2*b-7)**2
            if D<0:continue
            t=isqrt(D)
            if t*t!=D or not t%2:continue
            for sign in (1,-1):
                z=(7+sign*t)//2
                if z<=0 or z%7!=r:continue
                n,k=divmod(a+b+z,7)
                assert k==j and 7*n*(n-1)//2+n*j-a*b//7-a*z//7-b*z//7==h
                return a,b,z
    raise ValueError(h,j)


def eligible(h):
    return h%5 in (1,4) and h%11 in (1,4,8,9,10)

def main():
    assert __debug__
    root=Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory(dir=root) as td:
        exe=Path(td)/'d725aux.exe'
        subprocess.run(['g++','-O3','-std=c++17',str(root/'d725aux.cpp'),'-o',exe.name],cwd=exe.parent,check=True)
        lines=subprocess.check_output([str(exe)],text=True).splitlines()
    U=finish(lines)
    assert len(U)==143 and max(U)==580051
    L=sorted((n-75)//56 for n in U if n>=75 and (n-75)%56==0 and eligible((n-75)//56))
    for h in L:print('direct',h,small(h,2),small(h,5))
    print('done',len(L),max(L))
if __name__=='__main__':main()
