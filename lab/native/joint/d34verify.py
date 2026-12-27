"""根号 3 的四项构造。重建有限方向图，按原得分式复核剩余参数。"""
from itertools import permutations,product
from math import gcd,isqrt
import subprocess,tempfile,sys
from pathlib import Path
if not __debug__:
    raise RuntimeError("请保留断言")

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
    if m==55:return min(mod(scale(v,i),m) for i in range(1,m) if gcd(i,m)==1)
    a=next(x for x in v if x%p)
    return mod(scale(v,(-1 if p==3 and a%3==2 else 1)*pow(a,-1,m)),m)
def prim(v):
    y=primitive(v)
    return max(y,scale(y,-1))
def finish(lines,typ):
    q=(1,1,1)
    p=3
    d,f,n=map(int,lines[0].split())
    L=set()
    for row in lines[1:]:
        v=tuple(map(int,row.split()))
        L.add((v[:3],v[3:6],v[6:]))
    assert len(L)==n
    sym=[tuple(scale(v,s)for v,s in zip(Z,e))for Z in permutations(I)
            for e in product((1,-1),repeat=3) if (typ%1000==111 or Z[0]==I[0])]
    def canon(r,u,v):
        return min(((mod(mul(G,r),3),proj(mul(G,u),d,p),proj(mul(G,v),f,typ//10000) if any(v) else v),G) for G in sym)
    def dirs(k):
        return [y for y in product((1,),(1,-1),(1,-1)) if dot(y,k[1])%3==0]
    def edges3(k,t):
        r,u,v=k
        M=tuple(tuple(3*int(i==j)-2*t[i]*t[j] for j in range(3))for i in range(3))
        e1=tuple(y//3 for y in mul(M,u))
        z1=mul(M,v)
        for l in range(3):
            e=tuple(y+l*(d//3)*x for x,y in zip(t,e1))
            h,G=canon(mod(e,3),e,z1)
            if h not in L:continue
            a=mul(G,t)
            back=scale(a,a[0])
            assert back in dirs(h)
            t1,=[z for z in dirs(h)if z!=back]
            yield (h,t1),mm(G,M)
    E={(k,t):list(edges3(k,t))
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
        U.add(sum(x*x*y for x,y in zip(W[i],q)))
    print('fails',fails,'norms',len(U),max(U,default=0),flush=True)
    assert not fails
    return U

def witness(j,h):
    for a in range(1,101):
        for b in range(a,101):
            r=(j-a-b)%3
            k=24*h+27-4*j*(3-j)-8*(a*b%3+a*r%3+b*r%3)-(2*a-3)**2-(2*b-3)**2
            if k<0:break
            t=isqrt(k)
            if t*t!=k:continue
            c=(3+t)//2
            if c%3!=r:continue
            m,s=divmod(a+b+c,3)
            assert min(a,b,c)>0 and s==j
            assert 3*m*(m-1)//2+m*j-a*b//3-a*c//3-b*c//3==h
            return a,b,c
    raise AssertionError((j,h))
rows=[
    # P, J, 重数, c, a, h mod 5, k, 末层状态数
    (5,0,111,11,1,(0,2),6,3),
    (5,0,112,-44,2,(3,4),6,50),
    (11,0,111,11,1,(1,),6,14),
    (11,0,112,-44,2,(1,),6,306),
    (55,0,111,11,1,(1,),3,1),
    (5,1,112,28,2,(0,1),6,21),
    (5,1,111,11,1,(2,),6,109),
    (5,1,112,-44,2,(3,4),8,671),
]
if '--three' in sys.argv:
    rows=[]
    for p,size in [(5,3),(7,33),(11,14),(13,17),(17,42),(19,87),(23,50),(29,143),(31,47)]:
        rows.append((p,0,111,11,1,range(5),6,size))
    for p,k,size in [(5,6,109),(7,8,383),(11,8,305),(13,8,497)]:
        rows.append((p,1,111,11,1,range(5),k,size))
exceptions=[{0,1},{0,1}]
root=Path(__file__).resolve().parent
with tempfile.TemporaryDirectory(dir=root) as td:
    exe=Path(td)/'verify.exe'
    subprocess.run(['g++','-std=c++17','-O3',str(root/'d34.cpp'),'-o',exe.name],cwd=exe.parent,check=True)
    for p,J,t,c,a,H,k,size in rows:
        q=10000*p+1000*J+t
        pat={5:'13n5n'+'3n'*(k-2),55:'1'+'3'*(k-1)}.get(p,'1'+'3n'*(k-1))
        z=subprocess.run([str(exe),str(q),str(c),pat],text=True,stdout=subprocess.PIPE,check=True)
        lines=z.stdout.splitlines()
        assert tuple(map(int,lines[0].split()))==(3**k,25 if p==5 else p,size)
        for n in finish(lines,q):
            h,u=divmod(a*n-c,24)
            if not u and h>=2 and h%5 in H:
                exceptions[J].add(h)
for j in [0,1,2]:
    L=sorted(exceptions[int(j!=0)])
    print(j,len(L),L)
    for h in L:print(j,h,witness(j,h))
