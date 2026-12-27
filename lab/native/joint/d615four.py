from d624four import edges, mm, axis, norm, direct
from pathlib import Path
from itertools import combinations, product
from subprocess import run
from tempfile import TemporaryDirectory
from sys import platform

# 检验编号、第二素数、提升顺序，后附终图状态数、轴数和最大轴范数。
ROWS=[
    (14,5,'135335',109,18,570251),
    (31,5,'1353355',862,60,1077029),
    (14,7,'137337',394,40,39692726),
    (13,7,'133737',992,58,2996747),
    (105,7,'13373',513,32,49241),
    (231,7,'13373',275,26,159197),
    (205,5,'13353',1078,55,193214),
    (14,19,'13x333',1222,109,171684338),
]
def choice(h):
    if h%5 in (0,1):return (14,5,12,14)
    if h%5 in (2,3):return (31,5,24,26 if h%5==2 else 62)
    if h%7 in (1,2,4):return (14,7,12,14)
    if h%7 in (0,5):return (13,7,24,26)
    if h%7==3:return (105,7,24,-10)
    if h%19==2:return (231,7,24,62)
    if h%19 in (1,4,5,10,12,14,15,16,17):return (205,5,24,-10)
    return (14,19,12,14)

def check():
    data=set()
    for h in range(2*5*7*19):
        k,q,a,c=choice(h)
        data.add((k,q,a,c))
        N=a*h+c
        pp=[3,q]+([19 if k>=200 else 5] if k>=100 else [])
        assert N>0 and N%3==2 and N%8 in (2,6)
        assert all(pow(-N,(p-1)//2,p)==1 for p in pp)
    assert {(k,q) for k,q,a,c in data}=={row[:2] for row in ROWS}
    for k,q,a,c in data:
        t={14:'055 235',26:'001 034 212',62:'301 334',-10:'512 545'}[c]
        for pattern in t.split():
            for j,R in [(1,1),(5,-1)]:
                r=[(3+R*int(b))%6 for b in pattern]
                if a==24:r.insert(0,r[0])
                assert sum(r)%6==j
                assert 12*c//a==9*len(r)-5-2*sum(x*y%6 for x,y in combinations(r,2))
    return data

def verify_residues():
    # 用模 12 的代表分别核查两奇一偶的四种构造。
    for j,R in [(1,1),(5,-1)]:
        for A,B,D in product(range(0,12,2),range(1,24,2),range(1,12,2)):
            def valid(t,c):
                r=[(3+x)%6 for x in t]
                if c!=14:r.insert(0,r[0])
                assert sum(r)%6==j
                assert 9*len(r)-5-2*sum(x*y%6 for x,y in combinations(r,2))==c
            if sorted([A%3==0,B%3==0,D%3==0])!=[False,False,True]:continue
            if all(x%3==0 or (x+R)%3==0 for x in (A,B,D)):
                valid((A,B,D),14)
            if B<D:continue
            t=(A//2,(B+D)//2,(B-D)//2)
            if A%3==0 and (B-R)%3==0:
                valid(t,13 if A%4==0 else 31)
            if (A-R)%3==0 and B%3==0:
                if A%4==2:valid(t,-5)
                elif (B+(D if (D-R)%3==0 else -D))%4==0:valid(t,13)

def circles(E,p,k):
    def step(w):
        i,A=w
        for r in E[i][k:k+2]:
            if len(r)==1:
                z,B=r[0]
                if A is None or any(t%p for t in mm(B,A)):return z,B
        return None
    done=set()
    good=set()
    L=set()
    for i in E:
        for r in E[i][k:k+2]:
            if len(r)!=1:continue
            w=r[0]
            seen=set()
            while w and w not in seen and w not in done:
                seen.add(w)
                w=step(w)
            if w in seen:
                t=step(w)
                M=t[1]
                good.add(t[0])
                while t!=w:
                    t=step(t)
                    good.add(t[0])
                    M=mm(t[1],M)
                assert (M[0]+M[4]+M[8])%p
                L.add(norm(axis(M)))
            done.update(seen)
    return L,good

def report(E,row,data):
    k,q,pattern,m,n,t=row
    assert len(E)==m
    for R in E.values():
        assert len(R)==(6 if k>=100 else 4)
        assert all(R)
    L,A=circles(E,3,0)
    if q!=19:
        assert len(A)==m
    else:
        assert (len(L),len(A))==(107,1189)
        E={i:[[e for e in r if e[0] not in A] for r in row] for i,row in E.items() if i not in A}
        assert len(E)==33 and all(len(r)==1 for row in E.values() for r in row[2:4])
        T,B=circles(E,q,2)
        assert len(B)==33 and T=={179,171684338}
        L.update(T)
    assert (len(L),max(L))==(n,t)
    H=set()
    for K,Q,a,c in data:
        if (K,Q)!=(k,q):continue
        for v in L:
            if v<c or (v-c)%a:continue
            h=(v-c)//a
            if choice(h)==(k,q,a,c):H.add(h)
    for h in H:
        for j in (1,5):direct(h,j)
    print(k,q,m,n,t,sorted(H),flush=True)
    return H

if __name__=='__main__':
    if not __debug__:raise RuntimeError('请保留断言')
    data=check()
    verify_residues()
    with TemporaryDirectory() as tmp:
        root=Path(__file__).resolve().parent
        exe=Path(tmp)/('verify.exe' if platform=='win32' else 'verify')
        graph=Path(tmp)/'g.txt'
        run(['g++','-std=c++17','-O3',str(root/'d615four.cpp'),'-o',exe.name],cwd=exe.parent,check=True)
        H=set()
        for row in ROWS:
            with graph.open('wb') as out:
                run([str(exe),*map(str,row[:3])],stdout=out,check=True)
            H.update(report(edges(graph),row,data))
        assert len(H)==39 and max(H)==22772
        print('OK',len(H),max(H))
