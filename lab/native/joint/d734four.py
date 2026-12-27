from math import gcd
from itertools import combinations, combinations_with_replacement
from math import isqrt
from subprocess import run
from tempfile import TemporaryDirectory
from sys import platform
from pathlib import Path
I=(1,0,0,0,1,0,0,0,1)
def edges(data):
    E={}
    for line in data.splitlines():
        x,*rows=line.split('|')
        def decode(row):
            t=list(map(int,row.split()))
            assert len(t)%10==0
            return [(t[i],tuple(t[i+1:i+10])) for i in range(0,len(t),10)]
        assert len(rows) in (6,8) and int(x) not in E
        E[int(x)]=[decode(row) for row in rows]
        assert all(E[int(x)]) and all(len(row)==1 for row in E[int(x)][:2])
    return E
def mm(A,B):
    return tuple(sum(A[3*i+k]*B[3*k+j] for k in range(3)) for i in range(3) for j in range(3))
def axis(A):
    z=(A[7]-A[5],A[2]-A[6],A[3]-A[1])
    d=gcd(*z)
    assert d
    return tuple(x//d for x in z)
def norm(v):return sum(x*x for x in v)
def tracepath(E,start,p):
    seen={};s=start;M=I;prev=None;edges=[]
    idx=0
    while (s,prev) not in seen:
        seen[s,prev]=len(edges)
        ok=[row[0]for row in E[s][idx:idx+2]if len(row)==1 and (prev==None or any(x%p for x in mm(row[0][1],prev)))]
        if not ok:return None
        s,prev=ok[0]
        edges.append(prev)
    cyc=edges[seen[s,prev]:]
    for M_ in cyc:
        M=mm(M_,M)
    assert (M[0]+M[4]+M[8])%p
    return len(cyc),norm(axis(M))
def norms(E,p):
    R=[tracepath(E,u,p) for u in E]
    assert all(R)
    return {n for l,n in R}



from d734verify import finish, small, tests, choose
root=Path(__file__).resolve().parent
cases={3:('Q','1333',1341,63,39371),75:('E11','1733',818,59,58043),124:('R','175',1241,47,223926)}

def norm_for(c,h):
    return (56*h+c)//(2 if c==124 else 1)

def cover():
    for h in range(825):
        if h%15 not in (10,13):
            assert choose(h) in [z[:2] for z in tests[:8]]
        elif h%15==10:
            n=norm_for(75,h)
            assert n%3==2 and n%5==0 and n%7==5 and n%8==3
        else:
            for c in cases:
                n=norm_for(c,h)
                assert n%3==(0 if c==124 else 2)
                if c!=75:assert n%5 in (1,4)
                assert n%7 in (3,5,6)
                assert n%4==2 if c==124 else n%8==3
            assert any(pow(-norm_for(c,h),5,11)==1 for c in cases)

def diamond(text,k):
    data=text.splitlines()
    n=int(data[0].split()[-1])
    L=finish(data,111)
    assert (n,len(L),max(L))==((1788,86,4105205) if k==1 else (8,4,131))
    H=set()
    for a in L:
        N=a*(1 if k==1 else 25)
        if N%5 or (N%25==0)!=(k==2):continue
        h,r=divmod(N-75,56)
        if not r and h>=0 and h%15==10:H.add(h)
    print('5-adic',k,n,len(L),max(L),sorted(H),flush=True)
    return H

def report(text,c):
    p=5 if c==124 else 3
    E=edges(text)
    for A in E.values():
        assert len(A)==(8 if c==3 else 6)
        for ((t,M),) in A[:2]:
            assert t in E and mm(M,tuple(M[3*j+i] for i in range(3)for j in range(3)))==tuple(p*p*v for v in I)
    L=norms(E,p)
    assert (len(E),len(L),max(L))==cases[c][2:]
    H=set()
    for n in L:
        h,r=divmod((2 if c==124 else 1)*n-c,56)
        if not r and h>=0 and h%15==13 and pow(-n,5,11)==1:H.add(h)
    print('c',c,len(E),len(L),max(L),sorted(H),flush=True)
    return H

def check():
    assert __debug__, '请保留断言'
    cover()
    with TemporaryDirectory() as d:
        exe=Path(d)/('verify.exe' if platform=='win32' else 'verify')
        def compile_source(name):
            run(['g++','-std=c++17','-O3',str(root/name),'-o',exe.name],cwd=exe.parent,check=True)
        def call(*args):
            return run([str(exe),*map(str,args)],stdout=-1,check=True,encoding='ascii').stdout
        H=set()
        compile_source('d734diamond.cpp')
        for k in (1,2):
            H.update(diamond(call(k*1000+111,75,'133n3n3n3n3n'),k))
        compile_source('d734four.cpp')
        for c,(tag,pattern,*_) in cases.items():
            H.update(report(call(c,tag,pattern),c))
        assert len(H)==17 and max(H)==29605
        for h in sorted(H):
            print(h,small(3,h),small(4,h))
        print('OK',len(H),max(H))

if __name__=='__main__':
    check()
