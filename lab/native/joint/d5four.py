from d5verify import direct, norms
from itertools import combinations
from pathlib import Path
from subprocess import run
from sys import platform
from tempfile import TemporaryDirectory

def test_residues(k):
    for p,expect in [(7, {1,2,4} if k==28 else {3,4,6}),
                     (11,{0,1,3,6,10} if k==28 else {0,4,5,6,8})]:
        assert {h for h in range(p) if pow(k//2-20*h,(p-1)//2,p)==1}==expect
    assert (20-k//2)%3==0 and (20-k//2)%4==2
    for j,sign in [(2,1),(3,-1)]:
        f=sign*(1 if k==28 else 2)
        assert (-k//2*f*f)%5==1
        for e in (-1,1):
            A,B,C=(1,2*e,1) if k==28 else (3,e,1)
            r=[3*t*pow(f,-1,5)%5 for t in (A+B,A-B,C,C)]
            assert sum(r)%5==j
            assert -k==25*4-4*j*(5-j)-8*sum(x*y%5 for x,y in combinations(r,2))

def verify(data,k):
    test_residues(k)
    E={}
    for line in data.splitlines():
        key,*rows=line.split('|')
        key=int(key)
        assert len(rows)==6 and key not in E
        E[key]=[]
        for row in rows:
            z=list(map(int,row.split()))
            assert len(z)==10
            E[key].append([(z[0],tuple(z[1:]))])
    L=norms(E,5)
    expected=(1538,50,45366) if k==28 else (1470,54,126726)
    assert (len(E),len(L),max(L))==expected
    H=sorted({(n+k//2)//20 for n in L if (n+k//2)%20==0 and (n+k//2)//20%3==1})
    assert H==([1,22,25,43,58,67,121,253,529,835,2269] if k==28
               else [4,94,115,118,3580,3616,4444])
    for h in H:
        for j in (2,3):
            direct(h,j)
    print(k,len(E),len(L),max(L),H,flush=True)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit("请用未关闭断言的 Python 运行")
    with TemporaryDirectory() as d:
        src=Path(__file__).with_name('d5four.cpp')
        exe=Path(d)/('d5four.exe' if platform=='win32' else 'd5four')
        run(['g++','-std=c++17','-O3','-fopenmp',str(src),'-o',exe.name],cwd=exe.parent,check=True)
        for k in (28,52):
            r=run([str(exe),str(k),'1557'],stdout=-1,check=True,encoding='ascii')
            verify(r.stdout,k)
