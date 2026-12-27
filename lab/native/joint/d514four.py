from d5verify import norms, direct
from itertools import combinations
from pathlib import Path
from subprocess import run
from sys import platform
from tempfile import TemporaryDirectory

def split(N,p):
    return pow(-N,(p-1)//2,p)==1

def arithmetic():
    for h in range(2,3*7*11,3):
        A=20*h-26
        B=20*h-14
        N=40*h+27
        assert split(A,7) or split(B,7) or split(A,11) or split(B,11) or (split(N,7) and split(N,11))
        assert N%8==3 and N%3==N%5==2
    # 28 型的模 11 终图和轴上界 44921 来自 d5verify.py 28。
    for h in range(2,(44921+14)//20+1,3):
        for j in (1,4): direct(h,j)
    for f,j in [(1,1),(-1,4)]:
        r=[0,3*f%5,3*f%5]
        assert sum(r)%5==j and 75-4*j*(5-j)-8*sum(x*y%5 for x,y in combinations(r,2))==27

def verify(data):
    E={}
    for line in data.splitlines():
        key,*rows=line.split('|')
        key=int(key)
        assert len(rows)==6 and key not in E
        E[key]=[]
        for row in rows:
            t=list(map(int,row.split()))
            assert len(t)==10
            E[key].append([(t[0],tuple(t[1:]))])
    L=norms(E,3)
    H=sorted((n-27)//40 for n in L if n>=27 and (n-27)%40==0 and (n-27)//40%3==2)
    assert (len(E),len(L),max(L),H)==(158,19,13067,[5,95,161,326])
    for h in H:
        for j in (1,4): direct(h,j)
    print(len(E),len(L),max(L),H,flush=True)

if __name__=='__main__':
    assert __debug__
    arithmetic()
    with TemporaryDirectory() as d:
        src=Path(__file__).with_suffix('.cpp')
        exe=Path(d)/('d514four.exe' if platform=='win32' else 'd514four')
        run(['g++','-std=c++17','-O3',str(src),'-o',exe.name],cwd=exe.parent,check=True)
        r=run([str(exe),'1333'],stdout=-1,check=True,encoding='ascii')
        verify(r.stdout)
