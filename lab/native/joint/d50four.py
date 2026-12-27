from d5verify import direct,edges,norms
from itertools import combinations
from pathlib import Path
from subprocess import run
from sys import platform
from tempfile import TemporaryDirectory

def arithmetic():
    for h in range(2,21,3):
        assert pow(-20*h-34,3,7) in (0,1) or pow(-20*h-46,3,7) in (0,1) or pow(-20*h-22,3,7)==1
    for k,V in [(68,[(0,2,0),(0,-2,0)]),(92,[(0,1,0),(0,-1,0)]),
                (44,[(3,2,2),(3,-2,2),(2,2,3),(2,-2,3)])]:
        assert (40+k//2)%3==2 and k//2%4==2
        for a,b,c in V:
            r=[3*t%5 for t in (a+b,a-b,c,c)]
            assert sum(r)%5==0
            assert 100-8*sum(x*y%5 for x,y in combinations(r,2))==k

def verify(data,model):
    E=edges(data)
    assert all(len(row)==1 for rows in E.values() for row in rows)
    L=norms(E,3)
    if model=='line':
        assert (len(E),len(L),max(L))==(502,23,7721)
        cases=[(34,[8,29,56,62]),(46,[5,26,167])]
    else:
        assert (len(E),len(L),max(L))==(31,4,482)
        cases=[(22,[23])]
    for c,expect in cases:
        H=sorted((n-c)//20 for n in L if n>=c and (n-c)%20==0 and (n-c)//20%3==2)
        assert H==expect
        for h in H:direct(h)
        print(c*2,len(E),len(L),max(L),H,flush=True)

if __name__=='__main__':
    assert __debug__
    arithmetic()
    with TemporaryDirectory() as d:
        exe=Path(d)/('d50four.exe' if platform=='win32' else 'd50four')
        for model,path in [('line','135353'),('d44','13733')]:
            src=Path(__file__).with_name('d50'+model+'.cpp')
            run(['g++','-std=c++17','-O3',str(src),'-o',exe.name],cwd=exe.parent,check=True)
            r=run([str(exe),path],stdout=-1,check=True,encoding='ascii')
            verify(r.stdout,model)
