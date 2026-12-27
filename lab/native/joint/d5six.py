from d5verify import norms, direct
from itertools import combinations
from pathlib import Path
from subprocess import run
from sys import platform
from tempfile import TemporaryDirectory

# 模 11 的 52 组，模 7 的 52、28 组，附加模 11 直线的 69 组。
rows=[
    (11,52,'135353',(1642,57,83531),[5,8,11,17,26,140,170]),
    (7,52,'135353',(798,37,6011),[11,17,62]),
    (7,28,'135353',(971,47,13214),[2,8,11,44,53,86,95,155,323,326]),
    (7,69,'1353',(3301,74,95849),[14,32,35,47,53,56]),
]
def target(k):
    if k==69:return 40,69
    return 20,-k//2

def arithmetic():
    def split(N,p):return pow(-N,(p-1)//2,p)==1
    for h in range(2,3*7*11,3):
        ok=False
        for p,k,*_ in rows:
            a,c=target(k)
            N=a*h+c
            assert N>0 and N%3==2
            assert (N%8==5 if k==69 else N%4==2)
            assert N*(1 if k==28 else 4)%5==1
            if split(N,p) and (k!=69 or split(N,11) or N%11==0):
                ok=True
        assert ok
    for s,j in [(1,1),(-1,4)]:
        for e in (-1,1):
            for k in (28,52,69):
                A,B,C={28:(2,e,4),52:(1,2*e,1),69:(1,e,2)}[k]
                f=s*(1 if k==28 else 2)
                if k==69:
                    z=(C,3*(A+B),3*(A+B),3*(A-B),3*(A-B))
                else:
                    z=(A+B,A-B,C,C)
                r=[3*t*pow(f,-1,5)%5 for t in z]
                assert sum(r)%5==j
                assert (69 if k==69 else -k)==25*len(r)-16-8*sum(x*y%5 for x,y in combinations(r,2))

def verify(data,p,k,path,stats,heights):
    E={}
    for line in data.splitlines():
        key,*args=line.split('|')
        key=int(key)
        assert len(args)==6 and key not in E
        E[key]=[]
        for row in args:
            v=list(map(int,row.split()))
            assert v and len(v)%10==0
            E[key].append([(v[i],tuple(v[i+1:i+10])) for i in range(0,len(v),10)])
        assert all(len(r)==1 for r in E[key][:2])
    L=norms(E,3)
    a,c=target(k)
    H=sorted({(n-c)//a for n in L if n>=c and (n-c)%a==0 and (n-c)//a%3==2})
    assert (len(E),len(L),max(L))==stats and H==heights
    for h in H:
        for j in (1,4):
            direct(h,j)
    print(p,k,*stats,H,flush=True)

if __name__=='__main__':
    if not __debug__:raise SystemExit("请用未关闭断言的 Python 运行")
    arithmetic()
    with TemporaryDirectory() as d:
        exe=Path(d)/('d5six.exe' if platform=='win32' else 'd5six')
        for q,name in [(11,'d5joint.cpp'),(7,'d5six.cpp')]:
            src=Path(__file__).with_name(name)
            run(['g++','-std=c++17','-O3','-fopenmp',str(src),'-o',exe.name],cwd=exe.parent,check=True)
            for row in rows:
                p,k,path,*_=row
                if p!=q:continue
                r=run([str(exe),str(k),path],stdout=-1,check=True,encoding='ascii')
                verify(r.stdout,*row)
