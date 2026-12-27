"""根号 5 各余数的三平方构造，参数是证明中使用的模型编号。只保留复算源码，在临时目录中编译。"""
from math import gcd
from itertools import combinations, combinations_with_replacement
from math import isqrt
from subprocess import run
from tempfile import TemporaryDirectory
from sys import platform, argv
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
        assert len(rows)==4 and int(x) not in E
        E[int(x)]=[decode(row) for row in rows]
        assert all(len(row)==1 for row in E[int(x)][2:])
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
    idx=0 if p==3 else 2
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

def direct(h, j=0):
    for r in combinations_with_replacement(range(5),3):
        if sum(r)%5!=j:continue
        n=sum(r)//5
        t=h-n*j-5*n*(n-1)//2+sum(x*y//5 for x,y in combinations(r,2))
        if t<0:continue
        def vals(x):
            return {a*x+5*a*(a-1)//2:x+5*a for a in range(isqrt(2*t//5)+3)}
        X,Y,Z=map(vals,r)
        for x in X:
            for y in Y:
                if x+y>t:break
                z=t-x-y
                if z in Z:
                    b=(X[x],Y[y],Z[z])
                    n,k=divmod(sum(b),5)
                    assert j==k and n*j+5*n*(n-1)//2-sum(x*y//5 for x,y in combinations(b,2))==h
                    return b
    raise ValueError(h)


def report(data, model):
    E=edges(data)
    L=norms(E,5)
    if model in (124,12):
        assert all(len(r)==1 for row in E.values() for r in row)
        assert L==norms(E,3)
        rows=([(40,11,3,0),(20,-101,6,2)] if model==124 else [(20,-6,3,1)])
        H={(n-c)//a for n in L for a,c,m,r in rows if n>=c and (n-c)%a==0 and (n-c)//a%m==r}
        for h in sorted(H | set(range(6))):
            for j in (1,4):
                direct(h,j)
        print(model,len(E),len(L),max(L),sorted(H),flush=True)
        assert (len(E),len(L),max(L))==((939,81,728921) if model==124 else (922,45,178949))
        return
    rows=([(40,11,3,0),(40,19,3,1),(20,-89,6,5)] if model==111
          else [(40,-114,6,2)])
    H=set()
    for a,c,m,r in rows:
        H.update((n-c)//a for n in L if (n-c)%a==0 and (n-c)//a%m==r)
    H={h for h in H if h>=0}
    for h in sorted(H | set(range(6))):
        direct(h)
    print(model,len(E),len(L),max(L),sorted(H),flush=True)
    if model==111:
        assert (len(E),len(L),max(L),max(H))==(1152,74,26729891,1336499)
    else:
        assert (len(E),len(L),max(L))==(3395,134,325943894)
        assert sorted(H)==[14,20,26,134,1490,5186,6704,195362]

# 模 11 附加条件。每条转移均输出目的状态和九个矩阵元素。
def joint_report(data,model):
    E={}
    for line in data.splitlines():
        key,*rows=line.split('|')
        key=int(key)
        assert len(rows)==6 and key not in E
        E[key]=[]
        for row in rows:
            cell=list(map(int,row.split()))
            assert len(cell)==10
            E[key].append([(cell[0],tuple(cell[1:]))])
    L=norms(E,5)
    assert (len(E),len(L),max(L))==((1642,57,83531) if model==52 else (2190,78,44921))
    rows=([(20,-26),(10,-84)] if model==52 else [(20,-14),(10,-96)])
    H={(n-c)//a for n in L for a,c in rows if n>=c and (n-c)%a==0 and (n-c)//a%6==5}
    for h in sorted(H):
        for j in (1,4):
            direct(h,j)
    print(model,len(E),len(L),max(L),sorted(H),flush=True)
    return H

def joint_rows():
    covered=set()
    for a,c,f,model in [(20,-26,2,52),(10,-84,-1,52),(20,-14,1,28),(10,-96,2,28)]:
        S={i for i in range(11) if pow(-a*i-c,5,11)==1}
        covered.update(S)
        assert (a*5+c)%3==2 and (a*5+c)%4==2 and c*f*f%5==1
        for j,sign in [(1,1),(4,-1)]:
            for e in (-1,1):
                A,B,C= (1,2*e,1) if model==52 else (2,e,4)
                v=pow(sign*f,-1,5)
                r=[3*v*x%5 for x in (A+B,A-B,C,C)]*(20//a)
                assert sum(r)%5==j
                assert c*(40//a)==25*len(r)-4*j*(5-j)-8*sum(x*y%5 for x,y in combinations(r,2))
    assert covered==set(range(11))

def evaluate(models,folder):
    joint=52 in models or 28 in models
    if joint:joint_rows()
    for name, group in [('d5proof',(111,114,124,12)),('d5joint',(52,28))]:
        selected=[m for m in group if m in models]
        if not selected:continue
        exe=Path(folder)/(name+'.exe' if platform=='win32' else name)
        src=Path(__file__).with_name(name+'.cpp')
        run(['g++','-std=c++17','-O3','-fopenmp',str(src),'-o',exe.name],cwd=exe.parent,check=True)
        heights=set()
        for model in selected:
            arguments=[str(exe),str(model)]
            if name=='d5joint':arguments.append('135353')
            result=run(arguments,stdout=-1,check=True,encoding='ascii')
            if name=='d5joint':
                heights.update(joint_report(result.stdout,model))
            else:
                report(result.stdout,model)
        if selected==[52,28]:
            print('joint',len(heights),max(heights),flush=True)
            assert len(heights)==32 and max(heights)==1703


if __name__=='__main__':
    if not __debug__:
        raise SystemExit("请用未关闭断言的 Python 运行")
    models=list(map(int,argv[1:])) if len(argv)>1 else [111,114]
    if not all(m in (111,114,124,12,52,28) for m in models):
        raise SystemExit('可选模型 111 114 124 12 52 28')
    with TemporaryDirectory() as d:
        evaluate(models,d)
