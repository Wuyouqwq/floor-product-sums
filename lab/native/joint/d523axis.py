"""根号 5 分子余 2、3，逐组从头计算，所有生成的图只在临时目录保留。"""
from math import gcd
from pathlib import Path
from itertools import combinations, combinations_with_replacement
from math import isqrt
from tempfile import TemporaryDirectory
from subprocess import run
from sys import argv, platform

ROOT=Path(__file__).resolve().parent

def edges(path):
    E={}
    for line in Path(path).read_text(encoding='utf-8-sig').splitlines():
        x,*rows=line.split('|')
        def decode(row):
            t=list(map(int,row.split()))
            assert len(t)%10==0
            return [(t[i],tuple(t[i+1:i+10])) for i in range(0,len(t),10)]
        assert int(x) not in E
        E[int(x)]=[decode(row) for row in rows]
    return E
def mm(A,B):
    return tuple(sum(A[3*i+k]*B[3*k+j] for k in range(3)) for i in range(3) for j in range(3))
def axis(A):
    z=(A[7]-A[5],A[2]-A[6],A[3]-A[1])
    d=gcd(*z)
    assert d
    return tuple(x//d for x in z)
def norm(v):return sum(x*x for x in v)

def norms(E,p,k):
    def step(w):
        u,A=w
        for row in E[u][k:k+2]:
            if len(row)!=1:continue
            z,B=row[0]
            if A is None or any(x%p for x in mm(B,A)):return z,B
        raise ValueError((p,w))
    done=set()
    L=set()
    for i in E:
        w=(i,None)
        seen={}
        while w not in seen and w not in done:
            seen[w]=len(seen)
            w=step(w)
        if w in seen:
            t=step(w)
            M=t[1]
            while t!=w:
                t=step(t)
                M=mm(t[1],M)
            assert (M[0]+M[4]+M[8])%p
            L.add(norm(axis(M)))
        done.update(seen)
    return L

def direct(h,j):
    for r in combinations_with_replacement(range(5),3):
        if sum(r)%5!=j:continue
        n=sum(r)//5
        t=h-5*n*(n-1)//2-j*n+sum(x*y//5 for x,y in combinations(r,2))
        if t<0:continue
        def vals(x):
            return {a*x+5*a*(a-1)//2:x+5*a for a in range(int(x==0),isqrt(2*t//5)+3)}
        X,Y,Z=map(vals,r)
        for x in X:
            for y in Y:
                if x+y>t:break
                z=t-x-y
                if z in Z:
                    b=(X[x],Y[y],Z[z])
                    n,r0=divmod(sum(b),5)
                    assert r0==j and min(b)>0
                    assert 5*n*(n-1)//2+n*j-sum(x*y//5 for x,y in combinations(b,2))==h
                    return b
    raise ValueError(h,j)

# 条件、N 的系数和常数、乘数、重数、根的余数、建图顺序、复算数据。
ROWS=[
 ('d523_124',lambda h:h%3==2,40,-21,2,'111','123',(3,5),(939,81,728921,16,3644)),
 ('d523_124',lambda h:h%6==4,20,-69,-1,'222','134',(3,5),(939,81,728921,18,3766)),
 ('d523j_28',lambda h:h%3==0 and h%7 in (1,4),20,14,2,'211','104',(3,5,7),(330,24,10421,3,78)),
 ('d523j_52',lambda h:h%3==0 and h%7 in (0,2,6),20,26,1,'211','202',(3,5,7),(512,31,11861,7,282)),
 ('d523j_68',lambda h:h%3==0 and h%7 in (3,5),20,-34,1,'211','113',(3,5,7),(1010,45,250661,5,129)),
 ('d523j_112',lambda h:h%6==1 and h%11 in (2,4,5,6,10),40,-29,-1,'111','344',(3,5,11),(1389,83,118421,9,1993)),
 ('d523q_112',lambda h:h%6==1 and h%7 in (0,4,5),40,-29,-1,'111','344',(3,5,7),(1445,77,3036806,7,2905)),
 ('d523q_131',lambda h:h%6==1 and h%7 in (2,3),40,-131,-2,'221','342',(3,5,7),(4546,149,2776889,4,913)),
 ('d523v_124',lambda h:h%42==1 and h%11 in (1,7,8),40,-21,2,'111','123',(7,5,11),(420,48,42286,1,1)),
 ('d523v_28',lambda h:h%42==1 and h%11 in (3,9),20,14,2,'211','104',(7,5,11),(2237,103,4210729,0,0)),
 ('d523v_52',lambda h:h%6==1 and h%7==6 and h%11 in (1,8,9),20,26,1,'211','202',(7,5,11),(2790,130,146214,5,2659)),
 ('d523f_74',lambda h:h%6==1 and h%7==6 and h%11 in (3,7),40,-74,1,'411','212',(7,5,11),(5066,122,75389,1,139)),
 ('d5four28',lambda h:h%42==1 and h%11==0,20,-14,-1,'211','421',(7,5,11),(1538,50,45366,1,253)),
 ('d5four52',lambda h:h%6==1 and h%7==6 and h%11==0,20,-26,-2,'211','243',(7,5,11),(1470,54,126726,0,0)),
]

def check_rows():
    covered=set()
    for name,cond,a,c,f,m,t,group,_ in ROWS:
        for j,s in [(3,1),(2,-1)]:
            r=[s*3*int(x)%5 for x,b in zip(t,m) for _ in range(int(b))]
            assert 0<len(r)<=6 and sum(r)%5==j
            assert c*(40//a)==25*len(r)-4*j*(5-j)-8*sum(x*y%5 for x,y in combinations(r,2))
            # 将根余数反解回筛选时用的三平方标签。
            d,e,g=[(s*f)*(s*int(x))%5 for x in t]
            if m in ('111','222'):
                assert sorted([d,e,g])==([1,1,2] if name.endswith('_112') else [1,2,4])
            elif m=='411':
                assert (2*d%5,e,g)==(4,1,2)
            elif m=='221':
                assert (d+e)%5==g==1 and (d-e)%5 in (2,3)
            else:
                assert m=='211'
                A,B,C=3*(e+g)%5,3*(e-g)%5,d
                target={'d5four28':(1,2,1),'d5four52':(3,1,1)}.get(name)
                if target is None:
                    target={'28':(4,1,2),'52':(1,1,2),'68':(2,1,1)}[name.split('_')[1]]
                assert (A,min(B,5-B),C)==target
        for h in range(6*7*11):
            if not cond(h):
                continue
            covered.add(h)
            N=a*h+c
            assert N>0 and N*f*f%5==1
            assert N%8 in {'111':(3,), '222':(3,), '211':(2,6), '221':(5,), '411':(6,)}[m]
            assert all(pow(-N,(p-1)//2,p)==1 for p in group)
            if name=='d523f_74':assert N%3==2
            assert (N%3==0)==name.startswith('d5four')
    assert len(covered)==462

def solve(graphdir):
    hits=set()
    for name,cond,a,c,f,m,t,group,expected in ROWS:
        E=edges(graphdir/(name+'.txt'))
        p=group
        assert E and all(len(row)==2*len(p) and all(len(t)==1 for t in row) for row in E.values())
        L=norms(E,p[0],0)
        for k,q in enumerate(p[1:],1):
            assert L==norms(E,q,2*k)
        H={(n-c)//a for n in L if n>=c and (n-c)%a==0 and cond((n-c)//a)}
        stats=(len(E),len(L),max(L),len(H),max(H,default=0))
        print(name,*stats,flush=True)
        assert stats==expected
        for h in H:
            direct(h,2)
            direct(h,3)
        hits.update(H)
    assert (len(hits),max(hits))==(74,3766)
    print('OK',462,len(hits),max(hits),flush=True)

def rebuild(tmp):
    exe=tmp/('proof.exe' if platform=='win32' else 'proof')
    jobs={}
    for name,_,_,_,_,_,_,group,_ in ROWS:
        if name=='d523_124':
            path,args=ROOT/'d5proof.cpp',['124']
        elif name.startswith('d5four'):
            path,args=ROOT/'d5four.cpp',[name[-2:],'1557']
        elif name.startswith('d523f'):
            path,args=ROOT/'d523f.cpp',['74','1557']
        else:
            p,_,q=group
            path=ROOT/'d523proof.cpp'
            args=[name.split('_')[1], '135353' if p==3 else '1557',str(p),str(q)]
        jobs.setdefault(path,{})[name]=args
    for path,cases in jobs.items():
        run(['g++','-std=c++17','-O3','-fopenmp',str(path),'-o',exe.name],cwd=exe.parent,check=True)
        for name,args in cases.items():
            print('>',name,flush=True)
            with (tmp/(name+'.txt')).open('wb') as graph:
                run([str(exe),*args],check=True,stdout=graph)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('请保留断言')
    check_rows()
    assert len(argv)==1
    with TemporaryDirectory() as scratch:
        workdir=Path(scratch)
        rebuild(workdir)
        solve(workdir)
