from math import gcd,isqrt
import subprocess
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
from pathlib import Path
from tempfile import TemporaryDirectory
def finish(lines,primes):
    adj={}
    for row in lines:
        start,*arcs=row.split('|');i=int(start)
        assert len(arcs)==len(primes)*2
        L=[]
        for arc in arcs:
            vals=list(map(int,arc.split()))
            assert vals and len(vals)%10==0
            L.append([(vals[k],tuple(tuple(vals[j:j+3])for j in range(k+1,k+10,3)))for k in range(0,len(vals),10)])
        adj[i]=L
    ls=[sum(len(adj[i][2*u+j])!=1 for i in adj for j in range(2))for u in range(len(primes))]
    print('status adj',len(adj),ls,flush=True)
    assert 0 in ls
    u=ls.index(0);p=primes[u]
    print("period prime",p,flush=True)
    E={}
    for i in adj:
        for j in range(2):
            (a,M),=adj[i][2*u+j]
            k,=[v for v in range(2) if any(x%p for row in mm(adj[a][2*u+v][0][1],M)for x in row)]
            E[(i,j)]=[((a,k),M)]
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
            adjugate=tr((cross(y,z),cross(z,x),cross(x,y)))
            W[a]=prim(mul(adjugate,W[b]))
    U=set()
    fails=0
    for i,e in E.items():
        for j,B in e:
            if not mul(B,W[i]) in (scale(W[j],p),scale(W[j],-p)):fails+=1
        U.add(dot(W[i],W[i]))
    print('fails',fails,'count',len(U),'max',max(U),flush=True)
    assert not fails
    return U

rows=[
    (108,'E11','1733',1462,56,44117),
    (59,'R','175',553,40,14181),
    (76,'F','175',808,46,226806),
    (-36,'Q','1333',2084,51,41366),
    (-60,'Q','1333',2934,66,140069),
    (84,'P1','133',677,19,33446),
    (84,'P2','1333',2304,45,816074),
    (84,'P3','1333',662,19,183134),
    (84,'P4','1333',457,17,11249),
    (84,'P5','1333',481,17,30401),
    (84,'P6','1333',722,17,26054),
    (-84,'P1','1333',93,4,1106),
    (-84,'P2','1333',346,9,25046),
    (-84,'P3','1333',200,6,13349),
    (-84,'P4','1333',370,12,38969),
    (-84,'P5','1333',164,6,13349),
    (-84,'P6','1333',1367,25,61859),
]
classes={
    59:[2,92,152],
    76:[32,101],
    84:[53,68],
    108:[11,17,38,47,62,71,77,83,113,116,128,137,143,146,161],
    -36:[8,23,158],
    -84:[107,122],
    -60:[98],
}

def chosen(c,t,h):
    if h<0 or h%165 not in classes[c]:return False
    return not t.startswith('P') or (4*h+c//14)%7==int(t[1])
def factors(c):
    return 1 if c==59 else 2
def primes(t):
    if t.startswith('P'):return (3,5,11)
    return {'Q':(3,5,7,11),'E11':(3,11,7),'F':(5,7,11),'R':(5,7,11)}[t]
def check():
    # 先核对三份构造合起来覆盖模 15 余 2、8、11 的全部差分。
    for h in range(1155):
        if h%15 not in (2,8,11):continue
        if h%165 in (26,41,56,86,131):
            assert h%55 in (1,4,9,19,21,26,31,34,41,54)
            continue
        found=[(c,t)for c,t,*_ in rows if chosen(c,t,h)]
        if not found:
            assert h%105 in (23,26,47)
            continue
        (c,t),=found
        n,r=divmod(56*h+c,factors(c))
        assert not r and n>0
        assert (n%8==3 if c==59 else n%4==2)
        for p in primes(t):
            assert (-n)%p in {i*i%p for i in range(1,p)}
        if t=='R':assert n%3==0
        if t.startswith('P'):assert n%7==0 and (n//7)%7==int(t[1])
    for c,t,*_ in rows:
        assert any(chosen(c,t,h)for h in range(1155))

def small(h,j):
    # 两个分子从小到大试，第三个先按平方根恢复，最后用原取整公式核验。
    B=7+isqrt(14*max(h,0)+27)
    for a in range(B):
        for b in range(a,B):
            r=(j-a-b)%7
            D=56*h+107-8*(a*b%7+a*r%7+b*r%7)-(2*a-7)**2-(2*b-7)**2
            if D<0:continue
            t=isqrt(D)
            if t*t!=D or not t%2:continue
            for sign in (1,-1):
                z=(7+sign*t)//2
                if z<0 or z%7!=r:continue
                n,k=divmod(a+b+z,7)
                assert k==j and 7*n*(n-1)//2+n*j-a*b//7-a*z//7-b*z//7==h
                return a,b,z
    raise ValueError(h,j)


def prove(exe):
    exc=set()
    for c,t,pattern,size,cnt,top in rows:
        print('case',c,t,pattern,flush=True)
        result=subprocess.run([str(exe),str(c),t,pattern],stdout=subprocess.PIPE,text=True,check=True)
        lines=result.stdout.splitlines()
        assert len(lines)==size
        U=finish(lines,primes(t))
        assert len(U)==cnt and max(U)==top
        cur=set()
        for n in U:
            h,r=divmod(factors(c)*n-c,56)
            if not r and chosen(c,t,h):cur.add(h)
        print('small',sorted(cur),flush=True)
        exc.update(cur)
    assert sorted(exc)==[2,8,11,17,23,53,71,92,98,113,122,353,398,428,887,1478,2708,4178]
    for h in sorted(exc):
        print('direct',h,small(h,2),small(h,5))
    print('done',len(exc),max(exc))

def main():
    assert __debug__
    check()
    root=Path(__file__).resolve().parent
    with TemporaryDirectory() as td:
        exe=Path(td)/'d725more.exe'
        subprocess.run(['g++','-O3','-std=c++17',str(root/'d725more.cpp'),'-o',exe.name],cwd=exe.parent,check=True)
        prove(exe)
if __name__=='__main__':main()
