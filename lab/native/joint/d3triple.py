"""分母三，三项式的平方因子证书。Python 3.9+，只用整数。"""
from itertools import product, permutations
from math import gcd, isqrt

I=((1,0,0),(0,1,0),(0,0,1))
def dot(x,y): return sum(a*b for a,b in zip(x,y))
def mv(M,v): return tuple(dot(r,v) for r in M)
def mul(c,v): return tuple(c*x for x in v)
def add(v,w,c=1): return tuple(a+c*b for a,b in zip(v,w))
def prim(v): return tuple(x//gcd(*v) for x in v)
def mod3(v): return tuple((x+1)%3-1 for x in v)

# 用顶点射线精确裁剪，只保留有内部的方向块。
def cut(P,f):
    a=[dot(x,f) for x in P]
    if max(a)<=0: return ()
    if min(a)>=0: return P
    R=[]
    for j,v in enumerate(P):
        if a[j]*a[j-1]<0:
            R.append(prim(add(mul(abs(a[j]),P[j-1]),v,abs(a[j-1]))))
        if a[j]>=0:R.append(v)
    return tuple(R)

def clip(P,L):
    for f in L:
        P=cut(P,f)
        if not P:break
    return P

def avoid(P,H):
    C=[P]
    for L in H:
        D=[]
        for V in C:
            if not clip(V,L):
                D.append(V)
                continue
            for f in L:
                W=cut(V,mul(-1,f))
                if W:D.append(W)
                V=cut(V,f)
        C=D
        if not C:break
    return C

# 四元数 (a,K,u,v) 的旋转分子。a,u,v 的区间宽度均为 h。
def bounds(K,a,u,v,h):
    A,U,V=a+h,min(K,u+h),min(K,v+h)
    S=K*K
    return [
    [(S+a*a-U*U-V*V,S+A*A-u*u-v*v),(2*(K*u-A*V),2*(K*U-a*v)),(2*(K*v+a*u),2*(K*V+A*U))],
    [(2*(K*u+a*v),2*(K*U+A*V)),(u*u+a*a-S-V*V,U*U+A*A-S-v*v),(2*(u*v-K*A),2*(U*V-K*a))],
    [(2*(K*v-A*U),2*(K*V-a*u)),(2*(u*v+K*a),2*(U*V+K*A)),(v*v+a*a-S-U*U,V*V+A*A-S-u*u)]]

# 按 (i,j,k) 放入 x,sy,tz，再按相反顺序和相同符号复位。
# 码的三个二进制位依次表示第一、二、三根要翻转符号。
def lows(M,target,d):
    def lo(p,s):return p[0] if s>0 else -p[1]
    for i,j,k in permutations(range(3)):
        for s,t in product((-1,1),repeat=2):
            for r in target:
                x,y,z=(1-2*((r>>q)&1) for q in range(3))
                yield ((lo(M[i][i],x),lo(M[i][j],s*x),lo(M[i][k],t*x)),
                       (lo(M[j][i],s*y),lo(M[j][j],y),lo(M[j][k],t*s*y)),
                       (lo(M[k][i],t*z),lo(M[k][j],s*t*z),lo(M[k][k],z)))[:d]

P0=((1,0,0),(1,1,0),(0,0,1))
P1=((1,0,0),(2,1,0),(0,0,1))
P2=((2,1,0),(1,1,0),(0,0,1))
P3=((1,0,0),(1,1,0),(1,1,1))

def certify(d,b,c,goal,P):
    K=256
    def test(M):
        H=list(lows(M,goal,d))
        if any(all(dot(f,v)>=0 for f in L for v in P) for L in H):return True
        if any(not any(all(dot(f,v)>=0 for f in L)for L in H)for v in P):return False
        return not avoid(P,H)
    def signs(M,j):
        for k in range(j,9):
            x,y=divmod(k,3)
            lo,hi=M[x][y]
            if lo<0<hi:
                M[x][y]=(lo,0)
                ok=signs(M,k+1)
                M[x][y]=(0,hi)
                ok=ok and signs(M,k+1)
                M[x][y]=(lo,hi)
                return ok
        return test(M)
    S=[(a,0,0,K) for a in (0,K,2*K)]
    total=0
    while S:
        a,u,v,h=S.pop()
        if v>u or a*a*(10000-c*c)>c*c*(K*K+(u+h)**2+(v+h)**2):continue
        if (a+h)**2*(10000-b*b)<b*b*(K*K+u*u+v*v):continue
        M=bounds(K,a,u,v,h)
        total+=1
        if a+h<=K:M[0][1]=max(0,M[0][1][0]),M[0][1][1]
        if test(M) or (8*h<=K and signs(M,0)):continue
        assert h>1,(d,b,c,goal,a,u,v)
        m=h//2
        S.extend((a+i,u+j,v+k,m) for i,j,k in product((0,m),repeat=3))
    return total

# d, 100 倍角度参数的下限及上限，目标翻转码，输入次序
cases=[(2,10,30,(3,),P0),(2,10,30,(1,),P1),
       (2,55,67,(1,),P2),(2,55,67,(2,),P0),
       (3,57,62,(1,6),P3),(3,57,62,(2,5),P3),(3,30,35,(3,4),P3),
       (3,33,38,(3,5,6),P3)]
cases.extend((3,80,86,(i^1,i^2,i^4),P3) for i in (0,3,5,6))

def matrices(L):
    for a in range(1,isqrt(L)+1):
        if (L-a*a)%9:continue
        k=(L-a*a)//9
        for v in range(isqrt(k//3)+1):
            for u in range(v,isqrt((k-v*v)//2)+1):
                B=isqrt(k-u*u-v*v)
                if B*B+u*u+v*v==k:
                    M=bounds(3*B,a,3*u,3*v,0)
                    yield M
                    yield list(zip(*M))

def small_primes():
    fail={2:set(),3:set()}
    total=0
    for p in range(5,25601):
        if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
        total+=1
        L=p*(2 if p%3==2 else 4)
        squares=[10000*a*a for a in range(1,isqrt(L)+1)
                 if (L-a*a)%9==0 and (p%3==2 or a%2)]
        todo={(d,goal,P):[P] for d,b,c,goal,P in cases
              if not any(b*b*L<=x<=c*c*L for x in squares)}
        if not todo:continue
        for M in matrices(L):
            for k,V in list(todo.items()):
                d,goal,P=k
                H=list(lows(M,goal,d))
                U=[r for w in V for r in avoid(w,H)]
                if U:todo[k]=U
                else:del todo[k]
            if not todo:break
        if p==5:assert not any(d==3 and len(goal)==2 for d,goal,P in todo)
        for d,goal,P in todo:fail[d].add(p)
    print('primes',total,fail)
    assert fail=={2:{7,13,17},3:{5,7,13,19}}

def lifts(p):
    A=set()
    for a,b,c,d in product(range(-isqrt(p),isqrt(p)+1),repeat=4):
        if a*a+b*b+c*c+d*d!=p:continue
        v=(b,c,d);R=[]
        for e in I:
            w=tuple(v[i-2]*e[i-1]-v[i-1]*e[i-2]for i in range(3))
            f=add(add(mul(a*a-dot(v,v),e),v,2*dot(e,v)),w,2*a)
            R.append(max(f,mul(-1,f)))
        A.add(tuple(sorted(R)))
    assert len(A)==p+1
    for M in A:
        assert all(dot(M[i],M[j])==(p*p if i==j else 0)for i,j in product(range(3),repeat=2))
    return sorted(A)

# 每段三步的被 3 整除的坐标编号，检查只可能恒定或交替。
def triple(p,same):
    T=[]
    for i in range(3):
        M=[add(mul(3,r),(2,2,2),-1)for r in I]
        M[i]=mul(-1,M[i]);T.append(tuple(M))
    H={};P=[]
    for r in set(permutations((0,1,-1))):
        A=[]
        for M in [I]+lifts(p):
            g=mod3(mul(p if M==I else 1,mv(M,r)))
            X,Y=[mul(a,v)for a,v in zip(g,M)if a]
            A.extend([(X,Y)] if same else [(X,mul(-1,Y)),(mul(-1,X),Y)])
        H[r]=A
        for s in product((1,-1),repeat=3):
            V=tuple(mul(a,b)for a,b in zip(s,I))
            P.extend((r,B,())for B in avoid(V,A))
    for t in range(3):
        E=[]
        for r,B,s in P:
            for a in range(3):
                u=mod3(add(r,(a,a,a)))
                i=u.index(0)
                W=tuple(prim(mv(T[i],x))for x in B)
                E.extend((u,C,s+(i,))for C in avoid(W,H[u]))
        P=E
    W={w for _,_,w in P}
    print('words',p,same,sorted(W))
    assert all(x==z for x,y,z in W)

if __name__=='__main__':
    assert __debug__
    print('boxes',[certify(*args)for args in cases])
    small_primes()
    for p in (7,13,17):
        for same in (False,True):triple(p,same)
