"""Last exceptional rows for c >= 1/5, then earliest improvements for k=3..16."""
from itertools import combinations
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without -O to enable the proof checks.")

D = 1024
Z = D*D

def C(h): return h*(h-1)//2

def visit(L,U,V):
    """Exclude all targets in one ordered box, or split it."""
    global nodes,pure
    nodes+=1
    q=rest=sum(L)
    if q>=V: return
    for i in range(h):
        rest-=L[i]
        U[i]=min(U[i],(V-rest+i)//(i+1))
        if L[i]>U[i]: return
    V=min(V,T-sum(x for x,u in zip(L,U) if U[0]*u<Z+A))
    if q>=V: return
    # Required score beyond the one-point high clique.
    label=sum(1+(u*D-Z)//A for u in U)
    goal=C(p)+1+m*max(0,p-label)-C(h)
    w=loss=0
    for i,j in pairs:
        v=(U[i]*U[j]-Z)//A
        w+=v
        loss+=max(0,L[i]-U[j])**2+2*h*max(0,L[i]*L[j]-Z-v*A)
    need=goal-w
    b=max(q,T//2)
    if need*Z>=b*(T-b): return
    # Maximize 2*r*x-a*x*x over x >= q.
    a=2*h*A-(h-1)*Z
    r=h*A*T
    e=2*h*A*goal+(h-1)*h*h*Z+loss
    v=max(r,a*q)
    if v*(2*r-v)<=a*Z*e: return
    if not m and l is not None and U[0]**2<Z+2*A and (T-q)*U[0]<(l+1)*Z:
        pure+=1
        return
    # Optimistic cost of the required low-high score.
    if need>0:
        prices=sorted((Z+j*A)//u for u in U for j in range(1+(u*D-Z)//A))
        dp=[0]
        for n in range(1,need+1):
            cost=min(dp[n-j]+c for j,c in enumerate(prices[:n],1))
            if q+cost>=T: return
            dp.append(cost)
        V=min(V,T-cost)
    d,i=max((U[i]-L[i],i) for i in range(h))
    if d<=1: raise ValueError(k,m,h,L,U,q,need)
    b=(U[i]+L[i])//2
    visit(L,U[:i]+[min(u,b) for u in U[i:]],V)
    visit([max(x,b) for x in L[:i+1]]+L[i+1:],U,V)

def check(k, allowance, patterns):
    global nodes,pure,m,p,T,h,l,pairs
    nodes=pure=0
    for m in range(k-2):
        p=k-m
        T=p*D+allowance
        for h in range(2,p):
            l=patterns.get((k,h))
            pairs=list(combinations(range(h),2))
            visit([D]*h,[T]*h,T)
    return nodes,pure

if __name__ == "__main__":
    last={(4,2):3,(6,4):1,(8,5):2,(11,7):2,(11,8):0,(13,8):3}
    total=ends=0
    for k in range(4,16):
        S=((7*D+isqrt(33*Z))//8 if k<=5 else (9*D+isqrt(41*Z))//10 if k<=7
           else (6*D+isqrt(22*Z))//7 if k<=10 else 3*D//2)
        A=S*S-Z
        boxes,hits=check(k,D,last)
        total+=boxes
        ends+=hits
        print('last',k,boxes,hits,flush=True)
    assert (total, ends) == (87414, 48)
    print('last total',total,ends,flush=True)

    # Each allowance is an even integer strictly above D times a valid price
    # throughout the slab 1+lo/32 <= 1/(1-c) <= 1+hi/32. None means infinity.
    early={(3,2):1,(5,4):0,(6,4):1,(8,6):0,(11,7):2,(11,8):0,(16,11):1}
    total=ends=0
    for lo,hi,allowance,witness in [
        (0,1,390,(11,7,2)), (1,3,492,(6,4,1)), (3,6,608,(6,4,1)),
        (6,12,750,(3,2,1)), (12,None,850,None)]:
        A=Z*(32+lo)//32
        if witness is None:
            assert 8*Z < (2*D+allowance)**2
        else:
            k,n,l=witness
            B=Z*(64+hi)//32
            assert n*(n+l-1)==C(k)+1 and 2*n>l
            assert (n*B+l*Z)**2 < B*(k*D+allowance)**2
        assert not allowance%2
        boxes=hits=0
        for k in range(3,17):
            count,equality=check(k,allowance,early)
            boxes+=count
            hits+=equality
        print('early',lo,boxes,hits,flush=True)
        total+=boxes
        ends+=hits
    assert (total, ends) == (307890, 132)
    print('early total',total,ends)
