"""Independent integer certificates for the third-root tail catalogue.

Run with Python 3 and assertions enabled. Real-valued iterations only suggest
dual weights. Every exclusion uses integer arithmetic.
"""
from collections import Counter, defaultdict
from functools import lru_cache
from math import isqrt,sqrt

BASE={0,3,6}
OTH=(1,2,4,5)
def H(s):return (s*s-3*s+2*bool(s%3))//6

def enumerate_tails(cap,limit):
    # E<cap/10000, minimum bonus=limit
    A=cap
    D=10_000
    step=D//10
    count=Counter()
    results=defaultdict(set)
    @lru_cache(None)
    def edge(b,r,c,s):
        return (((10*b+r+1)*(10*c+s+1)-1)//300)
    def good(b,q):
        for i,a in enumerate(b):
            if a in BASE:
                t=sum(max(0,q[i][j]-a*c//3) for j,c in enumerate(b) if j!=i)
                if t<(3 if a==6 else 1):
                    return False
        return True
    def check(J):
        # J a list of integer parts and fractional deciles.
        count['boxes']+=1
        b=tuple(c for c,p in J)
        n=len(b)
        S=sum(b)
        L=[D*c+p*step for c,p in J]
        U=[l+step for l in L]
        left=A+D*S-sum(L)
        assert left>0
        Q=[[0]*n for i in range(n)]
        lo=[[0]*n for i in range(n)]
        edges=[]
        score=qlo=0
        for i,(a,p) in enumerate(J):
            u,v=L[i],U[i]
            for j in range(i):
                c=b[j]
                h,w=L[j],U[j]
                total=min(u+h+left,v+w)
                x=max(2*u,2*(total-w),min(total,2*v,2*(total-h)))
                l=max(0,a*c//3-int(a==6 and c in (1,2)),(u*h-1)//(3*D*D))
                z=(x*(2*total-x)-1)//(12*D*D)
                assert l<=z
                if l<z: edges.append((i,j))
                Q[i][j]=Q[j][i]=z
                lo[i][j]=lo[j][i]=l
                score+=z
                qlo+=l
        base=H(S)
        if score<base+limit or qlo>base+2 or not good(b,Q):
            return
        count['survive']+=1
        count['ambig']+=len(edges)
        count['widest']=max(count['widest'],len(edges))
        def graphs(k,total):
            if total<base+limit:return
            if k==len(edges):
                if total>base+2:return
                if total==base+2 and S%3:return
                if total>base+limit and cap<9000:return
                if not good(b,Q):return
                for i in range(n-1):
                    if any(Q[i][j]>Q[i+1][j] for j in range(n) if j!=i and j!=i+1):
                        return
                flat=tuple(Q[i][j] for i in range(n) for j in range(i))
                results[b].add((total-base,flat))
                return
            i,j=edges[k]
            z=Q[i][j]
            low=max(lo[i][j],z+base+limit-total)
            if j:low=max(low,Q[i][j-1])
            if i-1>j:low=max(low,Q[i-1][j])
            for v in range(z,low-1,-1):
                Q[i][j]=Q[j][i]=v
                graphs(k+1,total-(z-v))
            Q[i][j]=Q[j][i]=z
        graphs(0,score)
    def head(T,left,F):
        count['heads']+=1
        b6=sum(b==6 for b,p in T)
        b3=sum(b==3 for b,p in T)
        b0=sum(b==0 for b,p in T)
        # Additional vertices have errors <1/10 and thus no pair gains.
        v=[a*(3-a)+2*sum(3*edge(a,0,c,s)-a*c for c,s in T) for a in range(7)]
        for nt in range(2-b6):
            for nr in range(2 if not (b0 or b3) else 1):
                W=F+nt*v[6]+nr*v[3]
                M=max(v[a] for a in OTH)
                for k in range(29-len(T)-nt-nr):
                    high=W+k*(M-(k-1))
                    if high<6*limit:
                        if M<=2*k:break
                        continue
                    def tail(X,r,s):
                        if r==0:
                            jj=T+tuple((b,0) for b in X+(3,)*nr+(6,)*nt)
                            check(tuple(sorted(jj)))
                            return
                        for a in OTH:
                            if X and a<X[-1]: continue
                            up=s+v[a]+2*sum(3*edge(a,0,b,0)-a*b for b in X)
                            if up+(r-1)*(M-2*(len(X)+1)-(r-2))>=6*limit:
                                tail(X+(a,),r-1,up)
                    tail((),k,W)
        for p in range(1,min((left-1)//step,T[-1][1] if T else 9)+1):
            for a in range(7):
                if T and p==T[-1][1] and a>T[-1][0]:continue
                if a==6 and b6:continue
                if a==0 and (b0 or b3 or p<4):continue
                if a==3 and (b0 or b3==2):continue
                new=F+a*(3-a)+2*sum(3*edge(a,p,c,s)-a*c for c,s in T)
                head(T+((a,p),),left-p*step,new)
    head((),A,0)
    print(cap,limit,count,len(results),sum(map(len,results.values())))
    return results

def gains(b,Q):
    return [(i,j,3*Q[i*(i-1)//2+j]) for i in range(len(b)) for j in range(i) if
        3*Q[i*(i-1)//2+j]>b[i]*b[j]]

def lower(b,Q):
    edges=gains(b,Q)
    w=[0.]*len(edges)
    r=[0.]*len(b)
    for _ in range(100):
        for k,(i,j,q) in enumerate(edges):
            a=r[i]-w[k];c=r[j]-w[k]
            u=max(0.,min((sqrt((a-c)**2+4*q)-a-c)/2,
                  q/b[i]-c if b[i] else q*100,q/b[j]-a if b[j] else q*100))
            w[k]=u
            r[i]=a+u
            r[j]=c+u
    # Integer lower certificate
    D=10**8
    r=[0]*len(b)
    w=[max(0,int(x*D)) for x in w]
    for W,(i,j,q) in zip(w,edges):
        r[i]+=W
        r[j]+=W
    s=[max(x,y*D,1) for x,y in zip(r,b)]
    L=sum((a-x)*y*D//a for a,x,y in zip(s,r,b))
    L+=sum(isqrt(4*W*W*q*D*D//(s[i]*s[j])) for W,(i,j,q) in zip(w,edges))
    return L-sum(b)*D

def eligible():
    out=set()
    for c,h in [(5001,0),(9500,1)]:
        for b,z in sorted(enumerate_tails(c,h).items()):
            for d,Q in sorted(z):
                L=lower(b,Q)
                cap=(9000 if d==1 and sum(b)%3==0 else c)
                if L>=cap*10000: continue
                out.add((b,d,Q))
    return out

def catalogue():
    kept=set()
    rejected=set()
    def add(d,word,pairs='',drop=(),reject=False):
        b=tuple(map(int,word))
        n=len(b)
        assert tuple(sorted(b))==b
        Q=tuple(b[i]*b[j]//3+int(word[j]+word[i] in pairs.split()
                    and (j+1,i+1) not in drop)
                for i in range(n) for j in range(i))
        assert sum(Q)==H(sum(b))+d,(word,pairs,d)
        (rejected if reject else kept).add((b,d,Q))
    for w in ('','1','2','11','12','22','111','222'):
        add(0,w)
    add(0,'24','24')
    add(0,'224','24')
    add(0,'122222','12')
    for r in range(1,5):
        add(1,'1'+'2'*r,'12')
        add(1,'2'*r+'34','24 34')
    for w in ('112','1125'):
        add(1,w,'12 15 25')
    for w in ('133','1133','233','2233'):
        add(1,w,'33')
    for w in ('22','224','2244','225'):
        add(1,w,'22 24 25')
    add(1,'222','22',((1,2),(1,3)))
    for r in range(1,4):
        add(1,'12'+'4'*r,'12 14 24')
    add(1,'1224','12 24')
    add(1,'1224','12 14 24',((2,4),))
    for w in ('2244','22244','2444'):
        add(1,w,'24 44')
    add(2,'1224','12 14 24')
    for w in ('112','1122'):
        add(0,w,'12',((1,3),(1,4)),True)
    for r in range(2,5):
        add(0,'1'+'2'*r,'12',((1,2),),True)
    for w in ('14','114','144','124','1224'):
        add(0,w,'12 14',((1,3),) if w=='114' else (),True)
    for w in ('2224','22224','2244'):
        add(0,w,'24',reject=True)
    add(1,'1224','12 14 24',((1,2),),True)
    add(1,'144','14 44',reject=True)
    assert len(kept)==39 and len(rejected)==15
    return kept,rejected

if __name__=='__main__':
    kept,rejected=catalogue()
    raw=eligible()
    assert raw==kept|rejected,(raw-(kept|rejected),(kept|rejected)-raw)
    print('Survivors',len(raw),'shift exclusions',len(rejected),'final',len(kept))
    print('By (bonus,residue)',Counter((d,sum(b)%3) for b,d,Q in kept))
