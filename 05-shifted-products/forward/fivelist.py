"""Integer certificate for the ordinary root-five maximizing graphs."""
from itertools import combinations, product
from collections import Counter

B = 15
labels = (1, 2, 3, 4, 6, 7, 8)
N = 28

def C(n):
    return n*(n-1)//2

def H(s):
    m, r = divmod(s, 5)
    return 5*C(m)+m*r

def check_large_labels(K, budget):
    Q=21000
    E=Q*budget//1000
    c=lambda b:b*((5-b)*Q+2*E)*Q
    peak=0
    for i,j,h,v,l,x,m in product(*map(range,(2,3,5,3,6,4,2))):
        k,u=h+v,m+x
        if i*(j+k) or 3*(j==2)*Q//7+h*Q//7+x*Q//6>=E:
            continue
        R=4*C(v)+C(l)+C(m)+j*k+2*k*l+3*l*(j==2)+i*u
        R+=4*h*v*(h==4)+3*v*m*(h==3)
        A=E**2+i*c(1)+j*c(2)+k*c(3)+l*c(4)+u*c(6)
        A-=(2*R+2*x)*Q**2 + 6*h*Q**2//7
        peak=max(peak,A)
    assert peak < [20,35,40,40][K]*Q**2
    for M,mult in ((9,1),(8,2)):
        J=max(0,2*E**2*(M+1)*M-50*Q**2)
        assert (peak+mult*c(M))*M+J < 10*K*M*Q**2

def upper(a, u, b, v):
    return min(a*b//5 + 1, ((B*a+u+1)*(B*b+v+1)-1)//(5*B**2))

def f(a,u,b,v):
    return 2*(5*upper(a,u,b,v)-a*b)

def candidate_bins(K, budget):
    """Branch on positive error bins, then append a sorted light suffix."""
    w = [b*(5-b) for b in labels]
    def light(v, S, D, w, start, has8):
        m = len(v)
        r = S%5
        if (K or r) and D>=10*K+r*(5-r):
            yield v
        stop = len(labels)-has8
        if m==N or start>=stop:
            return
        W=max(w[start:stop])
        n=min(N-m,max(0,(W+1)//2))
        if D+n*(W+1-n)<10*K:
            return
        for i in range(start,stop):
            b=labels[i]
            yield from light(v+((b,0),),S+b,D+w[i],
               [w[j]-2*(b*a%5) for j,a in enumerate(labels)],i,has8 or b==8)
    def high(v, S, D, w, start, left, has8):
        yield from light(v,S,D,w,0,has8)
        for m in range(start,left*len(labels)):
            u,i=divmod(m,len(labels))
            u+=1
            b=labels[i]
            if has8 and b==8:
                continue
            d=b*(5-b)+sum(f(a,t,b,u) for a,t in v)
            yield from high(v+((b,u),),S+b,D+d,
                [w[j]+f(a,0,b,u) for j,a in enumerate(labels)],m,left-u,has8 or b==8)
    yield from high((),0,0,w,0,budget*B//1000,False)

def graph_cases(K,budget):
    """Vertex order within each label is decreasing in the actual error."""
    cases=set()
    for v in candidate_bins(K,budget):
        v=sorted(v,key=lambda x:(x[0],-x[1]))
        L=tuple(a for a,u in v)
        tot=H(sum(L))+K
        low=set()
        opt=[]
        for i,j in combinations(range(len(v)),2):
            a,u=v[i]
            b,t=v[j]
            q=a*b//5
            tot-=q
            if (B*a+u)*(B*b+t)>5*B**2*(q+1):
                low.add((i,j))
            elif upper(a,u,b,t)>q:
                opt.append((i,j))
        if tot<len(low) or tot>len(low)+len(opt):
            continue
        for add in combinations(opt,tot-len(low)):
            edges=low.union(add)
            if all((i==0 or L[i-1]!=L[i] or (i-1,j) in edges)
                   and (j-1==i or L[j-1]!=L[j] or (i,j-1) in edges)
                   for i,j in edges):
                cases.add((L,tuple(sorted(edges))))
    return sorted(cases)

def box(L,T,cap):
    """An empty box proves rejection. A surviving box needs the price test."""
    Q=10**5
    edge=[(i,j,5*(L[i]*L[j]//5+1)*Q**2) for i,j in T]
    budget=Q*sum(L)+cap
    base=[b*Q for b in L]
    involved={i for i,j in T}|{j for i,j in T}
    def solve(lo,hi):
        while True:
            cur=sum(lo)
            slack=budget-cur
            if slack<0:
                return
            for i in involved:
                hi[i]=min(hi[i],lo[i]+slack)
            for i,j,m in edge:
                lo[i]=max(lo[i],m//(hi[j]+1))
                lo[j]=max(lo[j],m//(hi[i]+1))
                if hi[i]<lo[i] or hi[j]<lo[j]:
                    return
            if cur==sum(lo):
                break
        if all(lo[i]*lo[j]>=m for i,j,m in edge):
            return lo
        diff,i=max((hi[i]-lo[i],i) for i in involved)
        if not diff:
            return lo
        mid=(hi[i]+lo[i])//2
        h=hi[:]
        h[i]=mid
        v=solve(lo[:],h)
        if v:
            return v
        lo[i]=mid+1
        return solve(lo,hi)
    return solve(base,[b+cap for b in base])

def cases(K,budget):
    for L,T in graph_cases(K,budget):
        r=sum(L)%5
        cap=[25001,48685 if r in (1,4) else 50001,64912 if r in (2,4) else 66229,66229][K]
        if box(L,T,cap):
            yield L,T

def catalogue():
    keep=[set() for _ in range(4)]
    reject=[set() for _ in range(4)]
    def add(target,K,word,mode='none'):
        L=tuple(sorted(map(int,word)))
        edge=[]
        for i,j in combinations(range(len(L)),2):
            a,b=L[i],L[j]
            hit={'none':False,
                 '14':(a,b)==(1,4),
                 '14a':i==0 and b==4,
                 '46':(a,b)==(4,6),
                 '146':(a,b) in ((1,4),(4,6)),
                 '22':a==b==2,
                 '24':i==0 and b==4,
                 '2star':i==0 and b in (2,4,6),
                 '33':a==b==3,
                 '3star':a==b==3 and i==L.index(3),
                 '338':a==3 and b in (3,8)}[mode.replace('-','')]
            if hit:
                edge.append((i,j))
        if '-' in mode:
            edge.pop()
        J=sum(a*b//5 for a,b in combinations(L,2))+len(edge)-H(sum(L))
        assert J==K,(L,edge,J,K)
        target[K].add((L,tuple(edge)))
    for word in '1 123 24 33 344 4444 11 2 223 34 444 111 12 233 3 44 1111 112 13 22 234 4'.split():
        add(keep,0,word)
    add(keep,0,'1'+'4'*7,'14')
    add(keep,1,'23')
    for m in range(1,7):
        add(keep,1,'1'+'4'*m,'14')
    for tail in ('','1','3','33'):
        add(keep,1,'22'+tail,'22')
    for tail in ('','2','22','4'):
        add(keep,1,'33'+tail,'33')
    for tail in ('','2'):
        add(keep,1,'333'+tail,'3star')
    for tail in ('1','22','24','4'):
        add(keep,1,'333'+tail,'33')
    for m in range(2,8):
        add(keep,2,'11'+'4'*m,'14')
        add(keep,2,'2'+'4'*m,'24')
    for word in ('333','2333','223333','33334'):
        add(keep,2,word,'33')
    add(keep,2,'33338','338')
    for word in ('3333','23333'):
        add(keep,3,word,'33')
        add(reject,2,word,'33-')
    for j in range(1,4):
        for m in range(1,j+1):
            add(reject,0,'1'+str(j)+'4'*m,'14a')
    for m in range(2,6):
        add(reject,0,'1'+'4'*m,'14-')
        add(reject,0,'6'+'4'*m,'46')
    for m in (2,4,5,7):
        add(reject,1,'11'+'4'*m,'14-')
        add(reject,1,'2'+'4'*m,'24-')
        add(reject,1,'16'+'4'*m,'146')
    for word in ('2224','22344','224','2244','224444','226',
                 '2344','23444','2344444'):
        add(reject,1,word,'2star')
    return keep,reject

if __name__=='__main__':
    keep,reject=catalogue()
    for K,budget in enumerate((251,501,663,663)):
        check_large_labels(K,budget)
        g=set(cases(K,budget))
        assert not keep[K]&reject[K]
        assert g==keep[K]|reject[K],g^(keep[K]|reject[K])
        counts=Counter(sum(L)%5 for L,T in keep[K])
        print('gain',K,'boxes surviving',len(g),'retained',len(keep[K]),
              'by residue',[counts[r] for r in range(5)])
