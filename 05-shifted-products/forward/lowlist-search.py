"""Integer certificate for the ordinary column d=2. Run lowlist-graphs.py."""
from itertools import product

# g=2 means >=2.  Bounds on 1000 E by gain and parity.
R = ((752,812), (974,915), (1000,1000))

def labelsets(g):
    for n5,n6,n7,n8 in product(range(8),range(4),range(2),range(2)):
        loss = 5*n5+12*n6+21*n7+32*n8
        if loss>=39: continue
        high = (5,)*n5+(6,)*n6+(7,)*n7+(8,)*n8
        M = high[-1] if high else 4
        for x,y,z in product(range(8),range(M//2+1),range(11)):
            p = (x+z+n5+n7)%2
            r = R[g][p]
            a = 4*y+2-p-loss
            if a+x*(4-x)+3*z-z*(z-1)+6*max(0,z-2)+4*(r>=829)<=4*g: continue
            if a+(x+z)*(4-x-z)+2*max(0,x+3*z-2)<=4*g: continue
            for n4 in range(5):
                b = (1,)*x+(2,)*y+(3,)*z+(4,)*n4+high
                for n0 in range(1+(b[-1]//2 if b else 0)):
                    yield (0,)*n0+b, r

def pairs(b):
    # Pairs in order 12, 13, 23, 14, ... . No loss depends on a real approximation.
    return [(i,j,(x*y+y-(x!=y))//2)
            for j,y in enumerate(b) for i,x in enumerate(b[:j])]

def demand(x):
    return 1 if x in (0,2) else x*(x-2)//4

def possible(b,g,r,q=None):
    """Necessary grid conditions, first on labels and then on a fixed graph."""
    n=len(b)
    D=128 if q is None else 4096
    S=(r*D-1)//1000
    target=(sum(b)-1)**2//4+g
    edges=pairs(b)
    required=[(i,demand(x)) for i,x in enumerate(b) if x%2==0]
    if q is not None:
        tight=[(i,j,2*w*D*D) for (i,j,_),w in zip(edges,q) if 2*w>b[i]*b[j]]

    def visit(l,u):
        while True:
            old=l[:]
            for i in range(1,n):
                if b[i]==b[i-1]: l[i]=max(l[i],l[i-1])
            spare=S-sum(l)
            if spare<0: return False
            size=0
            for i in reversed(range(n)):
                j=i+1
                while j<n and b[j]==b[i]: j+=1
                u[i]=min(u[i],(spare+sum(l[i:j]))//(j-i),u[i+1] if j>i+1 else S)
                if u[i]<l[i]: return False
                if u[i]-l[i]>size: size=u[i]-l[i]; split=i
            if q is None: break
            for i,j,t in tight:
                l[i]=max(l[i],t//(D*b[j]+u[j]+1)-D*b[i])
                l[j]=max(l[j],t//(D*b[i]+u[i]+1)-D*b[j])
            if l==old: break
        if q is None:
            score=0
            row=[0]*n
            for i,j,h in edges:
                z=min(((D*b[i]+u[i]+1)*(D*b[j]+u[j]+1)-1)//(2*D*D),h)
                score+=z
                row[i]+=z-b[i]*b[j]//2
                row[j]+=z-b[i]*b[j]//2
            if score<target or any(row[i]<v for i,v in required): return False
        if not size: return True
        i=split
        h=(l[i]+u[i])//2
        return (visit(l[:],u[:i]+[h]+u[i+1:]) or
                visit(l[:i]+[h+1]+l[i+1:],u[:]))
    return visit([0]*n,[S]*n)

def graphs(b,g):
    n=len(b)
    edges=pairs(b)
    lows=[b[i]*b[j]//2-(b[i]==1 and b[j]>=4 and b[j]%2==0) for i,j,_ in edges]
    q=[[0]*n for _ in b]
    def visit(idx,t,hi,lo):
        if t>hi or (g<2 and t<lo): return
        if idx==len(edges):
            if all(x%2 or sum(q[i])-x*(sum(b)-x)//2>=demand(x) for i,x in enumerate(b)):
                yield tuple(q[i][j] for i,j,_ in edges)
            return
        i,j,h=edges[idx]
        hi-=h
        lo-=lows[idx]
        left=q[i-1][j] if i else 0
        below=(q[i][j-1] if j>i+1 else q[i][j-2] if j>=2 else 0)
        lower=max(lows[idx],left,below,t-hi)
        upper=min(h,t-lo) if g<2 else h
        for w in range(lower,upper+1):
            q[i][j]=q[j][i]=w
            yield from visit(idx+1,t-w,hi,lo)
    yield from visit(0,(sum(b)-1)**2//4+g,sum(h for i,j,h in edges),sum(lows))

def enumerate_graphs():
    for g in range(3):
        counts=[0]*4
        for b,r in labelsets(g):
            counts[0]+=1
            if not possible(b,g,r): continue
            counts[1]+=1
            for q in graphs(b,g):
                counts[2]+=1
                if possible(b,g,r,q):
                    counts[3]+=1
                    yield sum(q)-(sum(b)-1)**2//4,b,q
        print('bucket',g,counts,flush=True)

if __name__=='__main__':
    for g,b,q in enumerate_graphs():
        print(g,''.join(map(str,b)) or '-', ''.join(map(str,q)) or '-',flush=True)
