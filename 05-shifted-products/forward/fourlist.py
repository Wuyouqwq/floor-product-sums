"""Candidate certificate for Part XXVIII C. Run with python -B fourlist.py."""
from itertools import combinations_with_replacement as multisets
from fractions import Fraction as Q


def candidates(j, e):
    # B is the largest label, o the odd count and r the even count.
    for B in range(1,12):
        for o in range(3,14,2):
            for r in range(min(17-o,2-j+int(e*(B+e)/2))+1):
                if not B%2 and not r:
                    continue
                n = max(0, r-2+j)
                f = e-2*n*(1-e)/(B+e-2*n)
                weight = [b*(4+2*e+2*f*(b%2)-b) for b in range(12)]
                need = o*(o-1)+3+8*j-e*e-f*f
                best = o*weight[3]+r*weight[2]+weight[B]-weight[2+B%2]
                if best < need:
                    continue
                # Integer weights with a common positive denominator.
                unit = f.denominator**2*10**6
                W = [int(w*unit) for w in weight]
                target = int(need*unit)
                assert all(w==Q(wi,unit) for w,wi in zip(weight,W)) and need==Q(target,unit)
                oo = o-B%2
                rr = r-(1-B%2)
                L = min(B,18-B)
                even = [(b,sum(W[x] for x in b)) for b in multisets(range(0,L+1,2),rr)]
                for a in multisets(range(1,L+1,2),oo):
                    rem = target-W[B]-sum(W[x] for x in a)
                    if rem>rr*W[2]:
                        continue
                    for b,val in even:
                        if val>=rem:
                            yield tuple(sorted(a+b))+(B,)


def check(b,j,num):
    # lo[i] <= D*e_i < hi[i]. Within a label class the errors increase.
    D=1000
    n=len(b)
    S=sum(b)
    need=(S*S-4*S+3)//8+j
    cap=num
    D4=4*D*D
    D16=4*D4
    count=0
    def visit(lo,hi):
        nonlocal count
        count+=1
        W=cap-sum(lo)
        if W<=0:
            return
        lower=[D*x+y for x,y in zip(b,lo)]
        upper=[]
        for i in range(n):
            u=min(hi[i],lo[i]+W)
            # All subsequent errors of the same label are at least e_i.
            h=i+1
            while h<n and b[h]==b[i]:
                u=min(u,1+(sum(lo[i:h+1])+W-1)//(h+1-i))
                h+=1
            upper.append(D*b[i]+u)
        deg=[0]*n
        split=[0]*n
        for i in range(n):
            x=lower[i]
            X=upper[i]
            for l in range(i):
                y=lower[l]
                Y=upper[l]
                # Strict product bound from the box and the residual budget.
                s=min(X+Y,x+y+W)
                v=max(2*x,2*(s-Y),min(s,2*X,2*(s-y)))
                q=(v*(2*s-v)-1)//D16
                deg[i]+=q
                deg[l]+=q
                if q>x*y//D4:
                    split[i]+=b[l]+1
                    split[l]+=b[i]+1
        if sum(deg)<2*need:
            return
        for i,x in enumerate(b):
            if x%2: continue
            if x in (0,4) and 4*deg[i]<=x*(S-x):
                return
            if 8*deg[i]<2*x*S-x*x-4*x-8*(2-j):
                return
        # An unresolved terminal box is kept, never ruled out by rounding.
        weight=[(u-l-1)*s for l,u,s in zip(lower,upper,split)]
        if not max(weight):
            return True
        i=weight.index(max(weight))
        mid=(lo[i]+upper[i]-D*b[i])//2
        a=lo.copy()
        for l in range(i,n):
            if b[l]!=b[i]: break
            a[l]=max(a[l],mid)
        r=visit(a,hi)
        if r: return r
        a=hi.copy()
        for l in range(i,-1,-1):
            if b[l]!=b[i]: break
            a[l]=min(a[l],mid)
        return visit(lo,a)
    return visit([0]*n,[cap]*n),count


def verify():
    expected = (
        '111 113 133 333 1233 13333 1333333 335 33335',
        '113 133 2333 22333 11333 13333 233333 1133333 23333333 '
        '113333333 13335 33355 1333335 3333355',
        '2333 11333 233333 1133333',
    )
    totals = []
    for j,num in enumerate((334,667,829)):
        e=Q(num,1000)
        a=list(candidates(j,e))
        total=0
        hits=[]
        for b in a:
            h,count=check(b,j,num)
            total+=count
            if h:
                hits.append(b)
        assert sorted(hits)==sorted(tuple(map(int,s)) for s in expected[j].split())
        totals.append((len(a),total,len(hits)))
    assert totals==[(343,420,9),(1652,7486,14),(2375,23651,4)]
    return totals


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    for j,t in enumerate(verify()):
        print('Gain',j,'   label multisets, boxes, survivors',t)
