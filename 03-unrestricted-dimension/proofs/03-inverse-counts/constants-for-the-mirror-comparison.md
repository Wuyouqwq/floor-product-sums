# Interval verification of leading constants and signs for mirror columns

This computation accompanies [Comparing two mirror columns of counts on the same lattice](comparing-mirror-sequences.md). The main text compares the columns with numerator residues $j$ and $d-j$ at the same deficit $h$. Here we use integers and rational intervals to verify the leading coefficients, signs and upper bounds for the other phases. The program uses only the Python standard library.

| Main text | Program entry points | Checks |
|---|---|---|
| Sections 3 and 4, $d=3$ | `arcs`, `check3` | Table truncated at 256 terms, tail bound, leading exponent, both sign components and the real parts for all three phases |
| Section 6, $d=5,7$ | `prime` | Size of the support modulo 3 and all phases, common roots in the leading terms, bound on the second largest value, noncancellation of terms with equal exponents, real and imaginary parts of the oscillatory exponent |
| Section 7, $d=6$ | `arcs`, `check6(1)`, `check6(2)` | All candidate phases at the cube roots of unity, the finite sum in (15) and both sets of signs |
| Angular estimates common to all denominators | `envelope`, `arcs` | Prime-power bounds for large denominators and 43 combinations of lattice and angular denominators, including the major arcs and bounds for each small denominator |

For example, when $d=3$ the program verifies that the signs of $\Re(\omega^{-h}L)$ on the three residue classes are positive, positive and negative. To conclude that this three-step cycle holds eventually, the main text must also prove that the remaining arcs and the local expansion errors tend to zero relative to the leading term. This verification gives no starting index for the cycle. The positions of equality in $0\le h\le1000$ listed separately in the main text come from the [finite computation of lattice coefficients](../../02-counts-and-inverse-questions/recurring-counts.md). That short table alone cannot exclude equality at larger indices either.

## Error control

**Integer intervals.** Set $S=10^{18}$. An object $C(x,y,e)$ has center $(x+\mathrm i y)/S$ with errors at most $e/S$ in each of the real and imaginary parts. For multiplication first expand the errors in the real and imaginary parts. When rounding down, allow two extra integer units to cover rounding of both the center and the error radius. For rational powers of positive real numbers take integer roots at both endpoints. Determine angles using Machin's formula $\pi=16\arctan(1/5)-4\arctan(1/239)$ with 24 terms of each alternating series. For roots of unity first reduce the angle to $[-\pi,\pi]$, then use a Taylor polynomial of degree 48 for the exponential. On the imaginary axis its remainder is at most $4^{49}/49!$.

**Periodic sums.** For the direct check of the truncation table for denominator parameter three use only the first 256 terms, with tail at most $1/8$. For the other tables accelerate the calculation by the trapezoidal rule with a rigorous remainder. Let $h=3$ or $1$, set $f(x)=x^{-h/2}$ and let $T$ be the period. In each residue class $b=1,\ldots,T$, after summing the first $N$ terms at $b+nT$, set $x=b+NT$. For the tail starting there use
```math
f(x)\left(\frac{2(h-2)x}{T}+\frac12\right)+E,\qquad
0\le E\le\frac{hT}{16x}f(x).
```
This follows by dividing each trapezoidal error by $T$ and using $f''\ge0$ and the total bound $`(T/8)\int_x^\infty f''(u)\,du`$. When $h=1$ first take equal numbers of terms in the residue classes, then send the upper endpoint to infinity. The common divergent term at the upper endpoints of the integrals cancels because the phases of a nontrivial root of unity sum to zero over a period. The differences between the upper endpoint contributions are $O(x_{\mathrm{end}}^{-1/2})$. The code disallows the trivial root of unity when $h=1$.

**Modulus bounds at the other angles.** Project the complex values onto 64 equally spaced directions. For each direction first take separate upper bounds over the allowed shifts for each residue. Sum them and divide by a lower bound for $\cos(\pi/64)$ to obtain a uniform modulus bound. Values at reflected angles follow by conjugation. Check the cube roots of unity separately using the support conditions in the main text. To compute $\rho$ at the center, use the triple angle identity and integer bisection. Since $\rho$ is the supremum of a family of linear functionals with norm at most 1, there is no need to amplify the error in the complex input.

## Running the verification

Open PowerShell in the directory containing this Markdown file and paste the following two lines to run the computation directly from the article without saving a separate script.

~~~powershell
$code = (Get-Content -LiteralPath '.\constants-for-the-mirror-comparison.md' -Raw -Encoding utf8) -split '(?m)^~~~(?:python)?\s*$'
$code[-2] | python -B -X utf8 -
~~~

The expected final line is “All finite checks passed”. The program refuses to run with assertions disabled. If a check fails, keep the last successful check and the end of the exception message.

~~~python
from functools import cache
from itertools import product
from math import gcd, isqrt, factorial
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Run Python without the -O option")
S = 10**18
def box(a,b):
    m = (a+b)//2
    return C(m,0,b-m)

class C:
    # Center (x+i*y)/S, with errors at most e/S in each of the real and imaginary parts.
    __slots__ = ('x','y','e')
    def __init__(self,x=0,y=0,e=0):
        self.x,self.y,self.e = x,y,e
    def __add__(z,w):
        return C(z.x+w.x,z.y+w.y,z.e+w.e)
    def __neg__(z):
        return C(-z.x,-z.y,z.e)
    def __sub__(z,w):
        return z+(-w)
    def scale(z,p,q=1):
        assert q>0
        return C(z.x*p//q,z.y*p//q,z.e*abs(p)//q+2)
    def __mul__(z,w):
        x,y,e = z.x,z.y,z.e
        a,b,f = w.x,w.y,w.e
        return C((x*a-y*b)//S,(x*b+y*a)//S,
                 ((abs(x)+abs(y))*f+(abs(a)+abs(b))*e+2*e*f)//S+2)
    def lo(z):
        return z.x-z.e
    def hi(z):
        return z.x+z.e
    def mag(z):
        r = isqrt(z.x*z.x+z.y*z.y)
        return C(r,0,2*z.e+1)

def power(z,a,b):
    # Positive real raised to a/b. Use integer roots at both endpoints.
    def root(x):
        assert x>0
        n = S**(b-a)*x**max(0,a)//x**max(0,-a)
        if b==1: return n
        if b==2: return isqrt(n)
        l,h = 0,1<<((n.bit_length()+b-1)//b)
        while h-l>1:
            m = (l+h)//2
            if m**b<=n: l=m
            else: h=m
        return l
    assert z.y==0 and a<=b
    l,h = sorted((root(z.lo()),root(z.hi())))
    return box(l,h+1)

def atan(q):
    return sum(F((-1)**i,q**(2*i+1)*(2*i+1)) for i in range(24))
p = S*(16*atan(5)-4*atan(239))
assert 20*S<49*5**49 and S*4**49<factorial(49)
pi = C(p.numerator//p.denominator,0,2)
one = C(S)
@cache
def U(a,b):
    z = C(0,pi.x,pi.e).scale((2*a+b)%(2*b)-b,b)
    w = one
    for j in range(48,0,-1):
        w = one+(z*w).scale(1,j)
    return C(w.x,w.y,w.e+1)

def total(xs):
    return sum(xs,C())
def grid(T,h=3,cut=False,N=512):
    w = []
    # Trapezoidal tail correction for periodic sums. At h=1 the phases cancel the common divergent constant.
    for b in range(1,T+1):
        x = b+N*T
        v = range(b,257 if cut else x,T)
        s = sum(isqrt(S*S//(n**h)) for n in v)
        u = box(s,s+len(v))
        if not cut:
            a = isqrt(S*S//(x**h))
            u = u+box(a,a+1).scale(4*(h-2)*x+T,2*T)
            u = u+box(0,h*T*(a+1)//(16*x)+1)
        w.append(u)
    es = [U(i,T) for i in range(T)]
    def at(j):
        x=y=e=0
        for i,v in enumerate(w,1):
            r = es[(i*j)%T]
            x += v.x*r.x
            y += v.x*r.y
            e += (abs(v.x)+v.e)*r.e+v.e*S
        return C(x//S,y//S,e//S+2)
    return [at(j) if h==3 or j else None for j in range(T)]

def g(d,r,b):
    return d*b*(b-1)//2+r*b

@cache
def H(d,r,p):
    T = 3*d
    z = one
    for b in range(3):
        m = (p+d*g(d,r,b))%T
        a = d*b+r-2*d
        y = U(m,2*T)
        z = z*power(C(2*y.y,0,2*y.e),a,T)*U(a*(2*m-T),4*T*T)
    return z

def inside(z,x,y=0,tol=2):
    r = tol*S//10**6-2*z.e
    assert r>0 and (z.x-x*S//10**6)**2+(z.y-y*S//10**6)**2 < r*r

def check3():
    zeta=grid(3,N=32768)[0]
    assert 10*zeta.lo()>26*S
    x=power(C(3*S),-1,2)
    b=one+(x-one)*x.scale(1,3)
    p=power(pi.scale(1,6),1,2)*zeta*b
    assert 1736561537*S<10**9*p.lo() and 10**9*p.hi()<1736561539*S
    inside(power(p.scale(1,2),2,3).scale(3),2730411,tol=1)
    L=C()
    for j,x,y in [(1,450019,325581),(-1,-410882,192294)]:
        v=C()
        for a,b,u,w in product(range(3),repeat=4):
            if (u-w-j)%3: continue
            m,n = j+3*a,-j+3*b
            c = (u*u+w*w+4*u*w-3*u-3*w+2)//6
            v = v+U(3*c-m*u-n*w,9)*H(3,1,m)*H(3,2,n)
        v = v.scale(j,9)
        inside(v,x,y)
        L = L+v
    signs(L,[39136,428926,-468062])
    print("Phase signs passed",3)

def signs(z,values):
    for j,x in enumerate(values):
        v = z*U(-j,3)
        inside(C(v.x,0,v.e),x,tol=10)
        assert v.lo()>0 if x>0 else v.hi()<0

def check6(j):
    L=C()
    for sig in [-1,1]:
        b = (-sig*j)%3
        ls = []
        for u in product(range(3),repeat=5):
            R = sum((r+1)*u[r] for r in range(5))
            if (R-sig*j)%3: continue
            c = sum(((r+1)*(s+1)//6)*u[r]*((r==s)-u[s])
                    for r,s in product(range(5),repeat=2))//2
            ls.append((u,c))
        assert len(ls)==81
        for l in product(range(3),repeat=5):
            if (l[2]+b)%3: continue
            z = total(U((c-sum(x*y for x,y in zip(l,u)))%3,3) for u,c in ls)
            for r in [1,2,4,5]:
                z = z*H(6,r,2*(b*r+3*l[r-1]))
            L = L+(U(3*(j if sig<0 else 0)-b*sig*j,9)*z).scale(sig,486)
    signs(L, [29524,-99782,70259] if j==1 else [-70259,-29524,99782])
    print("Phase signs passed",6,j)

def rho(z):
    # Use the triple angle identity and bisection at the center, then add the input error.
    x,y = z.x,z.y
    if x<=-abs(y):
        return C(0,0,2*z.e)
    a,b = (S//2,S) if x>=0 else (0,S//2)
    while b-a>1:
        m=(a+b)//2
        p=(4*m**3-3*m*S*S)*(x*x+y*y)-(x*x-y*y)*S**3
        if (p<=0)==(x>=0): a=m
        else: b=m
    q = lambda t: isqrt((x*x+y*y)*t**3//S**3)
    return box(q(a)-2*z.e,q(b)+2*z.e+1)

def prime(d):
    T=3*d
    J=grid(T,N=4096)
    L=grid(T,1)
    inv=power(J[0],-1,1)
    rgs=range(1,d)
    M=[[r*s%d for r in rgs] for s in rgs]
    I=pow(2*d,-1,3)
    space={tuple(-I*(r*(d-r)+r*r%d)%3 for r in rgs)}
    for row in M:
        space={tuple((x+c*y)%3 for x,y in zip(v,row))
               for v in space for c in range(3)}
    assert len(space)==(27 if d==5 else 81)
    if d==5:
        top={1:"1210",2:"1120",3:"0211",4:"0121"}
        X,Y,R,other=215752,-74335,219909,205
    else:
        top={2:"220201",5:"102022"}
        X,Y,R,other=210184,16629,210403,195
    cfg=None
    A={}
    D={}
    for t,v in product(rgs,space):
        q=[(3*t*r+d*v[r-1])%T for r in rgs]
        ph=lambda r,p:[(p+d*g(d,r,b))%T for b in range(3)]
        args=sorted(m for r,p in enumerate([0]+q) for m in ph(r,p))
        z=(total(J[m] for m in args)*inv).scale(1,T)
        s=rho(z)
        if ''.join(map(str,v))!=top.get(t):
            assert 1000*s.hi()<other*S
            continue
        inside(z,X,Y,3)
        inside(s,R,0,3)
        if cfg is None: cfg=args
        assert cfg==args
        p=power(pi.scale(1,2*d),1,2)*J[0].scale(d,2)
        a=power(p*s,2,3).scale(3)
        m=power(p*z.mag(),2,3).scale(3)
        b=power(m*m-a*a,1,2).scale(1 if Y>0 else -1)
        inside(a,2596080 if d==5 else 2819890,tol=5)
        inside(b,-583800 if d==5 else 148560,tol=5)
        f=one
        for r,p in enumerate(q,1):
            f=f*H(d,r,p)
        A[t]=f
        if d==5:
            B=power(pi.scale(1,2*d),1,2)
            v=[(B*total(L[m] for m in ph(r,p))).scale(1,3)
               for r,p in enumerate(q,1)]
            D[t]=total((x*y).scale(-h,2*d)
                       for row,x in zip(M,v) for h,y in zip(row,v))
    assert set(A)==set(top)
    table=[(484410,-1490860),(760520,-338600),(519460,-377410),(1543340,328050)]
    if d==7: table=[(1389340,-2037780),(1754740,-131500)]
    for t,(x,y) in zip(sorted(A),table):
        inside(A[t],x,y,20)
    if d==5:
        assert (A[1]-A[4]).mag().lo()>2*S and (A[2]-A[3]).mag().hi()<26*S//100
        assert D[1].lo()>S//5 and D[2].hi()<-S//10
        for j in (1,2):
            x,y=U(j,5),U(2*j,5)
            assert 5*(abs(x.y)-x.e)>3*(abs(y.y)+y.e)
    else:
        assert (A[2]-A[5]).mag().lo()>S
    print("Dominant phases and coefficients passed", d)

def arcs(d,k,bound):
    T = 2*k*d
    raw = d==3 and k!=3
    J=grid(T,cut=raw)
    if not raw:
        inv=power(J[0],-1,1)
        J=[x*inv for x in J]
    dirs=[U(m,64) for m in range(64)]
    # Projection bounds are in units of 1/S².
    def proj(z,v):
        x,y,r=z.x,z.y,z.e
        return (x*v.x-y*v.y+(abs(x)+abs(y)+2*r)*v.e
                +(abs(v.x)+abs(v.y))*r)
    limit=bound*d*S*U(1,64).lo()
    for a in range(1,k+1):
        if gcd(a,k)>1 or (k>1 and 2*a>k): continue
        ff=[[(2*d*a*g(d,r,x))%T for x in range(2*k)] for r in range(d)]
        def mean(r,n):
            return total(J[(n+u)%T] for u in ff[r]).scale(1,2*k)
        J0=mean(0,0)
        for t in range(1,d):
            if d==6 and t%3==0: continue
            lists=[]
            for r in range(1,d):
                h=r*r//d if d==6 else r*r%d
                h=((k-1)*h)%2
                n=2*t*r*(1 if d==6 or k%d==0 else k)+d*h
                lists.append([mean(r,n+2*d*c) for c in range(k)])
            if raw:
                for x,y in product(*lists):
                    assert 1000*(J0+x+y).mag().hi()<d*S*bound
                assert 10*(bound+125)<270*26
            elif k==3:
                for idx in product(range(k),repeat=d-1):
                    z=(J0+total(row[i] for row,i in zip(lists,idx))).scale(1,d)
                    if d==3 or (t+2*idx[2])%6==0:
                        inside(z,306220,0,2)
                        assert z.lo()>306*S//1000
                    else:
                        assert z.mag().hi()*1000<182*S
            else:
                for v in dirs:
                    m=proj(J0,v)+sum(max(proj(x,v) for x in row) for row in lists)
                    assert 1000*m<limit,(d,k,a,t)


def envelope():
    def G(p,e=1):
        a=power(C(p*S),-1,2)
        v=total(one.scale(1,p**i) for i in range(1,e+1))
        return power(C(p**e*S),-1,2)*(one+(one-a)*v)
    for p,e,b in [(3,1,659),(3,2,396),(3,4,140),(5,1,497),(5,2,250),
                  (7,1,412),(7,2,180),(13,1,293),(29,1,191)]:
        assert 1000*G(p,e).hi()<b*S
    for d in [5,7]:
        t=power(C(d*S),-1,2)
        assert 5*(one+(t-one)*t.scale(1,d)).hi()<d*S
        assert 5*((one+t.scale(d-1,d))*G(3)).hi()<d*S
        assert 5*(G(d)+one.scale(d-1,d**3)).hi()<d*S
    v=power(C(2*S),-1,2)
    for a,b in enumerate([677,468,328,230],1):
        z=power(C(2**(3*a)*S),-1,2)
        z=z+(one-v.scale(1,2))*power(C(2**(a+1)*S),-1,2).scale(2**a-1,2**(a-1))
        assert 1000*z.hi()<b*S

envelope()
check3()
check6(1)
check6(2)
for d in (5,7):
    prime(d)
B5={1:117,2:117,6:117,7:193,9:193,11:175,13:175}
B7={1:108,2:108,6:108,5:207,9:207,11:181,13:181,15:181}
for k in [17,19,21,23,25,27,33]:
    if k%5: B5[k]=159
    if k%7: B7[k]=151
for d,table in [(3,{1:470,2:340,3:0,5:570,7:490,11:460}),
                (5,B5),(7,B7),
                (6,{1:195,2:256,3:0,4:231,5:225,6:234,7:191,8:212,10:175,11:177})]:
    for k,b in table.items():
        arcs(d,k,b)
    print("Finite denominators passed",d,sorted(table))
print("All finite checks passed")
~~~
