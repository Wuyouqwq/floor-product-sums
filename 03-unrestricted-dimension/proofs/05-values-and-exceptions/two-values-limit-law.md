# Limiting distribution of the minimum number of exceptions with at most two distinct positive values

Among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, consider only those with at most two distinct positive values. Denote the minimum number of exceptions by $R_2(M)$, setting it to $+\infty$ if no such optimizer exists. With just one positive value there are 0 exceptions. With exactly two distinct positive values of multiplicities $u,v$ there are $\min(u,v)$ exceptions.

Choose $M$ uniformly from $1,\ldots,X$ and first let $X\to\infty$. Let $Y=R_2/g$ denote the limiting random variable for this ratio, and set $P=\Pr(Y<\infty)$ and $G(y)=\Pr(Y\le y\mid Y<\infty)$. Then

```math
\boxed{0.57190972 \lt P<0.57191185,\qquad
0.05293<\operatorname{med}(Y\mid Y<\infty)<0.05296.}
```

About **57.19%** of targets admit an exact optimizer with at most two distinct positive values. Of these, about half satisfy $`R_2(M)/g(M)\le 5.3\%`$. The table gives outward-rounded bounds on the conditional proportion $G(y)$. For the proportion among all targets use $P G(y)$.

| Upper limit on $R_2(M)/g(M)$ | Lower bound on $G$ | Upper bound on $G$ |
|---:|---:|---:|
| 0.05 | 0.489131 | 0.489211 |
| 0.05293 | 0.499903 | 0.499980 |
| 0.05296 | 0.500012 | 0.500088 |
| 0.10 | 0.637777 | 0.637824 |
| 0.20 | 0.823723 | 0.823746 |
| 0.25 | 0.896614 | 0.896631 |
| 0.30 | 0.959482 | 0.959494 |

The finite part is absolutely continuous on $[0,1/3]$ and assigns positive probability to every nonempty open subinterval. The remaining mass $1-P$ is concentrated at infinity. Taking the limiting distribution first and then letting $y\downarrow0$, we obtain, for any $0<\epsilon<1/4$,

```math
\boxed{\Pr(0 \lt Y\le y)=C\sqrt y+O_\epsilon(y^{3/4-\epsilon}),\quad
C\approx2.950193985642,\quad
5.15847 \lt C/P<5.15850.}
```

Hence the lower quantiles of the conditional distribution satisfy $G^{-1}(u)\sim(Pu/C)^2$. Here we first let $X\to\infty$ and then $u\downarrow0$. For a common cap on the number of exceptions across all targets, including a fixed integer cap, see [Coverage with at most two distinct positive values](two-values-coverage.md). The opening of that article also gives an integral converting $G$ into the proportion covered under a common cap.

## 1. Continuous position and divisibility conditions

We use the notation of [The error distribution for the minimum sum](../../../01-bounds/error-distribution.md) and [The minimum number of distinct positive values in an exact optimizer](../../04-structure/minimum-number-of-distinct-values.md). Write

```math
D=\{1,2,3,5,6,7\},\quad a_d=(\sqrt d-1)/2,\quad c=\sqrt2-1/2,\quad
r_d=(c-a_d)/\sqrt d .
```

Apart from $O(\sqrt X)$ targets, the minimum sum is $g=p/\sqrt d$, with $p=dn+j$ and $0\le j<d$. Put $h=d\binom n2+nj-M$ and $x=h/p$. The limiting proportion on lattice $d$ with $x$ in the infinitesimal interval $dx$ is

```math
\rho_d(x)\,dx
=d\prod_{\substack{e\in D\\ e\ne d}}
[1-\sqrt e(a_d+\sqrt d\,x-a_e)]_0^1\,dx,\qquad 0\le x\le r_d.
\tag{1}
```

The brackets denote truncation to $[0,1]$. This follows from the density of the error in the minimum sum by the change of variables $`g-(1+\sqrt{1+8M})/2=a_d+\sqrt d\,x+O(1/p)`$. In particular, $r_1=c$ and $r_2=1/2$, and the other endpoints are all less than $1/2$. The finitely many boundary cases have no effect on the limit.

For any fixed modulus $A$, we may also treat the two coordinates of $(p,h)\bmod A$ in (1) as independent and uniform, independently of $x$. To see this, first fix $M\bmod A$ and divide all six real numbers $z_e=e/2+\sqrt{e(2M+1/4)}$ that are rounded up in the error distribution proof by $2dA$. Along each arithmetic progression the same exponential sum and integral estimates still give joint equidistribution of the fractional parts. Thus after rounding up, $p\bmod 2dA$ is independent of all the rounding errors and its law is independent of the chosen residue of $M$. Since $d\binom n2+nj\bmod A$ is determined by $p\bmod 2dA$, subtracting the independent $M$ gives the claim.

Let
```math
T_b=\binom b2,\qquad S_b=b(b-2).
```

- **Integer minimum sum $k=p$.** An optimizer with values $1,b$ has multiplicities $k-bv,v$, where $v=h/T_b$. We need $T_b\mid h$ and, for $b=2$, also $x\le1/2$. For an optimizer with values $2,b$ take $b\ge3$ and require $L=2h-k>0$ and $S_b\mid L$. The multiplicities are $(k-bv)/2,v$, where $v=L/S_b$. Since $bv\equiv S_bv=L\equiv k\pmod2$, these multiplicities are integers as well. Modulo any fixed integer, $(k,h)\mapsto(h,L)$ is a bijection, so the two families of divisibility events are independent of each other.
- **Noninteger minimum sum.** For optimizers with exactly two distinct positive values to account for a positive proportion of targets, we need $j=0,d\mid h$, giving a probability factor of $1/d^2$. Then $p=dn$, the two values are $\sqrt d,b\sqrt d$, and their multiplicities are $n-bv,v$ with $v=(h/d)/T_b$. Conditional on these two requirements, $h/d$ remains uniform modulo any fixed integer.

The omitted cases involve only $O(X^{7/8})$ targets in all, including targets admitting both an omitted optimizer and one of the optimizers above. By the [pointwise criterion for the minimum number of distinct positive values](../../04-structure/minimum-number-of-distinct-values.md), optimizers on integer plateaus with exactly two distinct positive values and a nonintegral half-integer entry satisfy $2h-k=v(v-2)+2va(a-1)$. On other lattices, if the second numerator $b$ is not a multiple of $d$, then
```math
vb(b-d)+v(v-1)(b^2\bmod d)=2dh-j(d-j).
```
In the latter equation $b^2\bmod d\ge1$ because $d$ is squarefree. Choose $H\asymp\sqrt X$ so that $|h|\le H$. In both equations $v=O(\sqrt H)$, and the corresponding $a$ or $b$ is $O(1+\sqrt{H/v})$. This gives $O(H^{3/4})$ choices per plateau. Multiplying by $O(\sqrt X)$ plateaus proves the bound. Positive offsets, exceptional cases off the lattice, $h=0$ and $2h=k$ account for only $O(\sqrt X)$ targets.

The divisibility tests for $b\le B$ require only a fixed modulus. As $B\to\infty$, the sums of reciprocals over the omitted tails of the two families are $2/B$ and $(1/(B-1)+1/B)/2$, respectively. Counting positive multiples on each plateau gives total error $O(X/B)$. Thus the independence for fixed moduli extends to all the divisibility conditions.

## 2. The full distribution at any threshold

For $m\ge3$ let $U_m$ be the natural density of positive integers divisible by none of the $T_b$ with $b\ge m$, and define $V_m$ analogously for $S_b$. Within a family the divisibility events may be dependent, so we must count their union. Between families, independence allows us to multiply probabilities.

Divide the smaller multiplicity by $g$. For the triangular numbers this gives
```math
\frac1{\sqrt d}\min\left(\frac{x}{T_b},1-\frac{2x}{b-1}\right).
```
The second family occurs only for $d=1,x>1/2$ and gives
```math
\min\left(\frac{2x-1}{S_b},\frac12\left(1-\frac{2x-1}{b-2}\right)\right).
```
For $b\ge4$ the first term is the smaller in both expressions. For $b=3$ the second term in each minimum is $1-x$ and becomes the smaller as $x$ passes $3/4$ and $4/5$, respectively. For $b=2$ the expression is $\min(x,1-2x)/\sqrt d$, with the two terms exchanging order at $x=1/3$.

Given $y>0$, put $`z=\sqrt d\,y`$. Let $A_d(x,y)$ be the probability that $R_2(M)>yg$ on this plateau, conditional on the necessary residue conditions above. Compute it in three steps.

1. If $x\le1/2$ and $\min(x,1-2x)\le z$, set $A_d=0$.
2. Otherwise take the least $m\ge3$ such that $T_m z\ge x$ or $1-x\le z$. If $x\le1/2$, set $A_d=U_m$.
3. If $x>1/2$, also take the least $n\ge3$ such that $S_n z\ge2x-1$ or $1-x\le z$ and set $A_1=U_m V_n$.

This gives
```math
\begin{aligned}
F(y)=\Pr(Y\le y)&=\sum_{d\in D}\frac1{d^2}\int_0^{r_d}\rho_d(x)(1-A_d(x,y))\,dx,\\[0pt]
P&=\sum_{d\in D}\frac1{d^2}\int_0^{r_d}\rho_d(x)\,dx-U_3V_3\int_{1/2}^c\rho_1(x)\,dx,\\[0pt]
G(y)&=F(y)/P .
\end{aligned}
\tag{2}
```

Both sums of reciprocals of the moduli converge, so almost surely only finitely many divisibility tests succeed. Conditional on the set of successes, the finite value is a piecewise linear function of the continuous variable $x$ with nonzero slope on each piece. Thus its law has no atoms and is absolutely continuous. If $d=1$, $0<x<1/3$ and none of the triangular numbers with $b\ge3$ divides the sampled integer, then $Y=x$. This case has conditional weight $U_3>0$, since $\sum_{b\ge3}1/T_b=1$ and the multiples of $T_4$ are already covered by $T_3$. Hence the conditional median is unique, and the conditional medians in finite samples converge to it.

For $b\ge3$ the ratios in the two families are bounded above by $1/4$ and $1/5$, respectively. For $d>1$ the ratio with $b=2$ is at most $1/(3\sqrt2)$ as well. Thus we have an exact formula for the upper tail,
```math
\boxed{\Pr(y \lt Y<\infty)=U_3\int_y^{(1-y)/2}\rho_1(x)\,dx,\qquad 1/4\le y\le1/3.}
```

## 3. Overlap of divisibility events at large indices

We prove the same error bound for both families,
```math
1-U_m=\frac2{m-1}+O_\epsilon(m^{-3/2+\epsilon}),\quad
1-V_m=\frac12\left(\frac1{m-2}+\frac1{m-1}\right)+O_\epsilon(m^{-3/2+\epsilon}).
\tag{3}
```

Fix $r=1,2$ and put $Q_b=b(b-r)$ and $q_b=Q_b/(3-r)$. The main term in (3) is $\sum_{b\ge m}1/q_b$. By two-term inclusion–exclusion, it suffices to bound the sum of the probabilities of pairwise intersections. For each pair $b<b'$ this probability is
```math
\frac{(3-r)\gcd(Q_b,Q_{b'})}{Q_b Q_{b'}}.
```

Split the indices into dyadic intervals $b\in[B,2B)$ and $b'\in[Z,2Z)$ with $Z\ge B$. Put $g=\gcd(Q_b,Q_{b'})$.

**Small common divisors $g\le Z^{3/2}$.** Fix $b$. For each $t\mid Q_b$ with $t\le Z^{3/2}$ the congruence $s(s-r)\equiv0\bmod t$ has at most $2\tau(t)$ roots. There are just two roots modulo any odd prime power, and at most four modulo $2^a$ when $r=2$, as is seen by substituting $s=2u$ for even solutions. Thus the sum of the relevant values of $g$ is at most
```math
\sum_{\substack{t\mid Q_b\\t\le Z^{3/2}}} 2t\tau(t)(Z/t+1)
\ll_\epsilon B^\epsilon Z^{3/2}.
```
Here we use the elementary divisor bound $\tau(N)\ll_\eta N^\eta$. For each prime power $p^a$ compare its factor $a+1$ with $p^{a\eta}$. Only finitely many small primes require an extra constant. Summing over $b$ and dividing by $B^2Z^2$ gives a contribution of $O_\epsilon(B^{-1+\epsilon}Z^{-1/2})$ from this block.

**Large common divisors $G\le g<2G$ with $G\ge Z^{3/2}$.** Write $Q_b=gu,Q_{b'}=gv$. Then $(u,v)$ has $O(B^2Z^2/G^2)$ possibilities. Fix $(u,v)$ and put $s=2b-r$ and $t=2b'-r$. We have
```math
vs^2-ut^2=r^2(v-u)\ne0,\qquad
\left|\frac{s}{t}-\sqrt{u/v}\right|\ll\frac1{BZ}.
```
The second relation follows by dividing $s^2=4Q_b+r^2$ by $t^2=4Q_{b'}+r^2$. The first ensures that each ratio determines at most one positive pair $(s,t)$, and distinct rational ratios are separated by at least $1/(16Z^2)$. Hence each pair $(u,v)$ gives only $O(Z/B)$ solutions. The sum of probabilities in this block is
```math
O\left(\frac{B^2Z^2}{G^2}\frac ZB\frac G{B^2Z^2}\right)=O\left(\frac Z{BG}\right).
```
Summing over dyadic intervals starting at $Z^{3/2}$ gives $O(1/(B\sqrt Z))$. Finally sum over the dyadic intervals for $Z\ge B$ and then $B\ge m$ to obtain (3).

## 4. Frequency of small positive values of the ratio

If we allow only $q_b\ge t$ with $b\ge3$, then by (3) and $q_b=b(b-r)/(3-r)$ the probability that at least one divisibility test succeeds is
```math
\sqrt{\frac{3-r}{t}}+O_\epsilon(t^{-3/4+\epsilon}).
```
For $t\ge1$ this follows with a rounding error of $O(1/t)$. The error bound on the right remains valid for $0<t<1$.

Take $y$ small enough that $`1-x\ge1-c>\sqrt7\,y`$. Use $`t=x/(\sqrt d\,y)`$ for the triangular numbers and $t=(2x-1)/y$ for the other family. Both conditions can hold only on the part of an integer plateau with a large deficit. By independence and the reciprocal-sum bounds, the contribution to the integral is
```math
\ll y\int_{1/2}^c\frac{dx}{\sqrt{x(2x-1)}}=O(y).
```
For $b=2$ the successful region consists only of intervals near $0$ and $1/2$ of total length $O(y)$. The endpoint powers in both error terms are integrable. Substituting in (2) gives the lower-tail estimate stated at the outset, with
```math
\boxed{
C=\sum_{d\in D}\frac1{d^2}\int_0^{r_d}\rho_d(x)\sqrt{\frac{2\sqrt d}{x}}\,dx
+\int_{1/2}^c\frac{\rho_1(x)}{\sqrt{2x-1}}\,dx.}
\tag{4}
```

## 5. Reproducible upper and lower bounds

Only $U_3,\ldots,U_7$ and $V_3,\ldots,V_6$ are needed to compute all the thresholds in the table. Simply truncating the indices gives a large error from the tail of the reciprocal sum. For each new set of multiples we first exclude a collection of earlier conditions that cover part of it, then apply one step of inclusion–exclusion to the remaining conditions.

Fix a family $q_b$ and a starting index $m$. Let $A_j$ be the probability of avoiding all multiples of the moduli indexed by $m\le b\le j$, and let $E_b$ be the event of divisibility by $q_b$. For $t=q_b$ we have
```math
w_j(t)=\Pr(\text{avoiding the initial segment}\mid E_b)
=\Pr\left(\text{avoiding all multiples of }q_i/\gcd(q_i,t),\ m\le i\le j\right).
```
If $t\mid t'$, then $w_j(t')\le w_j(t)$. In the code, `avoid` recursively computes the finite avoidance probability by conditioning on divisibility by a prime factor, and `shrink` removes conditions already covered by a smaller modulus.

1. First compute $A_{330}$. For $331\le b\le8000$ skip $q_b$ if it is divisible by any modulus among the first 330 indices. Each remaining $b$ reduces the avoidance probability by at most $w_{90}(q_b)/q_b$.
2. A lower bound for this reduction is obtained by subtracting from the preceding bound
   $`\displaystyle \frac{w_{90}(q_b)}{q_b}\sum_{i \lt b}\frac{\gcd(q_i,q_b)}{q_i}.`$
   The sum need only include the indices $i>90$ retained among the first 330 after pruning, and the subsequent indices $i<b$ that were not skipped. Indeed, for simultaneous divisibility the weight is $w_{90}(\operatorname{lcm}(q_i,q_b))$, which is at most $w_{90}(q_b)$. Using $\gcd(s,t)=\sum_{n\mid s,\ n\mid t}\varphi(n)$ and accumulating $\varphi(n)/q_i$ by divisor $n$ avoids enumerating all pairs.
3. For $8001\le b\le200000$ use only the upper bound $w_{36}(q_b)/q_b$. Beyond that use the reciprocal-tail upper bound $(3-r)/199999$.

The program scales probabilities by $K=10^{15}$ and rounds to integers. Each recursion rounds a weighted average down, increasing the larger of the two subproblem errors by less than one unit. Along any path the product of the moduli decreases by a factor of at least two at each step and starts at most at $(2^{17})^{330}$, so the total error is less than $6000$ units. All other bounds are rounded outwards.

We integrate the piecewise polynomials in rational arithmetic, rounding square roots down to 36 decimal places by integer square root. The effect of these roundings on (2) and (4) is less than $10^{-12}$ in each case. In detail, put $\delta=10^{-36}$. Each $r_d$, breakpoint and threshold moves by at most $100\delta$. On a fixed interval the density changes by at most $10^4\delta$, by differencing the five truncated linear factors one at a time. In (4) we control the change due to moving endpoints by $`\int_0^{100\delta}t^{-1/2}\,dt=20\sqrt\delta`$. Each polynomial has degree at most five, and the sum of the absolute values of its coefficients in powers of $x$ or $x-1/2$ is below $7\cdot20^5$. The additional rounding of square roots in the antiderivative is likewise negligible. We convert to floating point only for display and widen the bounds further in the table.

The following code uses only the standard library of Python 3.9 or later.

~~~python
from math import gcd, isqrt, lcm
from functools import cache
from fractions import Fraction as F

K=10**15
H=6000
def q(r,b):
    return b*(b-r)//(3-r)
def shrink(z):
    a=[]
    for t in sorted(set(z)):
        if all(t%b for b in a): a.append(t)
    return tuple(a)
@cache
def avoid(a):
    if not a: return K
    p=next((d for d in range(2,isqrt(a[0])+1) if a[0]%d==0),a[0])
    if p==1: return 0
    left=tuple(t for t in a if t%p)
    right=shrink(t//gcd(t,p) for t in a)
    return ((p-1)*avoid(left)+avoid(right))//p
def divs(t):
    a=[(1,1)]
    i=2
    while i*i<=t:
        if t%i==0:
            h=[]
            j=1
            while t%i==0:
                t//=i
                j*=i
                h.extend((n*j,v*(j-j//i)) for n,v in a)
            a+=h
        i+=1
    if t>1: a+=[(n*t,v*(t-1)) for n,v in a]
    return a
def limits(r,m):
    def vec(end):
        return shrink(q(r,b) for b in range(m,end+1))
    u=vec(330)
    low=avoid(u)
    high=low+H
    fees={}
    for end,start,last in [(90,91,8000),(36,8001,200000)]:
        e=vec(end)
        N=lcm(*e)
        @cache
        def w(g):
            return avoid(shrink(n//gcd(n,g) for n in e))
        for b in range(start,last+1):
            t=q(r,b)
            if b<=330:
                if t not in u: continue
            elif b<=8000 and any(t%n==0 for n in u):
                continue
            if b>330:
                z=w(gcd(t,N))
                top=(z+H+t-1)//t
                low-=top
                if b>8000: continue
                high-=z//t
            a=divs(t)
            if b>330:
                g=sum(fees.get(n,0) for n,v in a)
                high+=(top*g+K-1)//K
            for n,v in a:
                fees[n]=fees.get(n,0)+(K*v+t-1)//t
        w.cache_clear()
    low-=((3-r)*K+199998)//199999
    avoid.cache_clear()
    return F(low,K),F(high,K)
U,V={},{}
for r,Z,end in [(1,U,7),(2,V,6)]:
    for m in range(3,end+1):
        Z[m]=limits(r,m)
        print(r,m,*map(float,Z[m]))
D=(1,2,3,5,6,7)
def root(x):
    h=10**36
    return F(isqrt(int(h*h*x)),h)
s={d:root(d) for d in D}
a={d:(s[d]-1)/2 for d in D}
half=F(1,2)
R={d:(s[2]-half-a[d])/s[d] for d in D}
def W(d,l=0,r=1,mode=0):
    z=half if mode==2 else F(0)
    r=min(r,R[d])
    if r<=l: return F(0)
    cut=[l]+[t for e in D if l<(t:=(a[e]-a[d])/s[d])<r]+[r]
    total=F(0)
    for u,v in zip(cut,cut[1:]):
        p=[d]
        for e in D:
            if e!=d and a[e]<a[d]+s[d]*(u+v)/2:
                w=1+s[e]*(a[e]-a[d]-s[d]*z)
                p=[x*w-y*s[e]*s[d] for x,y in zip(p+[0],[0]+p)]
        def I(x):
            t=x-z
            if mode:
                return root(t)*sum(2*w*t**i/(2*i+1) for i,w in enumerate(p))
            return sum(w*t**(i+1)/(i+1) for i,w in enumerate(p))
        total+=I(v)-I(u)
    return total/d**2
def mass(i):
    return sum(W(d) for d in D)-W(1,half)*U[3][i]*V[3][i]
def cdf(y,i):
    total=F(0)
    for d in D:
        e=s[d]*y
        pts=[e,(1-e)/2,half,1-e]
        pts+=[q(1,b)*e for b in U]
        pts+=[(1+q(2,b)*e)/2 for b in V]
        pts=sorted({0,R[d]}|{x for x in pts if 0<x<R[d]})
        for l,r in zip(pts,pts[1:]):
            x=(l+r)/2
            t=0
            if x>half or min(x,1-2*x)>e:
                m=next(b for b in U if 1-x<=e or x<=q(1,b)*e)
                t=U[m][i]
                if x>half:
                    n=next(b for b in V if 1-x<=e or 2*x-1<=q(2,b)*e)
                    t*=V[n][i]
            total+=W(d,l,r)*(1-t)
    return total
C=sum(W(d,mode=1)*root(2*s[d]) for d in D)+W(1,half,mode=2)/s[2]
print("P",float(mass(1)),float(mass(0)))
print("C",float(C),float(C/mass(0)),float(C/mass(1)))
for z in (5000,5293,5296,10000,20000,25000,30000):
    y=F(z,100000)
    print(float(y),float(cdf(y,1)/mass(0)),float(cdf(y,0)/mass(1)))
~~~
