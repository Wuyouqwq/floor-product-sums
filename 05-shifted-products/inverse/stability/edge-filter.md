# Ten residual targets in rows 12 through 34

Use the normalized shifted score with
$f_c(v)=\lfloor(1-c)v+c\rfloor$, $a_m=(m-c)/(1-c)$ and
$`Q_m=\sqrt{a_m}`$ for positive $m$. Write $C(k)=k(k-1)/2$.

**Proposition.** Suppose $12\le k\le34$, $`0<c\le1/20`$ and
$`C(k)<M\le C(k+1)`$. Let $y$ be any least-cost list at target
$M$ with $`\sum_i f_c(y_i)\le k-1`$. Omit zeros and prescribe
the actual pair scores $`m_{ih}=f_c(y_i y_h)`$ as ordinary demands.
Write $`B=\sum_{i<h}m_{ih}=C(k)+j`$, so $B$ can exceed $M$.
Let $x$ minimize the ordinary sum subject to $`x_i x_h\ge m_{ih}`$,
and set
```math
T=\sum_i y_i,\qquad t=\sum_i x_i,\qquad
\Phi=\sum_{i\lt h}\lfloor x_i x_h\rfloor,\qquad
B_d=\sum_i\lfloor\sqrt d\,x_i\rfloor,\qquad E_d=\sqrt d\,t-B_d .
```
Fix any ordinary tight-edge certificate. As in
[the finite estimate](finite-tight.md), $`r_d>0`$ means that a
positive-weight edge joins $\sqrt d$ to an entry of integral
square. Call $d$ qualifying if $`r_d>0`$, $`E_d<\rho_d`$ and, when
$d=4$, $B_4=2k+1$, where
```math
(\rho_2,\ldots,\rho_7)=(1,.95,.829,2/3,7/15,1/4).
```

If no $`d\in\{2,\ldots,7\}`$ qualifies, the following table is
necessary. Both endpoints for $t-k$ are inclusive. The last
column bounds $\beta=1-1/z$ with $z=Q_2/\sqrt2$.
This includes all ties at $T=k+1$.

| $k$ | $j$ | Lower $t-k$ | Upper $t-k$ | Upper $\beta$ |
|---:|---:|---:|---:|---:|
| 12 | 1 | .666 | .751 | .013 |
| 12 | 2 | .701 | .713 | .010082 |
| 13 | 4 | .856 | .888 | .011932 |
| 14 | 2 | .722 | .857 | .013 |
| 17 | 1 | .666 | .674 | .001616 |
| 18 | 4 | .894 | .949 | .006072 |
| 21 | 2 | .833 | .907 | .008616 |
| 21 | 3 | .860 | .908 | .006828 |
| 21 | 4 | .913 | .918 | .000849 |
| 21 | 5 | .913 | .917 | .000634 |

## 1. Lower bounds for the shifted price

The list $y$ also minimizes at target $B$. We have $`k<t<k+1`$
and $\Phi\ge B$. The strict upper bound follows from the
[endpoint lemma](../plusone/integer-endpoints.md) even if $T=k+1$.
The [unit case](unit-small.md) excludes $B_1=k$, so $B_1\le k-1$.
Since $ck\le1.7$, Section 6 of the finite estimate reduces this
range to the 46 pairs reproduced in the code below. It also gives
$t-k\ge.435$ except at $(12,1)$, where the
[ordinary minimum](../../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)
is $12+2/3$, as checked below. Thus $E_1\ge1.435$.
If $B_4\ne2k+1$ then $B_4\le2k$ and $E_4\ge.87$.
Consequently $`E_d\ge\rho_d`$ whenever $2\le d\le7$ and $`r_d>0`$.

For certificate weights $\lambda_e$ write
```math
G_0=\sqrt8\,t-t^2+2\Phi,\qquad
W=2\sum_{m_e=1}\lambda_e,\qquad I_2=2\sum_{m_e=2}\lambda_e.
```
We use three bounds.
```math
\begin{aligned}
 G_0+1.04W&\le15.1,\\
 G_0+W+.2I_2&\le15.51
       &&\text{if }r_2=0\text{ or } E_2\ge1+.2/\sqrt2,\\
 G_0&\le13.1044 .
\end{aligned}                                                    \tag{1}
```
The first is the charged estimate of Section 6, applicable also
at $(12,1)$ by the bound just proved. For the second use
[the demand-two estimate](edge-large.md), Section 1 at $R=\sqrt8$.
The type I check at index 1 needs $2E_1\ge\sqrt8$.
At index 2 it needs $2E_2\ge2+.2\sqrt2$ only when $`r_2>0`$.
The final numerical bound there is
$`12+(2\cdot3.936-6)^2=15.504384<15.51`$.
For the third line we use only the uncharged consequence of
[the improved edge estimate](edge-weight.md).

Now $`0<\beta\le1-\sqrt{38/39}<.013`$. Put
$\delta=c/(2-c)=2\beta-\beta^2$ and $A=t-W-I_2\ge0$.
Since the incident weights sum to each entry of $x$, weighted
AM–GM on the ratios $`y_i/x_i`$ gives
```math
\frac Tz\ge2\sum_e\lambda_e\frac{\sqrt{a_{m_e}/m_e}}z
\ge t+\beta(.33A-W).                                           \tag{2}
```
Indeed the multiplier for demand $m$ is
$\sqrt{1+(1-2/m)\delta}$. It equals $1-\beta$ at $m=1$,
equals one at $m=2$, and is at least $1+.33\beta$ at $m\ge3$
by squaring on $0\le\beta\le.013$.

On an interval $L\le t\le U$ let
```math
f=\sqrt8\,U-U^2+2B\le G_0,\qquad
R=(f-15.1)/1.04 .
```
Discard the interval if $`f>13.1044`$. Otherwise (2) gives
$T/z\ge t+\beta R$. To use the second line of (1) test
```math
\sqrt2\,L-\lfloor\sqrt2\,U\rfloor\ge .2/\sqrt2.       \tag{3}
```
When $`r_2>0`$, the condition $E_2\ge1$ implies
$`B_2\le\lfloor\sqrt2\,U\rfloor-1`$, proving the needed extra margin
if (3) holds. We impose (3) uniformly, even for $r_2=0$.
Only on these intervals put $D=15.51-f$ and increase $R$ to
```math
\max\left(R,\ .33L-1.65D,\ \frac{.2L-D}{.8}\right).           \tag{4}
```
In fact $D\ge W+.2 I_2$. Subtracting $1.65(W+.2I_2)$ from
$.33t$ gives $.33A-1.32W\le.33A-W$. Also
$(.2t-W-.2I_2)/.8=.25A-W\le.33A-W$. This last comparison uses
the nonnegative mass $A$ and is useful even when the slope is
negative.

## 2. Upper bounds from feasible lists

Write each offer as $T/z\le Y+\beta s$. We only need the following.

* Use $(Y,s)=(k+1,-k-1)$ from ones. At $j=1$ two copies of
  $Q_2$ and $k-2$ ones give $(k-2+2\sqrt2,2-k)$.
* Let $g=g(B)$ be the ordinary minimum, so $t\ge g$. If $g\ge k+1$
  the case is impossible. Otherwise take one ordinary minimizing
  list and let $m\ge2$ be its largest pair score. Scaling every
  entry by $\sqrt{a_m/m}$ preserves at least the required score
  because $a_i/i$ increases in $i$. This gives
  $(Y,s)=(g,(1-2/m)g)$ by $\sqrt{1+(1-2/m)\delta}\le1+(1-2/m)\beta$.
* For $d=2,3,5$ take the least $q$ with
  $H_d(q)\ge B$, where $H_d(dn+r)=dC(n)+nr$ for $`0\le r<d`$.
  Choose the largest $0\le l\le q$ congruent to $q$ modulo $d$
  with $q(q-d)+l(d-l)\ge2dB$. The list of $(q-l)/d$ copies
  of $Q_d$ and $l$ reciprocals has score
  $(q(q-d)+l(d-l))/(2d)$. Its price divided by $z$ is
  $`\displaystyle \sqrt{1+(1-2/d)\delta}\, \frac{q-(d-1)lc/(d-c)}{\sqrt d}.`$
  Use
  $`\displaystyle Y=\frac q{\sqrt d},\qquad s=\frac{(d-2)q-h_d(d-1)l}{d\sqrt d},\qquad (h_2,h_3,h_5)=(3.96,3.93,3.7).`$
  Indeed $c/(d-c)=2\delta/(d+(d-2)\delta)\ge h_d\beta/d$
  by $\beta\le.013$. Bound the radical above by
  $1+(1-2/d)\beta$ on the positive term and below by one
  on the subtracted term.
* At $B=381$ take fifteen copies of $Q_2$, three of $Q_5$ and
  one $`a_2/Q_5`$. This scores at least $210+15+6+135+15=381$
  since $`Q_2Q_5\ge a_3`$ and $`Q_2a_2/Q_5\ge1`$. Use
  $Y=15\sqrt2+17/\sqrt5$ and $s=1.8\sqrt5$. Only the three
  copies of $Q_5$ can increase after division by $z$, since
  $`a_2/(zQ_5)=2z/Q_5\le2/\sqrt5`$.

On each interval intersect $`0<\beta\le.013`$ with
```math
(R-s)\beta\le Y-L
```
for every offer. When $Y=g$, the right side may also be capped
at zero by $t\ge g$. Using this exact equality prevents a false
survivor at arbitrarily small positive shifts.

## 3. Rational verification

The code below is standalone. It enumerates the 52 families of
the ordinary theorem at their least admissible multiplicity and
includes the isolated list at score 213. A pair $(u,d)$ represents
$u/\sqrt d$. Products are floored by integer square roots.
The function `key` collects equal squarefree denominators to
certify exact ties. Each remaining price comparison is proved by
disjoint rational bounds or by the same exact test.

The mesh has width $.001$ in $t$, with closed endpoints. The
calculation rounds $g$ and $f$ down, offer intercepts and slopes
up, and the left side of (3) down. The first pass omits the last
line of (1). It keeps the ten displayed pairs and six more,
$(12,4),(21,1),(21,6),(24,1),(25,7),(33,6)$. The second pass
removes those six. Both passes verify all displayed bounds for
the ten pairs.

~~~python
from math import isqrt
from fractions import Fraction as F
from itertools import combinations

rows = {12:'12347',13:'457',14:'12345',15:'167',16:'2347',17:'12',
        18:'45678',19:'1',21:'123456',23:'8',24:'12',25:'7',
        28:'345',30:'89',33:'567'}
pairs = [(k,int(j)) for k in rows for j in rows[k]]
assert len(pairs) == 46
def C(n):
    return n*(n-1)//2

def product(x,y):
    u,d = x
    v,h = y
    return isqrt((u*v)**2//(d*h))

families = []
for d,tails in [(1,['']), (2,['','1']), (3,['','1','2']),
                (5,['1','2','3','4','32']), (6,['32','43','332','432','433','4332']),
                (7,['33','44','333','442','533','444','4442'])]:
    for w in tails:
        families.append(((d,d),[(int(u),d) for u in w]))
for d,m,u,v,counts in [(12,6,4,3,[1,2,3]), (36,12,9,4,[2,4]),
                      (36,12,9,8,[3,5]), (80,20,16,5,[2,3,4,5]),
                      (80,20,16,10,[2,4,5]), (150,30,25,12,[3,4,5,6,7])]:
    for n in counts:
        families.append(((m,d),[(u,d)]*n+[(v,d)]))
for i in (3,4,5,6):
    families.append(((2,2),[(5,5)]*i+[(2,5)]*(i<5)))
for i in (3,4):
    for j in (0,1):
        families.append(((5,5),[(2,2)]*i+[(2,5)]*j))
families.append(((3,3),[(u,6) for u in (2,3,3,6)]))
assert len(families)==52

P = 10**10
a = [F(isqrt(d*P*P),P) for d in range(151)]
b = [r+F(int(r*r!=d),P) for d,r in enumerate(a)]
def cost(A,root):
    return sum(u*root[d]/d for u,d in A)

def key(A):
    z = {}
    for u,d in A:
        r = max(i for i in range(1,isqrt(d)+1) if d%(i*i)==0)
        h = d//(r*r)
        z[h] = z.get(h,0)+F(u,r)
    return z

def ordinary(B):
    pool = []
    for x,T in families:
        D = product(x,x)
        J = sum(product(x,y) for y in T)
        K = sum(product(y,z) for y,z in combinations(T,2))
        n = 0
        while D*C(n)+J*n+K<B:
            n += 1
        pool.append(T+[x]*n)
    if B<=213:
        pool.append([(15,105)]*7+[(21,105)]*4+[(35,105)])
    A = min(pool,key=lambda T:cost(T,b))
    assert all(cost(A,b)<=cost(T,a) or key(A)==key(T) for T in pool)
    return A

def offers(k,j,B,A):
    m = max(product(x,y) for x,y in combinations(A,2))
    assert m>=2
    yield A, F(m-2,m)*cost(A,b)
    yield [(k+1,1)], F(-k-1)
    if j==1:
        yield [(k-2,1),(4,2)], F(2-k)
    for d,h in [(2,F('3.96')),(3,F('3.93')),(5,F('3.7'))]:
        q = d
        while d*C(q//d)+(q//d)*(q%d)<B:
            q += 1
        l = q%d
        while l+d<=q and q*(q-d)-(l+d)*l>=2*d*B:
            l += d
        v = (d-2)*q-h*(d-1)*l
        yield [(q,d)], v/(d*(a[d] if v>=0 else b[d]))
    if B==381:
        yield [(30,2),(17,5)], F(9,5)*b[5]

def check(k,j,cap):
    B = C(k)+j
    A = ordinary(B)
    g = cost(A,a)
    if (k,j)==(12,1):
        assert g>=k+F(2,3)
    if g>=k+1:
        return
    tests = [(cost(Y,b),s,key(A)==key(Y)) for Y,s in offers(k,j,B,A)]
    for i in range(max(435,(g-k)*1000//1),1000):
        L,U = max(g,k+F(i,1000)),k+F(i+1,1000)
        f = 2*a[2]*U-U*U+2*B
        if f>cap:
            continue
        R = (f-F('15.1'))/F('1.04')
        if a[2]*L-(b[2]*U//1) >= F(1,5)/a[2]:
            D = F('15.51')-f
            R = max(R,F('.33')*L-F('1.65')*D,(L/5-D)*F(5,4))
        lo,hi = F(0),F('.013')
        for Y,s,same in tests:
            gap = min(Y-L,0) if same else Y-L
            if s<R:
                hi = min(hi,gap/(R-s))
            elif s>R:
                lo = max(lo,gap/(R-s))
            elif gap<0:
                hi = 0
        if hi>0 and lo<=hi:
            yield L-k,U-k,hi

bounds = {(12,1):(666,751,13000), (12,2):(701,713,10082),
          (13,4):(856,888,11932), (14,2):(722,857,13000),
          (17,1):(666,674,1616), (18,4):(894,949,6072),
          (21,2):(833,907,8616), (21,3):(860,908,6828),
          (21,4):(913,918,849), (21,5):(913,917,634)}
extra = {(12,4),(21,1),(21,6),(24,1),(25,7),(33,6)}
for cap in (F('15.1'),F('13.1044')):
    kept = set()
    for k,j in pairs:
        for L,U,h in check(k,j,cap):
            kept.add((k,j))
            if (k,j) in bounds:
                l,u,v = bounds[k,j]
                assert 1000*L>=l and 1000*U<=u and 10**6*h<=v
    assert kept==set(bounds)|(extra if cap>14 else set())
    print(len(kept),sorted(kept))
~~~
