# A small ordinary error for a shifted minimum

Write $C(k)=k(k-1)/2$, $a_m=(m-c)/(1-c)$, $`Q_m=\sqrt{a_m}`$,
$f_c(v)=\lfloor(1-c)v+c\rfloor$ and $H_d(dn+r)=dC(n)+nr$
for $`0\le r<d`$. Costs are normalized. We use the ordinary
[tight-edge estimate](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md)
for the minimum realization of one fixed graph. We need no
assumption that this realization optimizes an ordinary score target.

**Theorem.** Suppose $35\le k\le999$, $`0<ck\le1.91`$, and $y$ is
any least-cost list for a target $`C(k)<M\le C(k+1)`$. Omit zeros.
Take the case $`\sum f_c(y_i)\le k-1`$ and use the **actual** score
$B=C(k)+j$ of the list, allowing $`B>M`$. Prescribe every positive
pair score as an edge demand. Let $x$ be the minimum ordinary
realization, and put
```math
t=\sum x_i,\qquad \Phi=\sum_{i\lt h}\lfloor x_ix_h\rfloor,\qquad
B_d=\sum\lfloor\sqrt d\,x_i\rfloor,\qquad E_d=\sqrt d\,t-B_d .
```
Then $`k<t<k+1`$, $\Phi\ge B$ and $B_1\le k-1$.
Except for the following pairs $(k,j)$, there
is a unique $`d\in\{2,3,4,5,6,7\}`$ with $`E_d<\rho_d`$, where
```math
(\rho_2,\ldots,\rho_7)=(1,.95,.829,2/3,7/15,1/4).
```

| $k$ | $j$ |
|---:|:---|
| 38 | 1, 2 |
| 40 | 5 through 9 |
| 43 | 2 |
| 50 | 1 through 3 |
| 62 | 3 through 6 |

For that $d$, every ordinary optimality certificate has a positive
weight edge with one endpoint $\sqrt d$ and the other of integral
square. If $d=4$ then $B_4=2k+1$ and $j\le2$. All conclusions
allow a tie at shifted cost $k+1$. The fifteen pairs are exceptions
to the first proof of existence only. The uniqueness bound applies
even to them. Section 6 removes rows 38 and 50 from this table
and treats smaller rows. The proofs for [rows 40 and 62](edge-large.md)
and [row 43](edge-small.md) remove the other ten pairs. Together
these arguments give the theorem without exceptions for
$35\le k\le999$.

## 1. Charging the weight on edges of demand one

Write $T=\sum y_i$. By [sampling](../finite-method.md),
$`k<T\le k+1`$ and $1\le j\le k$. The list minimizes also at
target $B$. Section 1 of [the row-35 proof](../nearcritical/upper20.md)
gives $`t<k+1`$ and the strict comparison with the stable price at
zero, hence $B_1\le k-1$. In applying (2) there, all its inputs
after (1) hold here, namely the integer deficit at $c$, $k\ge35$,
$`ck<6-2\sqrt2`$, $`c<.091`$ and $`Q_2<1.45`$. The argument after (1)
uses no lower bound on $c$ apart from positivity. Also
$\Phi\ge B$ gives $`t>k`$. The ordinary realization is unique by
strict convexity in logarithmic coordinates. Its nonnegative
tight-edge weights $\lambda_e$ sum at each vertex to $x_i$.
A weighted edge $e$ has product equal to its prescribed demand
$m_e$.

Let $R_0=\sqrt8$ and put
```math
W=2\sum_{m_e=1}\lambda_e,\qquad G_R=Rt-t^2+2\Phi .
```
Fix any such certificate throughout the argument. Use $r_d$ from
Section 2 of the ordinary estimate, so $`r_d>0`$ means the existence
of the positive edge in the theorem for this certificate. The errors
$E_d$ depend only on $x$. Thus once existence is proved for each
certificate, Section 4 forces the same index for all of them when
$k\ge35$. We claim
that for $R_0\le R\le3$,
```math
G_R+W\le15.1+31(R-R_0)                                      \tag{1}
```
whenever $2E_1\ge R$ and $2E_d\ge R\sqrt d-d$ for every
$2\le d\le8$ with $`r_d>0`$.

Here are all changes to the ordinary proof.

* Retain **all** type II edges of product one. Such an edge
  $(u,1/u)$ has no compatible type II partner. Indeed for an
  endpoint $v$ of a compatible edge, both $uv$ and $v/u$ are
  integers, giving integral $v^2$. Thus the compatibility checks
  of the original proof are unchanged. In its notation, charging
  $2\lambda_e$ increases $\beta_e(R,0)$ by one for these edges.
  The new coefficient is at most $R+1$, below both bounds
  $3.87,4.5$ at the respective reference values $R_0,3$.
* A type I edge of product one joins two ones. The remaining charge
  is at most $r_1$, so replace $U_1$ by $U_1+1$ and $A_1$ by 3.
  The group estimate still works because $2E_1\ge R$.
  In the two constant checks $`3/2<2`$ and
  $`3(3\sqrt d-d)<24\{\sqrt d\}`$ for $d=2,3,5,6,7,8$.
  All other estimates, including interpolation, are unchanged.

Suppose there is no qualifying $d$ with $`r_d>0`$, counting
$d=4$ only for **odd** $B_4$. We first get $t\ge k+1/2$.
Otherwise apply the original uncharged estimate with
$`R=\min(R_0,2+E_4)`$. Since $E_4\ge2(t-k)$ and $E_1\ge1+t-k$,
its hypotheses hold. But
```math
G_R\ge (R-1-2(t-k))t\gt (R_0-2)t\gt 15.1 ,
```
a contradiction. For $t\ge k+1/2$ even $B_4$ implies $E_4\ge1$.
Now $2E_1\ge3$, so (1) applies at $R_0$. If a qualifying
$d=4$ does occur with odd $B_4$, the
[ordinary row-4 lemma](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md)
gives $\Phi\le C(k)+2$, as required.

## 2. Only the first six targets after a row-2 step remain

Set $a=\sqrt2$, $z=Q_2/a$, $\beta=1-1/z$ and
$`\kappa=(1+1/z)/a>1.4`$. Weighted AM–GM on the ratios $`y_i/x_i`$
as in [the graph transfer](../../forward/13-transfer.md) gives
```math
T\ge 2\sum_e\lambda_e\sqrt{a_{m_e}/m_e}\ge zt-(z-1)W .       \tag{2}
```
Define
```math
p=1+\lceil2\sqrt B\rceil,\quad X=p/a,\quad s=B-H_2(p-1),
\quad g=2p-p^2/2+2B .
```
Here $H_2(p)=\lfloor(p-1)^2/4\rfloor$, so $s\ge1$ and
$`g=2+2s-\tfrac12\mathbf1_{p\ {\rm odd}}`$.
Take the largest integer $l$ of parity $p$ with
$(l-1)^2\le(p-1)^2-4B$. Then $(p-l)/2$ copies of $Q_2$ and
$l$ copies of $1/Q_2$ score at least $B$. By (2),
```math
X-t\ge\beta(\kappa l-W).                                     \tag{3}
```
Write $A=t+X-R_0$. We have $`0<A\beta<1`$, since
$`X\le\sqrt{2B}+\sqrt2<k+.5+\sqrt2`$ and
```math
\beta=\frac{c}{(2-c)(1+\sqrt{1-c/(2-c)})}\lt .496/k .
```
Thus (1) gives
```math
15.1\ge g+A(X-t)+W\ge g+A\beta\kappa l+(1-A\beta)W.           \tag{4}
```
In particular $s\le6$. Moreover $p\ge50$ and
$`l>\sqrt{2p+1-2g}-1`$, whence
```math
g+1.4l\gt g+1.4(\sqrt{101-2g}-1)\gt 15.1
\quad(3.5\le g\le15.1)
```
by monotonicity. Hence $`W<1.4l`$, so that $`t<X`$. In particular
```math
0\lt X-t\le\frac{15.1-g}{A}\lt \frac{11.6}{2k-R_0}.
```
Now $`u=at-(p-1)>.75`$ and $`u<1`$. If $`r_2>0`$ then $E_2\ge1+u$.
Also $E_8\ge2u-1$. Thus the conditions at indices 2 and 8 in
(1) hold up to $R=3$.

## 3. Bounding the ordinary mass and the shift simultaneously

Start with $k+.5\le L\le t\le U\le \min(k+1,X)$ using the outer
endpoints. For each $3\le d\le7$ put
```math
n_d=\lfloor\sqrt d\,U-\rho_d\rfloor,\qquad
e_d=\max(\rho_d,\sqrt d\,L-n_d).
```
Then $`E_d\ge e_d`$ whenever $`r_d>0`$. Put
```math
R=\min\left(3,\min_{3\le d\le7}(\sqrt d+2e_d/\sqrt d)\right),
\quad w=15.1-g-(L-31)(R-R_0).
```
It follows from (1) that
```math
A(X-t)+W\le w.
```
A negative $w$ ends the check. Otherwise
```math
h=\frac{w}{L+X-R_0},\qquad
X-t\le h,\qquad
\beta\le b_*=\min\left(\frac{h}{1.4l},\frac{k+1-L}{k+1-w}\right).
```
Indeed $`A\beta<1`$ and (3) imply $A\beta\kappa l\le w$,
and (2) implies $t\le k+1-\beta(k+1-W)$.

Any competitor scoring at least $B$ at normalized price at most
$z(Y+\beta P)$ now gives
```math
X-h\le t\le Y+b_*(P+w).                          \tag{5}
```
We intersect the current interval with all these bounds and repeat.
For the competitors use the following elementary facts.

* For each $d=3,5,6,7$ take $q$ least with $H_d(q)\ge B$,
  $Y=q/\sqrt d$ and $P=(1-2/d)Y$. The ordinary list of
  $\lfloor q/d\rfloor$ copies of $\sqrt d$ and $q\bmod d$
  copies of $1/\sqrt d$ can be scaled uniformly by $Q_d/\sqrt d$,
  as its demands are at most $d$. Moreover
  $`\displaystyle \frac{Q_d}{z\sqrt d}= \sqrt{1+(1-2/d)c/(2-c)}\le1+(1-2/d)\beta .`$
* For $j=1,2$ the ordinary row-4 list costs $Y=k+1/2+j/6$
  with demands at most 4. Thus use $P=Y/2$.
* For $s=1$ start at numerator $p-1$. For $p$ odd use three
  copies of $Q_5$ and one $`a_2/Q_5`$, with $(p-11)/2$ copies
  of $Q_2$. For $p$ even use five copies of $Q_5$ with
  $(p-16)/2$ copies of $Q_2$. These are the
  [row-2 tails](../seven-rows.md) $`A_3,A_5`$.
  Their scores are at least $H_2(p-1)+1$, since
  $`Q_2Q_5\ge a_3`$ and $`Q_2a_2/Q_5\ge1`$.
  Their ordinary offsets in numerator units are
  $`17\sqrt{10}/5-10<.752`$ and $`5\sqrt{10}-15<.812`$.
  Use $Y=(p-1+.752)/a$ and $(p-1+.812)/a$ respectively.
  After division by $z$ only the $Q_5$ terms can increase,
  since $`a_2/(zQ_5)=2z/Q_5\le2/\sqrt5`$.
  Their total increase is at most $`5\sqrt5\cdot.6\beta<7\beta`$.
  Thus $P=7$ works for both.

The exact check in Section 5 uses twelve iterations and permits
equality at every comparison. Of the 8,190 targets in the first
six positions, only the fifteen pairs in the statement survive.

## 4. Uniqueness of the small-error index

Suppose $`E_d<\rho_d`$ and $`E_j<\rho_j`$ for distinct $d,j$ between
2 and 7. The ratio $\sqrt{d/j}$ is irrational. Use weights
$w_i=1$ except for the following changes, each local to a single
unordered pair.

| Pair | Changed weights |
|:---|:---|
| 2, 5 | $`w_2=1.53,\ w_5=.75`$ |
| 3, 7 | $w_7=1.06$ |
| 3, 6 | $w_3=1.11$ |
| 4, 7 | $w_4=1.17$ |

For an ordinary tight edge with values $u,v$, $uv=m$, define
```math
L_i=(\sqrt i\,v)\{\sqrt i\,u\}+(\sqrt i\,u)\{\sqrt i\,v\}.
```
It is at least $`im-\lfloor\sqrt i\,u\rfloor \lfloor\sqrt i\,v\rfloor`$, hence at least one unless both
scaled values are integers. We claim
```math
w_dL_d+w_jL_j\ge m(.54-.06(u+v)).                            \tag{6}
```
If neither index gives two integers, the left side exceeds
$`1.62=\max_{m>0}m(.54-.12\sqrt m)`$. Otherwise suppose the
integer index is $j$. For $m\ge21$ the right side is negative.
For $1\le m\le20$, write $u=h/\sqrt j$, $v=q/\sqrt j$,
$hq=jm$. The short divisor check below verifies (6) using
just $w_d(dm-\lfloor h\sqrt{d/j}\rfloor \lfloor q\sqrt{d/j}\rfloor)$ on the left.

Multiply (6) by $\lambda_e/m$ and sum. The incident weights
sum to each vertex value, so
```math
w_d\sqrt d\,E_d+w_j\sqrt j\,E_j
\ge .27t-.06\sum x_i^2
\ge .09t+.24\gt 3.39 .
```
Here $\sum x_i^2\le t^2-2B\le3t-4$ by $`k<t<k+1`$.
The weighted sum of the two proposed cutoffs is below $3.39$,
a contradiction.

## 5. Exact arithmetic

The arrays `a,b` enclose square roots. The numerator $X$ used
in lower bounds is rounded down, and its copy in the initial
upper endpoint is rounded up. The code uses a lower bound for
$R-R_0$ and upper bounds for $`w,h,b_*`$, rounding new interval
endpoints outwards. The initial range of $p$ follows from
$`1+\sqrt2(k-1)<p\le2+\sqrt2(k+1)`$.

~~~python
from fractions import Fraction as F
from math import isqrt
P=10**9
a=[F(isqrt(j*P*P),P) for j in range(10)]
b=[x+F(1,P) for x in a]
rho=[0,0,1,F(95,100),F(829,1000),F(2,3),F(7,15),F(1,4)]
for j in range(2,8):
    for d in range(2,8):
        if j==d:
            continue
        w=[1]*8
        if {j,d}=={2,5}:
            w[2],w[5]=F(153,100),F(3,4)
        if {j,d}=={3,7}:
            w[7]=F(106,100)
        if {j,d}=={3,6}:
            w[3]=F(111,100)
        if {j,d}=={4,7}:
            w[4]=F(117,100)
        assert w[j]+w[d]>F(162,100)
        assert w[j]*b[j]*rho[j]+w[d]*b[d]*rho[d]<F(339,100)
        for m in range(1,21):
            for u in range(1,1+isqrt(j*m)):
                v,r=divmod(j*m,u)
                if r:
                    continue
                D=d*m-isqrt(d*u*u//j)*isqrt(d*v*v//j)
                assert w[d]*D>=m*(F(54,100)-F(6,100)*(u+v)/b[j])

def C(k):
    return k*(k-1)//2

def H(d,p):
    n,r=divmod(p,d)
    return d*C(n)+n*r

def fails(k,p,s,B):
    X=p/b[2]
    L,U=F(2*k+1,2),min(F(k+1),p/a[2])
    l=1+isqrt((p-1)**2-4*B)
    l-=(l-p)%2
    w0=F(151,10)-(2*p-F(p*p,2)+2*B)
    tests=[]
    for d in (3,5,6,7):
        q=isqrt(2*d*B)
        while H(d,q)<B:
            q+=1
        Y=q/a[d]
        tests.append((Y,Y*F(d-2,d)))
    if B-C(k)<=2:
        Y=k+F(1,2)+F(B-C(k),6)
        tests.append((Y,Y/2))
    if s==1:
        Y=(p-1+F(752 if p%2 else 812,1000))/a[2]
        tests.append((Y,F(7)))
    for i in range(12):
        if L>U:
            return False
        R=F(3)
        for d in range(3,8):
            n=(b[d]*U-rho[d])//1
            e=max(rho[d],a[d]*L-n)
            R=min(R,a[d]+2*e/b[d])
        w=w0-(L-31)*max(0,R-b[8])
        if w<0:
            return False
        h=w/(L+X-b[8])
        beta=min(h/F(7*l,5),(k+1-L)/(k+1-w))
        L=max(L,((X-h)*P//1)/F(P))
        z=min(Y+beta*(A+w) for Y,A in tests)
        U=min(U,(1+(z*P//1))/F(P))
    return L<=U

bad=[]
count=0
for k in range(35,1000):
    for p in range(isqrt(2*(k-1)**2),isqrt(2*(k+1)**2)+4):
        for s in range(1,7):
            B=H(2,p-1)+s
            if C(k)<B<=C(k+1):
                count+=1
                if fails(k,p,s,B):
                    bad.append((k,B-C(k)))
print(count,bad)
~~~

## 6. Eliminating the unit-edge weight and covering smaller rows

Here is a second comparison, valid for $k\ge12$, $`0<c\le1/8`$,
$ck\le1.91$. Keep the hypotheses on $y$ and assume $B_1\le k-1$
for the ordinary realization. For $k\ge35$ this last condition
follows from Section 1. At smaller $k$ it is automatic for $j\ge3$
by the ordinary stable bound, since $`t<k+1`$ follows from the
[endpoint lemma](../plusone/integer-endpoints.md). For $c\le1/20$
the [unit case](unit-small.md) also excludes $B_1=k$ at $j=1,2$
under the assumed deficit $`\sum f_c(y_i)\le k-1`$.
Use this comparison in addition to Sections 1–5 when those apply.

**Conclusion.** For $12\le k\le999$ and each fixed certificate,
some $`d\in\{2,\ldots,7\}`$ has $`E_d<\rho_d`$ and
$`r_d>0`$, with $B_4=2k+1$ required if $d=4$, apart from the
following cases left by these two tests. The table uses the actual
gain $j$.

| $k$ | $j$ | $k$ | $j$ |
|---:|:---|---:|:---|
| 12 | 1–4, 7 | 21 | 1–6 |
| 13 | 4, 5, 7 | 23 | 8 |
| 14 | 1–5 | 24 | 1, 2 |
| 15 | 1, 6, 7 | 25 | 7 |
| 16 | 2–4, 7 | 28 | 3–5 |
| 17 | 1, 2 | 30 | 8, 9 |
| 18 | 4–8 | 33 | 5–7 |
| 19 | 1 | 40 | 5–9 |
| 43 | 2 | 62 | 3–6 |

Below 35 we do not claim uniqueness or a common index across
certificates. For each qualifying $d$, the weighted edge and the
ordinary realization refer to the **same** graph as before.

**A necessary lower bound on every shifted price.** Suppose there
is no qualifying index. Leave $(12,1)$ aside. First $x=t-k\ge.435$,
where this $x$ denotes just the scalar excess. Otherwise use the
ordinary uncharged estimate with $R=\min(R_0,2+2x)$. It gives
```math
15.1\ge G_R\ge (R-1-2x)k+x(R-x)+2j .
```
At $R=R_0$ the right side is decreasing in $x$ and already
exceeds $15.1$ at $.435$ for $k\ge13$, or $k=12,j\ge2$.
At $R=2+2x$ it is $k+2x+x^2+2j$. The only further possibility
is $`k=13,j=1,x<.05`$, contradicting
$t^2-2\Phi\ge t-1/4$ by sampling.

We may now use the argument of (1) at $R_0$ with $1.04W$ in
place of $W$. Indeed $`2E_1\ge2.87>R_0+.04`$, the changed
coefficient on type II edges is at most $`R_0+1.04<3.87`$, and
$A_1=3.04$ passes the same two elementary checks. Also an even
$B_4$ gives $E_4\ge.87$. Put
```math
L_B=\sqrt2+\sqrt{2B-13.1}.
```
Then
```math
(t-L_B)(t+L_B-\sqrt8)\ge1.04W+2(\Phi-B).
```
In particular $t\ge L_B$. We have
$`\beta\le1-\sqrt{14/15}<.034`$ and
$`\beta k\le1.91/((15/8)(1+\sqrt{14/15}))<.52`$.
Since $`t+L_B-\sqrt8<2k`$, (2) implies
```math
T/z\ge t-\beta W\ge L_B .                   \tag{7}
```
This removes $W$ and applies to every competitor for $B$.
In particular $X\ge L_B$ by the row-2 construction, so $g\le15.1$
and $s\le6$ as before. More generally, if $g_{\rm ord}(B)$ is the
old minimum price and a witness has demands at most $m\ge2$,
uniform scaling and (2) give the useful necessary bounds
```math
\begin{aligned}
g_{\rm ord}(B)\le t
&\le g_{\rm ord}(B)+\beta((1-2/m)g_{\rm ord}(B)+W),\\
W&\le\frac{(t-L_B)(t+L_B-\sqrt8)-2(\Phi-B)}{1.04}.
\end{aligned}
```
One can intersect the second bound with the estimate $W\le H(t-k)$
in [the support argument](../../forward/13-growth.md), equation (3).
Although the growth theorem there assumes $k\ge14$, the proof
through (3) needs only $`k<t<k+1`$ and $B_1\le k-1$ in place of
the strict price comparison and uses no lower bound on $k$.

**More competitors.** At any $d=2,3,5,6,7$, let $q$ be least
with $H_d(q)\ge B$ and take the largest $l$ congruent to $q$
modulo $d$ with $0\le l\le q$ and
$q(q-d)+l(d-l)\ge2dB$. The list of $(q-l)/d$ copies of $Q_d$
and $l$ copies of its reciprocal qualifies. Its price divided by
$z$ is
```math
\frac{Q_d}{z\sqrt d}\frac{q-(d-1)lc/(d-c)}{\sqrt d}
\le \frac q{\sqrt d}+
\beta\,\frac{(d-2)q-3.7(d-1)l}{d\sqrt d}.
```
Indeed $1\le Q_d/(z\sqrt d)\le1+(1-2/d)\beta$ and
```math
\frac{c}{d-c}=\frac{2\beta(2-\beta)}
{d+(d-2)(2\beta-\beta^2)}\ge 3.7\beta/d .
```
For $j=1$ use also two copies of $Q_2$ with $k-2$ ones,
giving $T/z\le k-2+2\sqrt2-(k-2)\beta$.
Include the row-4 and $s=1$ offers from Section 3. The latter
need $p\ge16$, which holds from $k=12$. Intersect all these
linear restrictions on $\beta$ with
$`0<\beta\le\min(.52/k,1-L_B/(k+1))`$.

Run the following after Section 5. The small rows have 196 targets
with $s\le6$, of which 46 remain. Of the fifteen previously
unresolved targets only ten remain. In particular this argument
completes rows 38 and 50.

~~~python
def possible(k,B):
    if (k,B-C(k))==(12,1):
        return True
    p=2+isqrt(4*B-1)
    s=B-H(2,p-1)
    L=a[2]+F(isqrt((20*B-131)*P*P//10),P)
    if L>k+1:
        return False
    lower=F(0)
    upper=min(F(52,100*k),F(k+1-L,k+1))
    tests=[]
    for d in (2,3,5,6,7):
        q=isqrt(2*d*B)
        while H(d,q)<B:
            q+=1
        l=q%d
        while l+d<=q and q*(q-d)+(l+d)*(-l)>=2*d*B:
            l+=d
        Y=q/a[d]
        R=(d-2)*q-F(37,10)*(d-1)*l
        tests.append((Y,R/(d*(a[d] if R>=0 else b[d]))))
    if B-C(k)<=2:
        Y=k+F(1,2)+F(B-C(k),6)
        tests.append((Y,Y/2))
        if B-C(k)==1:
            tests.append((k-2+2*b[2],2-k))
    if s==1:
        Y=(p-1+F(752 if p%2 else 812,1000))/a[2]
        tests.append((Y,F(7)))
    for Y,R in tests:
        if R>0:
            lower=max(lower,(L-Y)/R)
        elif R<0:
            upper=min(upper,(L-Y)/R)
        elif L>Y:
            return False
    return lower<=upper and upper>0
count=0
kept=0
for k in range(12,35):
    row=[]
    for p in range(isqrt(2*(k-1)**2),isqrt(2*(k+1)**2)+4):
        for s in range(1,7):
            B=H(2,p-1)+s
            if C(k)<B<=C(k+1):
                count+=1
                if possible(k,B):
                    row.append(B-C(k))
    if row:
        print(k,row)
    kept+=len(row)
print(count,kept)
print([(k,j) for k,j in bad if possible(k,C(k)+j)])
~~~
