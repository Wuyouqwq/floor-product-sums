# Explicit lower bounds and their first failures

Use [the two-value witness](pair_witness.md). Thus $J(c)$ is the last
integer $k$ with $`nq+\ell/q<k+1`$ and $n(n+\ell-1)\ge\binom k2+3$,
where $q^2=(2-c)/(1-c)$. Write $\alpha=\sqrt2$ and $L=6-2\alpha$.

**Uniform estimate.** For every $`0<c\le10^{-3}`$,
```math
\boxed{\quad cJ(c)\ \ge\ L-(1+2\sqrt2)\sqrt c-7c.\quad} \tag{1}
```
This estimate needs only $\ell=1$ or $2$. The coefficient of $\sqrt c$
agrees with the limiting upper endpoint of the
[normalized shortfall](../sharp/shortfall-moments.md).

**Exact initial intervals.** In each row below $`cJ(c)>b`$ for every
$`0<c<t`$, and $`tJ(t)<b`$. The endpoint is
```math
Q=\frac{j+1+\sqrt{(j+1)^2-4n\ell}}{2n},\qquad
t=\frac{Q^2-2}{Q^2-1}.
```

| $b$ | $j$ | $n$ | $\ell$ | $J(t)$ | $t$ approximately | Strict lower bound on $t$ |
|---:|---:|---:|---:|---:|---:|---:|
| 3.16 | 190797 | 134897 | 34 | 190389 | 0.0000165963435251 | $1/60255$ |
| 3.15 | 57192 | 40427 | 28 | 57023 | 0.0000552405831498 | $1/18103$ |
| 3.10 | 4707 | 3325 | 7 | 4608 | 0.000672463604900 | $1/1488$ |
| 3.09 | 4130 | 2917 | 7 | 4031 | 0.000765730570750 | $1/1306$ |
| 3.08 and 3.075 | 3285 | 2317 | 12 | 3215 | 0.000956157620395 | $1/1046$ |
| 3.07 | 3116 | 2197 | 13 | 3046 | 0.00100680282225 | $1/994$ |

In particular $`cJ(c)>3.16`$ throughout $`0<c\le10^{-5}`$.
Write $t_j$ for the endpoint in the row with index $j$.
The **unique minimizer** of both products on $`0<c\le10^{-3}`$ is $t_{3285}$.
More precisely,
```math
\begin{aligned}
\min cJ(c)&=3215\,t_{3285}=3.0740467495698\ldots,\\
\min c(J(c)+1)&=3216\,t_{3285}=3.0750029071902\ldots.
\end{aligned}
```
In fact $`c(J(c)+1)>3.075`$ throughout $`0<c<t_{3116}`$ and the
inequality fails at $t_{3116}$. Thus every row $k\ge J(c)+1$ in
that parameter interval satisfies $`k>3000`$ and $`ck>3.075`$.
The statements concern $J$ directly and require no unrestricted upper bound.

## A rotation estimate

Write $`P_i+Q_i\alpha=(1+\alpha)^i`$. Interleave the denominators of
$`P_i/Q_i`$ and $`2Q_i/P_i`$, in the order $`Q_i,P_i,Q_{i+1}`$.
Use the first denominator $m\ge\sqrt{2/c}$ and denote its numerator by $a$.
Then $a^2-2m^2=\sigma r$, with $\sigma=\pm1$ and $r=1$ or $2$.
In particular $`a/m>1.4`$. For $z=m\sqrt c$,
```math
\alpha\le z\le 1+\alpha+2c.
```
Indeed the preceding denominator $u$ is at least $m/2$. The last ratio
$m/u$ is either $`P_i/Q_i\le1.5`$ or $`1+Q_i/P_i`$ with
$`|Q_i/P_i-1/\alpha|\le1/(2u^2)\le c`$ by the Pell identity.

Let $g$ be the largest circular gap in any $m$ consecutive multiples of
$\alpha$ modulo 1. Compare the points indexed by $`0\le s<m`$ with the
grid $sa/m$. The perturbations $s(\alpha-a/m)$ have total range below
$1/m$, so the order is unchanged. Consecutive indices in grid order,
including the wrap, differ by $\sigma a/r$ modulo $m$, since this is
the inverse of $a$. A gap can grow only if that index difference has
sign $-\sigma$, in which case its size is $(2m-a)/r$. Consequently
```math
2\alpha m g\le 2\alpha\left(1+\frac{2m-a}{a+\alpha m}\right)
\le 2+\alpha+m^{-2}.
```
For the last step use $`(2+\alpha)r<(\alpha+a/m)^2`$.
The convex function $z+(2+\alpha)/z$ equals $1+2\alpha$ at both
$\alpha$ and $1+\alpha$, and increases by at most $2c$ on the short
extension to the right. Hence
```math
cm+2\alpha g\le (1+2\alpha+3c)\sqrt c. \tag{2}
```

## Fitting an integer below the budget

Take $m$ successive rows starting at
$\left\lceil (L-(1+2\alpha)\sqrt c-7c)/c\right\rceil$.
By (2) every such row satisfies $`3<ck<L`$. Put
```math
G_k=(2k-1)/\alpha,\qquad D_k=2k(k-1)+12,\qquad
W_k=2(k+1)/q-2/q^2 .
```
Since $`D_k-G_k^2=23/2`$,
$`2\alpha(\sqrt{D_k}-G_k)<23/(2k-1)<3.84c`$.
Also $2\alpha(\alpha-2/q)\le 4c/(4-3c)\le c(1+c)$,
by rationalizing and using $2/q\ge\alpha(1-c/(2-c))$. Thus
```math
2\alpha(W_k-G_k)
\ge L+\frac{2\alpha c}{2-c}-c(1+c)(k+1)\gt  L-ck-2.8c .
```
For the largest row $k'$ in the block, the interval
$(3.84c,L-ck'-2.8c)$ has length at least
$`(1+2\alpha)\sqrt c+0.36c-cm>2\alpha g`$ by (2).
The $G_k$ advance by $\alpha$. Hence for some row $k$ and integer $w$,
$2\alpha(w-G_k)$ belongs to this open interval. This gives
$`\sqrt{D_k}<w<W_k`$. Taking $d=w\bmod2$, $n=(w-d)/2$ and $\ell=d+1$
proves (1), since $w^2-d^2\ge D_k$ and $`w-cd/(2-c)<W_k`$.

## Exact endpoint check

Equation (1) exceeds 3.16 through $c=1/120000$. Beyond this shift no
$`k>480000`$ can work, by the [single-pair bound](pair_witness.md).
Scan rows downwards. At the initial shift the first feasible row is
$(380250,268876,3)$. Each lower row takes over precisely when its
endpoint strictly exceeds the largest endpoint among higher rows.
On its plateau $cJ(c)$ takes its minimum at the included left endpoint,
where the higher row has just become infeasible.

The code uses the increasing cost of each selected pair. In `later`,
the new row's cost polynomial evaluated at the old root has the sign of
$B+A\sqrt D$. A negative sign means a later endpoint. In `cost_sign`
the squared cost comparison is positive at $b/k$ exactly when the old
endpoint is less than $b/k$. The distinct first failures occur on changes
397, 881, 1322, 1329, 1342 and 1346. The code stores $b$ in thousandths.

On every plateau both products increase strictly. Among changes through
$c=1/1000$, the one at $t_{3285}$ alone starts with $`cJ(c)<3.075`$ and
$`c(J(c)+1)<3.076`$. This proves both minimum claims. The last plateau
reached by $1/1000$ has value 3145 and the scan continues through
$`t_{3116}>1/1000`$. All checks use integers.

~~~python
from math import isqrt

def cost_sign(row,p,r):
    j,n,l = row
    s,m = r-p,2*r-p
    return (m*n+s*l)**2 - m*s*(j+1)**2

def later(row,old):
    i,u,v = row
    j,n,l = old
    D = (j+1)**2 - 4*n*l
    A = u*(j+1) - n*(i+1)
    B = A*(j+1) + 2*n*(n*v-u*l)
    if A < 0:
        return B < 0 or B*B < A*A*D
    return B < 0 and B*B > A*A*D

old = None
bounds = {3160:60255,3150:18103,3100:1488,3090:1306,
          3080:1046,3075:1046,3070:994}
seen = set()
minimum = None
last = None
count = 0
for k in range(480000,3045,-1):
    D = 2*k*(k-1)+12
    w = isqrt(D-1)+1
    d = isqrt(w*w-D)
    d -= (w-d)%2
    row = k,(w-d)//2,d+1
    if old is None:
        if cost_sign(row,1,120000) < 0:
            old = row
            print("start",old)
    elif later(row,old):
        count += 1
        for b,r in bounds.items():
            if b not in seen and cost_sign(old,b,1000*k) >= 0:
                assert cost_sign(old,b,1000*k) > 0
                assert cost_sign(old,1,r) < 0 < cost_sign(old,1,r-1)
                seen.add(b)
                print(b,old,k,count)
        if k > 3046:
            assert cost_sign(old,3075,1000*(k+1)) < 0
        else:
            assert k == 3046 and cost_sign(old,3075,1000*(k+1)) > 0
        if cost_sign(old,1,1000) >= 0:
            last = k
            if k == 3215:
                minimum = old
                assert cost_sign(old,3075,1000*k) > 0
                assert cost_sign(old,3076,1000*(k+1)) > 0
            else:
                assert cost_sign(old,3075,1000*k) < 0
                assert cost_sign(old,3076,1000*(k+1)) < 0
        old = row
assert seen == set(bounds)
assert minimum == (3285,2317,12) and last == 3145
~~~
