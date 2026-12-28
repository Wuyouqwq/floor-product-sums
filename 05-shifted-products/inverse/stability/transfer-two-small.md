# Transferring square root two in rows 12 to 34

The [row-two transfer theorem](transfer-two.md) holds also for
```math
12\le k\le34,\qquad 0\lt c\le1/8,\qquad ck\le1.91 .
```
In particular, for **any** minimum-sum list, if the ordinary
minimum realization $x$ of all its positive pair scores has
$`E=\sum_i\{\sqrt2 x_i\}<1`$, the shifted list is either made of
$Q_2$ and its reciprocal or is one of the four fixed tails
$`A_3,\ldots,A_6`$ with copies of $Q_2$. No prior assumption on
the number of ordinary entries equal to $\sqrt2$ is needed.

Keep the notation of the linked proof, in particular
$a=\sqrt2$, $q=Q_2$, $t=q/a$, $Y=\sum x_i$,
$p=\sum\lfloor a x_i\rfloor$, $H(p)=\lfloor(p-1)^2/4\rfloor$,
and $\Delta=B-H(p)$ for the **actual** shifted score $B$.
Set $\beta=1-1/t$, $\kappa=(1+1/t)/a$.
We have $`k<Y\le T\le k+1`$ and $T/t\ge Y-\beta W$, where
$W$ is twice the total ordinary weight on edges of demand one.
As in [the small-row estimates](finite-tight.md), §6,
$`\beta<.034`$, $`\beta k<.52`$. Also $`\kappa>1.38`$.

## 1. Nonpositive increment

Suppose $\Delta\le0$. Take $l=1$ for odd $p$ and $l=2$ for
even $p$. Then $(p-l)/2$ copies of $q$ and $l$ reciprocals
score $H(p)$, giving
```math
E\le a\beta(W-\kappa l).                         \tag{1}
```

Let $S$ be the ordinary mass below one. Such entries score
nothing with each other and the remaining entries contribute
at least their mass on the diagonal. Therefore
```math
S^2+Y-S\le Y^2-2B,\qquad 2S\le1+2\sqrt{2k-7/4}.
```
There are at most two exact ones by $`E<1`$, so $W\le2+2S$.
Using (1) gives $`E<.59`$. Now there is at most one exact one,
whence every tight edge of demand one meets a low, and $W\le2S$.
Using (1) again gives $`E<.493`$. For both substitutions take
$\beta\le.034$ and $k=15$ on the right for $k\le15$.
For $k\ge16$ use $\beta\le.52/k$ and evaluate at 16, since
the resulting bounds decrease. Also $`W<Y`$, so $`Y<k+1`$.

The two comparisons for $`E<1/2`$ in
[the row-two proof](transfer-two.md), §1, apply up to the matching
step, since $`t-1<1/28`$, $`(t-1)Y<.95`$ and the odd-label count is
at most $aY$. The remaining case has
$N$ ordinary copies of $a$ and $L$ reciprocals, with surplus
$`m=N(N+L-1)-B<L`$.

For the matching argument it suffices that $`L<N`$ and $N\ge6$.
Indeed $2N+L\le P=\lfloor a(k+1)\rfloor$. If $L\ge N$, put
$h=\lfloor P/3\rfloor$. Then
```math
B\le N(P-N-1)\le h(P-h-1)\le C(k),
```
a contradiction. The last inequality is a direct check on the
23 integers below. Since $`aY=2N+L<3N`$ and $`Y>12`$, we obtain
$N\ge6$. The matching and multiplier argument of
[Part XIII B, §1](../../forward/13-transfer.md) now gives the
reciprocal construction as the unique shifted minimum for
these demands.

## 2. The possible positive increments

The ordinary row-two result and the proof of $`W<3a`$ in §2 of
[the row-two transfer](transfer-two.md) apply unchanged whenever
$`\Delta>0`$. In particular $`Y<k+1`$. Write the minimum ordinary
error for the required increment as $x\sqrt{10}/5-y$.
For $\Delta=1$ the pairs $(x,y)$ are $(17,10),(25,15)$ for
even and odd $p$ respectively. For $\Delta\ge2$ they are
$(30,18),(22,13)$, and $\Delta\le3-(p\bmod2)$.
Thus the necessary condition
```math
p+x\sqrt{10}/5-y\le a(k+1)
```
leaves the following 18 possibilities after imposing
$`C(k)<H(p)+\Delta\le C(k+1)`$.

| $k$ | $p$ | $\Delta$ | $B-C(k)$ in the same order |
|---:|---:|:---|:---|
| 14 | 20 | 2, 3 | 1, 2 |
| 16 | 23 | 1, 2 | 2, 3 |
| 18 | 26 | 1 | 4 |
| 21 | 30 | 1, 2, 3 | 1, 2, 3 |
| 23 | 33 | 1, 2 | 4, 5 |
| 25 | 36 | 1 | 7 |
| 26 | 37 | 2 | 1 |
| 28 | 40 | 1, 2, 3 | 3, 4, 5 |
| 30 | 43 | 1 | 7 |
| 33 | 47 | 1, 2 | 2, 3 |

This integer check produces the table and the check in §1.

~~~python
from math import isqrt
for k in range(12,35):
    N=isqrt(2*(k+1)**2)//3
    assert N*(isqrt(2*(k+1)**2)-N-1)<=k*(k-1)//2
    for p in range(isqrt(2*k*k),isqrt(2*(k+1)**2)+1):
        for h in range(1,4-p%2):
            B=(p-1)**2//4+h
            if not k*(k-1)//2<B<=k*(k+1)//2: continue
            x,y=(((17,10),(25,15)) if h==1 else ((30,18),(22,13)))[p%2]
            A=5*(p-y)
            assert A>=0
            gap=50*(k+1)**2-A*A-10*x*x
            if gap>=0 and gap**2>=40*A*A*x*x:
                print(k,p,h,B-k*(k-1)//2)
~~~

## 3. The first increment

Suppose $\Delta=1$ with odd $p$. In each of the following rows
take $n$ copies of $Q_3$ and $l$ reciprocals. They score
$3C(n)+nl\ge B$. By the reciprocal price bound in
[the small-row estimates](finite-tight.md), §6, and $`W<3a`$,
```math
E\le \frac{a(3n+l)}{\sqrt3}-p+
\beta\left(6+\frac{a(3n+l-7.4l)}{3\sqrt3}\right).
```
The coefficient of $\beta$ is positive. The upper bounds use
$`\beta<.52/k`$.

| $k$ | $n$ | $l$ | $`E<`$ |
|---:|---:|---:|---:|
| 16 | 8 | 5 | .803 |
| 23 | 12 | 5 | .637 |
| 30 | 17 | 2 | .559 |
| 33 | 18 | 4 | .574 |

Each contradicts $`E\ge5\sqrt{10}-15>.811`$.

For even $p$ we claim $`E<.827`$. At $c\le.0269$ use the $A_3$
offer in (4) of the linked row-two proof. Its padding is
nonnegative in all four cases. At $`c>.0269`$ we have
$`\beta>.00684`$. Using $T\le k+1$ gives
```math
E\le a(k+1)-p-\beta(a(k+1)-6).
```
At $k=18,25,28$ this gives respectively $`E<.728,.560,.773`$.
At $k=21$ the gain is one, so use $T\le19+2q$.
The bound then coincides with that at $k=18$ since
$4-30=-26$. This proves the claim.

## 4. The recovered demands

Sections 2 and 3 of [the row-two transfer](transfer-two.md)
now apply without any new interval checks. At the first increment
the only surviving pattern has even parity and gives $A_3$.
The second and third increments give $A_4$ or $A_6$.
All the price and edge formulas for these tails remain valid
through $c=1/8$ by substitution. Except at $k=14$, the number of
twos is at least five by the table. Thus the clique argument in
§4 of that proof applies, even when a single unit is missing
in the six-high case. This proves the stated necessity at every
such minimum, including overachievement.

At $k=14$ the ordinary pattern would have six threes and just
one two in the scaled coordinates $`u_i=a x_i`$. A tight edge
incident to the two must exist. Against a three the product
$`u_i u_j`$ is at least six and the demand is at most three,
forcing exact values 2 and 3 at these endpoints. Of the five
other threes at least four must score five against this exact
three, since only one unit in total can be missing. Each has
scaled value at least $10/3$, contradicting $`E<1`$. Thus this
last case cannot occur.
