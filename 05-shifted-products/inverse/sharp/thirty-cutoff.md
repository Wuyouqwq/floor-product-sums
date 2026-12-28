# The exact upper endpoint of the thirty-family phase

Fix $K=10000$. Let $R_{\rm large}(c)$ count the fewest
[two-multiplicity families](two-multiplicities.md) supplying a
minimizer for every target $`M>C(K)`$. Define $c_{30}$ by the
[explicit crossing at target 211470054](thirtieth.md), so
```math
3.4639896\cdot10^{-6}\lt c_{30}\lt 3.4639897\cdot10^{-6}.
```

**Theorem.** We have
```math
R_{\rm large}(c)=30\quad\Longleftrightarrow\quad 0\lt c\lt c_{30}.
```
In particular $R_{\rm large}(c)=29$ for
$c_{30}\le c\le3.47\cdot10^{-6}$. The same cutoff holds for the
**36-family rule** on all targets, as proved below. Its use at
smaller targets follows from [completeness](../all-targets.md).
The [exact counts below $1/80$](count-below.md) describe the
subsequent changes.

The [34 tests](thirtieth.md) give the lower bounds. We prove that
as soon as their exceptional test changes winner, **the same
family can be omitted simultaneously for every large target**.

## Which prices must be compared?

For $ck\ge6-2\sqrt2$ only the stable lists are needed. For
$c\ge(6-2\sqrt2)/K$ this already handles the entire domain.
Otherwise use the [thirty families](two-multiplicities.md), deleting
the family with fixed pair $`(l_6,l_6)`$ and free values $`Q_6,h_6`$,
where
```math
Q_i=\sqrt{(i-c)/(1-c)},\qquad h_6=Q_5^2/Q_6,\qquad l_6=1/h_6.
```
The only prescribed lists thereby lost are
```math
Y=(Q_6^{[m]},h_6^{[b]},l_6^{[2]}),\qquad b=3,4,5,6,7.
```
Their index is $p=6m+5b+2$ and their score is $B=H_6(p)+2$,
as in [the seven-row formula](../seven-rows.md). In particular
$`r=p\bmod6\in\{1,\ldots,5\}`$ and $b=8-r$. An integer word at $p$
already reaches $B-1$ at strictly smaller cost, so only target
$B$ matters. Take $`C(k)<B\le C(k+1)`$. If a list is needed at
a lower target then the cheaper integer word is a contradiction.
If it can tie at $B$, it suffices to have another witness.

## Bounding the index

Write $\lambda=kc$. For a competing $Y$, its normalized price $T$
is at most $k+1$. By [the selection estimates](switch-small.md),
```math
p/\sqrt6\ge k+(\sqrt6-1)/2-0.001,\qquad
T(0)=(p+2/5)/\sqrt6\gt k+0.887 .
```
Its slope exceeds $`5/12-0.0079>0.408`$. Thus $`\lambda<0.28`$.
For $c\ge c_{30}$ this implies $`k<81000`$. The offset is positive
and $Q_6\ge\sqrt6$, so $`p<\sqrt6(k+1)<210000`$. The preceding
lower bound on $p$ gives $p\ge24490$.

Put $c_-=34639896/10^{13}$. If $Y$ is strictly beaten at $c_-$
by the $k+1$ ones or a list in a smaller row, it stays beaten up
to $ck=6-2\sqrt2$. Indeed the selected smaller-row price is no
larger than the comparison price at $c_-$, and its slope is strictly
smaller. For the reciprocal comparisons below one can also
differentiate directly. With $j=2,3,5$ and $u$ the least index
with $H_j(u)\ge B$, write $u=jN+\ell$. The price
$`NQ_j+\ell/Q_j`$ has derivative in $\lambda$ at most
$`N(j-1)/(2kQ_j(1-c)^2)<0.401`$, using $N\le u/j$ and
$u\le\sqrt j(k+1)+j+1$.

## An integer check

At each such index use the largest admissible $\ell\equiv u\bmod j$
with $\ell(\ell-j)\le u(u-j)-2jB$. The reciprocal vector then scores
at least $B$. The code compares squared normalized prices at $c_-$
by cross multiplication. It runs with the Python standard library.

~~~python
from math import isqrt
from collections import Counter
N,D=34639896,10**13
def C(n):return n*(n-1)//2
def price(d,M):
 n=(1 + isqrt(1+8*(M//d)))//2
 p=d*n + (M - d*C(n)+n-1)//n
 z=(d+isqrt((2*p-d)**2-8*d*M))//2
 ell=z-(z-p)%d
 H=(p-ell)//d
 return (p*D-N*(H+ell))**2,(d*D-N)*(D-N)
out=[];counts=Counter()
for p in range(24490,210001):
 if p%6==0: continue
 t=p//6; r=p%6
 M=6*C(t)+t*r+2
 k=(1+isqrt(8*M-7))//2
 if k<10000:continue
 b=8-r
 m=(p-5*b-2)//6
 P=((m*(6*D-N)+b*(5*D-N))*(5*D-N)+2*(6*D-N)*(D-N))**2
 Q=(5*D-N)**2*(6*D-N)*(D-N)
 if P>Q*(k+1)**2: continue
 for j in (2,3,5):
  x,y=price(j,M)
  if x*Q<P*y:counts[j]+=1; break
 else:out.append((p,k,M))
assert counts=={2:6644,3:77,5:9}
assert out==[(50378,20566,211470054)]
~~~

Every price test succeeds except the one already studied at
$p=50378$. There $Y$ ties the row-2 list at $c_{30}$ and loses
strictly afterwards. Even at equality the row-2 list earns an
extra 210 points. This proves the upper bound of 29 from $c_{30}$
onward and completes the proof.

## Extending the deletion to every smaller target

Let $R_{\rm cand}(c)$ denote the least number of two-multiplicity
families supplying a minimizer of [the candidate problem](one-table.md)
for every target. Then
```math
R_{\rm cand}(c)=36\quad\Longleftrightarrow\quad 0\lt c\lt c_{30}.
```
In fact $R_{\rm cand}(c)=35$ on $`[c_{30},3.47\cdot10^{-6}]`$.
For the lower bounds use the same [finite tests](thirtieth.md),
including the six incompatible small tests. They are exact for
both problems. For the upper bounds it suffices to remove the
same family whenever $c\ge c_{30}$. At $c\ge1/8$ five families
already suffice. Below that threshold the [cover](one-table.md)
only uses this family for the five tails $Y$ above. The initial
rows $k\le11$ do not need it, and the optional replacement of a
row-7 family in that proof is independent of this deletion.

Here is a stronger fact about $Y$. For **every** $`0<c<1/8`$ it is
strictly dominated at every target with $`12\le k<10000`$. Its
actual score is always $B=H_6(p)+2$, since $h_6^2$ scores four,
$`Q_6l_6`$ and $`h_6l_6`$ score one, and $l_6^2$ scores zero.
As soon as $`B>66`$ we have $p\ge30$, so a word at the same index
reaches $B-1$. Any such word of length $n$ has $n\ge m+b$.
The excess of the price of $Y$ over its price, multiplied by
$\sqrt{(1-c)(6-c)}$, is
```math
\frac{2(1-c)}{5-c}+c(n-m-b-2)\gt 0.
```
Thus only target $B$ matters. If $`B>C(10000)`$, the price of $Y$
exceeds 10000 by sampling. Otherwise $`p<24500`$ by the formula for $B$.

In this smaller range run the preceding integer check with the following
changes. The comparison is now at **zero**.

* Set `N,D=0,1` and use `range(18,24501)`.
* Replace the test on $k$ by `if k<12 or k>=10000:continue`.
  After the assignment to $m$ insert `if m<0:continue`.
* After the test against $k+1$ insert `assert m>=4`. On a successful
  comparison to $j$ additionally require `assert j<5 or m>=27`.
* The output is `counts=={2:2212,3:83,5:9}` and
  `out==[(100,40,786)]`.

To see that these comparisons persist, put $`r_j=Q_j'/Q_j`$.
The price $`T=mQ_6+b h_6+2l_6`$ increases since $`h_6'/h_6=2r_5-r_6>0`$
and $`b h_6>2l_6`$. Write $`v=a_5/a_6`$. For the ratio to $Q_j$,
```math
\frac{(T/Q_j)'}{Q_6/Q_j}
  =(r_6-r_j)(m+2/a_5)+(2r_5-r_6-r_j)b v-\frac{8}{(5-c)^2}.
```
For $j=3$, $`r_6-r_3\ge1/12`$ and $`2r_5-r_6-r_3>0.048`$.
Thus the expression is positive for $m\ge4$, using $b\ge3$,
$`v>0.82`$. The same holds for $j=2$. For $j=5$ the expression is
positive if $`m-bv>16(6-c)/(5-c)`$, true for $m\ge27$.
Each reciprocal comparison price divided by $Q_j$ is nonincreasing.

Finally, when $p=100$ use 22 copies of $Q_2$, four of $Q_5$ and
one of $`a_2/Q_5`$. This list scores 786 throughout $`[0,1/1000]`$.
Its increasing price stays below $40.963$ there, whereas
$`T(0)=100.4/\sqrt6>40.988`$. Beyond that interval use 41 ones,
since $`T(1/1000)>41`$. This proves the deletion at all smaller
indices and hence the asserted cutoff for the candidate problem.
The lower bound of 36 before this cutoff holds unconditionally for
the actual optimization problem. No upper bound for a missing
real configuration was assumed in the deletion argument.
