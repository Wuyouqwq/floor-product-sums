# The sharp error in the minimum sum from six pairs

For $0\le c\lt1$ and integer $M\ge1$, write $S_c(M)$ for the least
sum reaching $M$ and $U_c(M)$ for the minimum using only one of the
[six reference pairs](six-pairs.md). Normalize the excess sum by
```math
E_c(M)=\frac{U_c(M)-S_c(M)}{\sqrt{1-c}}.
```

**Uniform bound.** The best constant at zero shift continues to hold
over the entire parameter plane.
```math
\boxed{0\le E_c(M)\lt\sqrt2-\frac{\sqrt5}2=0.29617957\ldots .}
\tag{1}
```
Even restricting to positive rational shifts the constant cannot
be decreased.

**Sharp dependence on scale.** Let $k$ be given by
$C(k)\lt M\le C(k+1)$, $C(k)=k(k-1)/2$. For any choice of shifts
$c_M$ with $k c_M\to\lambda\in[0,\infty)$,
```math
\boxed{\limsup_{M\to\infty} E_{c_M}(M)
=\min\{3/2,\sqrt2+\lambda/4\}
-\min\{\sqrt5/2+2\lambda/5,\ 13/\sqrt5-9/2\}.}
\tag{2}
```
The two corners occur at $6-4\sqrt2=0.34314575\ldots$ and
$\frac52(13/\sqrt5-9/2-\sqrt5/2)=0.48935688\ldots$.
The first switches the limiting constraint on the pairs. The second
switches the examples attaining the bound, from $M=5C(n)+1$ to
$M=C(k)+1$. Beyond the second corner the limit superior is
$6-13/\sqrt5=0.18622325\ldots$. This also holds if $c_M\to0$ and
$k c_M\to\infty$.

For one fixed positive $c$, the eventual worst error in an entire
triangular interval is
$1-\min(1,h_1(c))$, in the notation of the
[stable formula](stable-formula.md). In particular it is zero for
$c\ge1/5$. For how often a given error occurs, see
[the two scales in the distribution](pair-frequencies.md).

## 1. Which prices matter?

Use the [all-target classification](all-targets.md) and normalized
coordinates $V_d=\sqrt{(d-c)/(1-c)}$. Put $v=V_2$ and $z=\sqrt{2M}$.
We have
```math
V_d^2=(d-1)v^2-(d-2),\qquad
\frac{U_c(M)}{\sqrt{1-c}}\le
\min\{k+1,\ (q/2)v\},\qquad q=1+\lceil2\sqrt M\rceil .
\tag{3}
```
The second bound uses the first feasible pair index in row 2.
In particular $(q/2)\sqrt2\le\sqrt2+\sqrt{2M-3/2}$ since
$(q-2)^2\le4M-3$ by squares modulo four.

A winning constant list gives no error. A stable tail gives at most
$6-13/\sqrt5$ since both first offsets are increasing, their smaller
value at zero is $13/\sqrt5-5$, and the second jump is later.
For a digit winner at index $p$ with $H_d(p)\ge M$, the pair
at the same index loses at most three units of length by
[the length formula](by-length.md#5-a-shortcut-for-the-19-integer-families).
This gives zero error for $d=2,3$ and at most
$3c/\sqrt{(1-c)(d-c)}$ otherwise. For $M\ge144$ such a nonpair
winner requires $c\lt1/8$ by [the moderate range](nearcritical/line-ties.md),
so this bound is below $0.19$.

It remains to consider the corrections at
$M=H_d(p)+h$, $1\le h\le3$, including the digit cases above their
pair maximum. Set aside $M\lt144$ and $M=213$ for Section 3.
Let $W(v)$ denote the normalized price of the selected construction
as a function of $v$, with its counts held fixed.
At zero shift the [ordinary offset estimate](../../01-bounds/error-distribution.md#5-the-sharp-constant-for-the-upper-bound-error)
gives
```math
W(\sqrt2)\gt\sqrt5/2+\sqrt{2M-3/2}. \tag{4}
```
That estimate applies row by row to the offered prices, even when
they lose at zero. For clarity, the ordinary numerators in the
[table of offsets](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)
are $p+\delta$. Put $u=p/\sqrt d-\sqrt d/2$,
$w=\sqrt d/2+\delta/\sqrt d-\sqrt5/2$. Then
$W(\sqrt2)-\sqrt5/2=u+w$ and
$2M-3/2=u^2+2h-3/2-(r-d/2)^2/d$ at $r=p\bmod d$.
Here $u\gt16$ for $M\ge144$ and the offsets give respectively
$w\gt1/30,1/10,1/4$ for $h=1,2,3$ except at $d=5,r=0,h=1$.
There $w=0$ but $2h-3/2-(r-d/2)^2/d=-3/4$.
For the row 4 corrections one may equivalently use row 1 with
offsets $2/3,5/6$.

## 2. A slope comparison with row 2

For each remaining selected construction we claim
```math
W'(v)\ge q/2,\qquad 2\le v^2\le15/7 . \tag{5}
```
This is the range through $c=1/8$. Hence the difference between
the row 2 upper bound and the winning price cannot increase.
Combining (3)–(5) proves (1) for these targets.

For row 2 the mixed cost is $mv+bV_5+e v^2/V_5$ with $b\ge3$,
$e\le1$ and $q=2m+3b+e+1$. Since $V_5'\ge2$ and $v^2/V_5$
is increasing, the assertion follows.

For $d\ge3$ we prove the common estimate
```math
W'(v)\ge(p/d-2)V_d'(v).
\tag{6}
```
Here
```math
V_d'(v)\ge(d-1)\sqrt{15/(8d-1)},\qquad
p/d\ge1/2+\sqrt{2(M-3)/d}
```
by $M\le (2p-d)^2/(8d)+3$ and the choice of index.
Thus (6) proves (5) since for each $3\le d\le7$
```math
(\sqrt{2(M-3)/d}-3/2)(d-1)\sqrt{15/(8d-1)}
\ge 1+\sqrt M\ge q/2 .
```
The first inequality holds at $M=144$ by squaring and afterwards
by comparing derivatives.

To check (6), write $f_i=(i-c)/\sqrt{(1-c)(d-c)}$ for a normalized
digit. As a function of $V=V_d$,
```math
f_i=\frac{(i-1)V+(d-i)/V}{d-1},\qquad
\frac{df_i}{dV}\ge\frac id-\frac{2(d-i)}{d(d-1)} .
```

* A digit winner above $H_d(p)$ has $d\ge5$ and length $N$ with
  $dN-p\le3d+1$ by the short-word rule. Thus the subtracted term
  summed over all digits is at most $2(3d+1)/(d(d-1))\le2$.
* In a reciprocal tail let $s$ highs have value $f_{d-1}$ and $h$
  lows have its reciprocal. Since $f_{d-1}^2\ge(d-1)^2/d$, the loss
  in derivative relative to its index weight divided by $d$ is at most
  $((d-1)s+h)/d-(s-hd/(d-1)^2)(d-2-1/d)/(d-1)$.
  This increases in $s,h$. Substitution of the respective upper
  pairs $(4,1),(5,2),(7,2),(7,2)$ for $d=3,4,5,6$ gives at most 2.
* For the mixed correction in row 5 the nonmain part is
  $s v+e v^2/V_5$, $s\le4,e\le1$. Since $V_5'\le4\sqrt{2/5}$,
  the loss is at most $(3s+2e)/5-s/(4\sqrt{2/5})\lt2$.
* In the triangular correction $G$, $V=V_3$. The fixed tail is
  $v/V+2V/v+vV$. The first two terms together increase since
  $V/v$ increases from a value above 1. The last term contributes
  at least $v$ to the derivative with respect to $V$, against
  index weight $9/3=3$.

## 3. The bounded initial check

Use the monotonicity of $S_c(M)/\sqrt{1-c}$ in $c$, which follows
immediately from its normalized demand thresholds. For a fixed pair
the normalized price $nV_d+m/V_d$ is convex in $V_d$, so its maximum
on a closed shift interval is at an endpoint. The following integer
check uses the left-endpoint pair on the whole interval and bisects
only when needed. The constant-list bound handles the part from
$1/3$ onwards. Run beside [compact.py](compact.py).

~~~python
from compact import index, pair_minimum, solve
from fractions import Fraction as Q
from math import isqrt
D=10**8
def low(x):
    return isqrt(D*D*x.numerator//x.denominator)
def S(M,c):
    return sum(low(z/(1-c)) for z in solve(M,c).cost)
def U(d,n,m,c):
    return low((n*(d-c)+m*(1-c))**2/((d-c)*(1-c)))+1
def check(M,l,r):
    global count,deep
    count+=1
    deep=max(deep,l.denominator,r.denominator)
    w=S(M,l)
    if index(1,M)*D-w<296*D//1000:return
    _,d,n,m=pair_minimum(M,l)
    if max(U(d,n,m,v) for v in (l,r))-w<296*D//1000:return
    assert r-l>Q(1,10**7)
    check(M,l,(l+r)/2)
    check(M,(l+r)/2,r)
count=deep=0
for M in [*range(1,144),213]:
    check(M,Q(0),Q(1,3))
    assert index(1,M)*D-S(M,Q(1,3))<296*D//1000
print(count,deep)
~~~

The check visits 288 intervals and needs no shift denominator above
24. Its strict bound $0.296$ suffices.

## 4. The two corners in the limiting error

Suppose $kc\to\lambda\lt\infty$ and let $z=\sqrt{2M}$. By (3),
```math
U_c(M)/\sqrt{1-c}\le z+\min(3/2,\sqrt2+\lambda/4)+o(1).
```
When the error does not tend to zero along a subsequence we can
pass to a further subsequence with a fixed type of correction.
For a correction at $M=H_d(p)+h$ with bounded positive $h$ and
zero-shift price $(p+\delta)/\sqrt d$, expansion gives
```math
W(v)=z+\sqrt d/2+\delta/\sqrt d+\alpha_d\lambda+o(1),
\qquad\alpha_d=(d-1)/(2d).
```
Indeed the main count is $p/d+O(1)$ and only boundedly many
other entries occur. The least intercepts from the offset table are

| Label | Least intercept above $z$ | Slope |
|---:|---|---:|
| stable | $13/\sqrt5-9/2$ | 0 |
| 2 | $(17\sqrt{10}/5-9)/\sqrt2$ | $1/4$ |
| 3 | $2/\sqrt3$ | $1/3$ |
| 4 | $7/6$ | $3/8$ |
| 5 | $\sqrt5/2$ | $2/5$ |
| 6 | $\sqrt6/2$ | $5/12$ |
| 7 | $\sqrt7/2$ | $3/7$ |

The lower envelope uses only 5 and the stable line. Indeed all
other lines are higher at zero and at the crossing of these two,
and have positive slope afterwards. This proves the upper bound
in (2).

For equality take the sequence of targets $M=5C(n)+1$. The
list with digit tail `23` and $n-1$ mains realizes the row 5 line.
In its own reference pair the necessary index is $5n+1$, giving
intercept $\sqrt5/2+1/\sqrt5$, above $3/2$. For the other labels
$i$ the pair intercepts range densely and jointly over
```math
[\sqrt i/2,\ \sqrt i/2+1/\sqrt i],
```
before adding $\alpha_i\lambda$. Indeed
$q_i=\lceil\sqrt{2iM}+i/2\rceil$ and the phases have steps
$\sqrt{5i}$, rationally independent together with 1.
The pair length differs from $q_i/i$ by $O(\sqrt k)$, which
changes these expansions by only $o(1)$.
Take phases approaching the upper endpoints from within. The
smallest upper endpoint after shifting is exactly
$\min(3/2,\sqrt2+\lambda/4)$.

For the stable line use $M=C(k)+1$ and the stable tail consisting
of two $s_5$ and $u_{5,3}$ with $k-5$ copies of $s_1$. The pair
in row 1 gives intercept $3/2$. Use the same argument for the
other rows with steps $\sqrt i$. Each construction gives a lower
bound for the error and the better one attains (2). In particular
taking $c_M=1/M^2$ for $M\ge2$ proves sharpness of (1) with
positive rational shifts.

Finally if $c\to0$ with $kc\to\infty$, each normalized pair
price in row $d\ge2$ is
$z+O(1)+(\alpha_d+o(1))kc$ by the length estimate just used.
Only row 1 can minimize for large $M$. For a fixed positive shift
the leading coefficient of $z$ in the other rows is
$V_d/\sqrt d\gt1$, with the same conclusion. In both cases the
[stable formula](stable-formula.md) is valid and its first gain
gives the claimed worst error.
