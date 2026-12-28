# All nonintegral optimizers from $k=1000$ with a prescribed main block

**Theorem.** Use $N=C(k)+j$, $1\le j\le k$ and $`0<ck<L=6-2\sqrt2`$.
The full [nonintegral selection rule](all-nonintegral.md) holds for
minimizers with $nQ_d\ge\theta k$ whenever $k\ge K$ and $\theta$
is the corresponding entry below. Here $n$ counts all
copies of $Q_d$. The rule includes all ties and allows scores above $N$.

| $K$ | $d=2$ | $d=3$ | $d=5$ | $d=6$ | $d=7$ |
|---:|---:|---:|---:|---:|---:|
| 1000 | .15 | .16 | .22 | .28 | .34 |
| 1500 | .12 | .12 | .15 | .19 | .24 |
| 2000 | .10 | .10 | .12 | .15 | .18 |

We give the changes to [the proof at ten thousand](rescale-upgrade.md),
called the earlier proof. Use its notation $`k<T\le k+1`$, $B\ge N$,
$D=T^2-2B\le3k+1$, $Q=Q_d$, $\gamma=c(d-1)/(d-c)$,
$X=dT/Q=p+A$, $p=dn+P$, $h=\lceil X\rceil-1-p$,
$R=2dB-p(p-d)$ and $`b_i=f(Qy_i)`$. In particular $`h<A\le h+1`$,
every strictly cheaper vector scores below $N$, and
```math
D=\gamma T^2+(d+2A)T/Q-A-A^2/d-R/d. \tag{1}
```
The estimates below use the displayed lower bounds for $\theta$
even if the actual block is larger.

## 1. A smaller correction for low labels

Put $`x_i=(1-c)Qy_i+c`$, $\tau=c/(d-c)$. Keep the earlier $z_i$,
except that for $d\ge3$ and $`0<b_i<d`$ we put
```math
z_i=x_i+\lambda\tau(d-x_i),\qquad
(\lambda_2,\lambda_3,\lambda_5,\lambda_6,\lambda_7)
=(0,.4,.65,.75,.85),\quad\lambda=\lambda_d .
```
Thus in all rows $`z_i=Qy_i`$ at label zero and $`z_i=dy_i/Q`$
at labels at least $d$. For $d=2$ the positive low label uses
$`z_i=Qy_i`$ as before. Write
```math
E=\sum(z_i-b_i),\quad
q=\sum_{0\lt b_i\lt d}\frac{d-b_i}{d-1},\quad
\beta=E-A,\quad U=(1+\lambda)q+E .
```
Then
```math
z_i\ge \max(b_i,dy_i/Q),\qquad df(y_i y_j)\le z_i z_j,\qquad
0\le\beta\le\gamma U . \tag{2}
```
For the new coordinates use $`dy_i/Q=x_i-\tau(d-x_i)`$ and
```math
d((1-c)y_i y_j+c)=x_i x_j+\tau(d-x_i)(d-x_j).
```
On a mixed pair the correction is nonpositive. On two positive
low labels a positive score requires $`x_i x_j\ge d-\tau d^2`$.
Then
```math
\frac{x_i}{d-x_i}+\frac{x_j}{d-x_j}
\ge\frac{2\sqrt{x_i x_j}}{d-\sqrt{x_i x_j}}\ge1/\lambda
```
by AM-GM and $`c<.003172`$. This proves the product bound.
For a zero label use $`z_i=Qy_i`$ and $`z_j\ge dy_j/Q`$.
Finally $`z_i-dy_i/Q\le (1+\lambda)\tau(d-b_i)`$ for a new
coordinate, and at each unchanged low coordinate the difference
is $\gamma z_i$. This proves (2).

## 2. An index bound for $`A>0`$

We have $R\ge0$ and $`0\le h<H=\lceil1.003\sqrt d/\theta\rceil`$.
Indeed the earlier block-to-tail loss proof gives
$`2n\sum(Qy_i-b_i)\le 2k+1.25`$, and $`A\le\sum(Qy_i-b_i)`$.
This argument uses the original losses even where $`z_i>Qy_i`$.

The quadratic estimate (3) of the earlier proof applies with
the following coefficients,
```math
\begin{gathered}
a=2d+3,\quad t=(1+\lambda)a+1,\quad
c_0=\frac{2\gamma\sqrt d((1-\theta)k+1)}{1-\gamma},\\
F=(d+2)^2/4+c_0(1+\lambda),\quad J=F+d-1,\quad
K_1=8(d+2)+aF+c_0,\\
V_h(r)=\frac{1+h+\gamma(1+\lambda)r}{1-\gamma t},\\
E\le V_h(r),\qquad
R-2hP\le W_h(r)=25V_h(r)^2+K_1V_h(r)+Jr-r^2 . \tag{3}
\end{gathered}
```
Here $r$ counts the same good entries, so $q\le r+aE$.
All the remainder and tight-edge estimates there need only (2).
In particular $U\le(1+\lambda)r+tE$ and $2\gamma P\le c_0$.

First exclude $ck\ge2.1$ in row 3 and $ck\ge1.92$ in rows
5, 6, 7 on this branch. For $b=2.1$ or $1.92$ respectively,
substitute $A=h+x$, $`0<x\le1`$, in (1) and use $D\le3k+1$.
This gives
```math
R-2hP\gt h(2\theta k\sqrt{.997d}-d)
+dk\big(b(1-1/d)+\sqrt{.997d}-3\big)-d . \tag{4}
```
The discarded terms are $h^2$ and $`x(2dT/Q-d-x)>0`$.
The maximum of $W_h$ over $r$ is convex in $h$. At both
$h=0,H$, subtracting the first term of (4) from this maximum
gives the following upper bounds using $c=3.172/K$, $k=K$
in (3). The last column is a lower bound on the rest of (4).

| $d$ | 1000 | 1500 | 2000 | lower bound |
|---:|---:|---:|---:|---:|
| 3 | 310 | 470 | 590 | $.38k$ |
| 5 | 780 | 780 | 790 | $3.8k$ |
| 6 | 1060 | 1100 | 1120 | $6.2k$ |
| 7 | 1430 | 1490 | 1520 | $9k$ |

In the remaining range write $b_d=3.172,2.1,1.92,1.92,1.92$
in row order. For $h\ge1$, comparison at $p+h$ gives
```math
(R-2hP)/h\gt 2dn+h-d\ge2\theta k\sqrt{d(1-\gamma)}+1-d .
```
The first three columns below bound $`\max_r W_h(r)/h`$ at
$h=1,H$, hence throughout by convexity. Each is strictly below
the preceding lower bound. The last columns bound $(R-6d)_+/K$ and
$U$ at $h=0$, uniformly over the three choices of $K$.

| $d$ | 1000 | 1500 | 2000 | $`(R-6d)_+/K<`$ | $`U<`$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 414 | 461 | 534 | .128 | 25 |
| 3 | 515 | 609 | 681 | .215 | 46 |
| 5 | 976 | 993 | 999 | .516 | 86 |
| 6 | 1333 | 1366 | 1379 | .734 | 109 |
| 7 | 1771 | 1819 | 1852 | 1.005 | 136 |

To reproduce both tables set $k=K$, $c=b_d/K$ in the second
table, $c=3.172/K$ in the first. These substitutions bound
$\gamma,c_0$ from above. If $V_h(r)=u+vr$ then take
```math
w=1-25v^2,\quad f=25u^2+K_1u,\quad g=50uv+K_1v+J .
```
Use $f+g^2/(4w)$ for the maximum and
$r\le(g+\sqrt{g^2+4fw})/(2w)$ at $h=0$. Thus $h=0$ on the
entire positive branch.

## 3. The integer branch

When $A\le0$, use **exactly** the excesses $v_i$ of Section 2
of the earlier proof, independent of the new $z_i$. Write
$\eta=\sum v_i$, and $l$ for the number of positive low labels.
As there, $-\gamma l\le A\le0$, $(1-\gamma)\eta\le\gamma l$.
The remainder argument is valid since
$`(d-1)/d+1/(4d^2)+\tau d^2<1`$. With
$u=1-2d\gamma/(1-\gamma)$ and at least $r\ge ul$ good lows,
it gives
```math
(1-\gamma(d-1)^2)r^2-(d-1)r\le d(2k+1+.253l),
```
where $`\eta/Q<.003l`$ for $`l>0`$. Applying the positive quadratic
root with $\gamma\le3.172(d-1)/(dk-3.172)$ gives the following
strict bounds in row order,
```math
l/\sqrt k\lt (2.1,2.6,3.5,3.9,4.3),\qquad
\eta\lt (.11,.18,.29,.34,.38).
```
For example divide the inequality by $k$, bound $r/\sqrt k$
below by $u l/\sqrt k$, and use $k=1000$ for the linear terms.
For $`l<10`$ both displayed bounds already hold. For $l\ge10$
the quadratic on the left increases throughout $r\ge ul$.

For $d\ge5$ we can now use $`\eta<.38`$ to obtain $`R<140`$.
In the gain estimate with coordinates $`b_i+v_i`$, two positive
low labels cost at most an additional $\tau(d-1)^2$ by the
identity in Section 1. On all other pairs the usual product
bound holds, using $Qy_i$ for label zero. Use the middle-class
estimate from (8) of the earlier proof with $\eta$ for $E$.
There is no positive middle-middle gain and labels above $d$
have negative coefficients. Retain the remainder saving for the
$r$ good lows to obtain
```math
R\le 1+\frac{(d+.76)^2}{4}l+\gamma(d-1)l^2-r^2+(d-1)r
\le 1+\left(\frac{7.76^2}{4}+6\right)l-(.961^2-.017)l^2\lt 140 .
```
Thus $`A>-.38`$ and (1) imply
```math
(1-1/d)ck\le3.001+.14/d-(d-.76)\sqrt{.997/d}.
```
This improves $\eta$ to $`<.13,.115,.10`$ respectively by
$(1-\gamma)\eta\le\gamma l$.

The split proof in the earlier Section 2 now works in every row.
Indeed $`d\eta+\eta^2+\tau d^2<1`$, and if the sum $W$ of labels
above $d$ is positive then $W\ge d+1$ and
$`W\eta+\eta^2/2<W/(d+1)`$. These are the two numerical tests
needed there, including $`(d+\eta)\eta<1`$. Hence every entry
already has its integer-profile value and the full integer
tie rule at index $p$ holds. We also have $h=-1$.

## 4. The positive branch and a stronger row-2 comparison

Now $`0<A\le1`$, $`H_d(p)<N`$ and $R\ge2d$. The fixed-tail
comparisons of [explicit continuation, Section 1](../stability/explicit-continuation.md)
used in the earlier proof remain valid for $`c<.003172`$.
In that proof the error for a product at most 6 is now below
$.06$ by the same monomial bounds. Also $`a_2<2.004`$,
$`0<a_2-2<a_2/a_3`$ and the high and low multiplicity tests
are unchanged. All our block counts exceed 90.

For $d=2$ the argument in the earlier Section 3 gives $`E<1`$.
Use $`U<25`$, $`R<268`$ and $`\lfloor p/2\rfloor>700`$ in the
comparison at $p+1$, since $p=X-A\ge 2T/Q-1$.

For $d\ge3$ we have $`ck<2.1`$. We can use
```math
D\le\gamma_2 T^2+4T/Q_2-7.5. \tag{5}
```
Indeed let $v=\lceil2T/Q_2\rceil-1$. If $2T/Q_2-v\ge.98$,
the cheaper row-2 construction at $v$ gains at least 2 over
$H_2(v)$, by $`A_4,A_6`$. Their scaled offsets are at most
$`6\sqrt{10}-18+2.86c<.98`$ by differentiation of the formulas
in the earlier Section 4. Otherwise $`v>2T/Q_2-1+.02`$,
so $v(v-2)/4$ already exceeds the value at $2T/Q_2-1$
by more than 2. Strict comparison proves (5).

Write $u_d=\sqrt{2d}-d/2$. From (1) and (5),
```math
E\le u_d+4c+\beta-\frac{(\gamma-\gamma_2)QT}{2}
 +\frac{Q}{2dT}(R-6d).
```
In this expression $`(\gamma-\gamma_2)QT/2\ge ck(d-2)/(4\sqrt d)>4c+2\beta`$ by the last column of
Section 2. Hence we may use
```math
E\le u_d+\frac{1.002}{2\sqrt d\,k}(R-6d)_+. \tag{6}
```
We may even replace $R$ on the right by $R-2\beta P$,
since $`P\le p<dT/Q`$. Do this first for $d=3$. Here
$`E\le1+\gamma U<1.065`$, so the proof of (3), keeping
$2\beta P$ separate, gives
```math
R-2\beta P\le25E^2+96.25E+8.25^2/4\lt 149 .
```
In particular $`E<1`$. For $d=5,6,7$ use the $(R-6d)_+/K$ bounds in
Section 2 directly in (6).

The next table starts with the resulting bounds $`E<e`$.
Use (8) of the earlier proof for $R$ and the count $b$ of
entries of labels $1,\ldots,d-1$ (and also $d+1$ when $`e>1/2`$).
Use (6) again in the last column.

| $d$ | $e$ | $`R<`$ | $b\le$ | next $`E<`$ |
|---:|---:|---:|---:|---:|
| 2 | 1 | 38 | 14 | 1 |
| 3 | 1 | 77 | 20 | .97 |
| 5 | .78 | 166 | 30 | .70 |
| 6 | .615 | 203 | 32 | .50 |
| 6 | .50 | 139 | 25 | .4852 |
| 7 | .433 | 196 | 29 | .28 |

## 5. Ordinary bounds before the final local tests

The ordinary score with divisor $d$ on the $z_i$ and $n$ entries
$d$ is at least $B$ by (2), with integer sum $p$. Merge ordinary
tail pairs of product below $d$ until no such pair remains.
Write $R'$ for $2d$ times this score minus $p(p-d)$ after merging,
so $R\le R'$. Neither $p$ nor $E$ changes. We show
```math
R'\lt 21,\ 47,\ 41,\ 66\qquad(d=3,5,6,7)
```
respectively. Substitution in (6) then gives
```math
E\lt .951,\quad 2/3,\quad 7/15,\quad 1/4
```
respectively, as needed for the earlier ordinary tests.

**Row 3.** In the first check of
[the ordinary row-3 proof](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md)
replace $A$ by $9933=\lceil.97\cdot10240\rceil$.
The four counts are $(3664,853,2135,0)$. The same proof
therefore bounds $S_A+2CX$ by 18 for $`E<.97`$, with the
notation of its inequality (1). The bracket for $b\ge5$ is at most
```math
b(4.94-b)+2(1-\sqrt{.03(b+1)})_+^2,
```
negative for $b\ge6$ and below $.364$ for $b=5$. At most six
entries of class 5 have fractional part above $.15$. Between
any two of the remaining $g$ entries the ordinary gain is $-1$
since $`5.15^2<27`$. Retain this saving in the large-entry bound
to obtain $`R'<18+.364(6+g)-g(g-1)<21`$.

**Row 5.** Use the notation and integer-part classes of
[the ordinary row-5 proof](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md)
at $e=.70$. Here $i\le1$, $ij=0$, $j\le2$ by merging
and $`3\sqrt5-6>.70`$. Allow $i$ and $k=h+v$ simultaneously.
In the remainder bound (2) there, drop $iu$. Every other term
is still valid. In particular a larger class-2 fractional part
of at least $\sqrt5-2$ leaves less than $.5$ on any disjoint
pair. After reserving $3/7$ for three high entries of class 3,
the remaining $.70-3/7$ is less than both $2\sqrt{10}-6$
and $1/3$.

To justify the omission of all labels at least 8, use the
large-entry inequality (1) of the ordinary row-3 proof with
divisor 5 and small part through label 7. Its proof works
unchanged since a positive gain against class 5 is at least 5.
Each large bracket is at most $`b(5+2e-b)<0`$ by
$`(b+1)(1-e)>1`$. The small part plus $2CX$ is bounded by
the row-5 expression $A$ with the adjusted remainder,
since class 5 has no positive gain against labels through 7
by $`7e<5`$. The coefficient of class 7 is negative.
The maximum is $`32703/700<47`$. Here and below the small
integer loops are provided together in Section 6.

**Rows 6 and 7.** Use the bounds $P,Q(\lambda)$ and the
notation of [the ordinary last two rows](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md).
The new cutoffs $.4852,.28$ are below $6\sqrt2-8,1/3$
respectively. Thus the possible carry types and the restrictions
on classes 1 and 2 are unchanged. For row 7 allow arbitrarily
many class-4 endpoints of $(4,5)$ carries. Inequality $`(*)`$
still holds since both cutoffs are below $1/2$. The small-label
sum $B_S$ after merging is bounded by the original one,
at most $5\cdot25,6\cdot29$ respectively by Section 4.
In row 6 extend the $7/15$ bounds linearly to obtain
```math
R'\le107/3+2(.4852-7/15)(125-7)+.4852^2\lt 41 .
```
In row 7 without a $(4,5)$ carry use
$`R'\le31+2(.28-.25)(174-8)+.28^2<42`$.

With such a carry put $`x=a_4,y=a_5`$, both at least 1.
Then $a_1=0$ and allow $xy$ carries. We have
$2F\le2(.28-.2)=.16$ in $`(*)`$. The terms of $P+.16 B_S$
in $x,y$ alone are
```math
14.64x+14.8y-2x^2-4y^2+2xy\le61.741.
```
The remaining contributions are at most $2.32$ for class 2,
$`\max_t(2.48t-2t^2)<.77`$ for class 3 and zero for class 6,
using the cross terms with at least one each of 4 and 5.
Adding $.28^2$ proves the last bound.

## 6. Cost corrections for positive offsets

Let $\Delta=B-H_d(p)$ and $\varepsilon$ be the ordinary minimum
offset for this residue and increment. As in the earlier proof
$`\varepsilon>0`$ by strict comparison, excluding row 7. The
ordinary tables bound $R$ by $12,12,36,33$ respectively for
$d=2,3,5,6$. We need bounds on the original $U$, before merging.

* In row 2 let $x$ count entries of label 1. At most one pair
  among them can reach product 2, since two disjoint pairs need
  total error above 1, and at a common endpoint of error $u$
  each partner needs at least $`(1-u)/(1+u)>(1-u)/2`$.
  In the proof of the earlier (8) use just these pair savings
  and the count 14 of Section 4. Thus
  $R\le7+3\cdot14-x(x-1)+4$, so $x\le7$ and $`U<8`$.
* In row 3 no pair of label 1 reaches product 3. We get
  $R\le9+6.25\cdot20-x(x-1)$, so $x\le11$, $q\le15.5$
  and $`U<22.7`$.
* In row 6 we have $q\le25$ and $`U<44.25`$.
* In row 5 we show $4q\le27$, giving $`U<11.81`$.
  The count bound (8) of the earlier proof at $e=2/3$
  gives $x+y+z+w\le26$ for the counts of labels $1,2,3,4$.
  As in Section 5 bound the ordinary score, now before merging.
  Drop labels at least 8 by the same bracket, and label 7 by its
  negative coefficient. For class 6 the coefficient is 2.
  At most four entries have fractional part at least $1/6$.
  Between any two of the other $m$ entries the gain is $-1$.
  Thus class 6 and the square error cost at most
  $`2(4+m)-m(m-1)+4/9<11`$.

  Among labels below 5 the pairs that can carry are
  $(1,4),(2,2),(2,4),(3,3)$. At most two entries of label 1
  can carry against a 4, and at most one entry of label 2 can
  carry against a 4. Indeed choosing a smallest endpoint error
  $f$ among three or two such entries would give respectively
  $`(1+f)(4+2/3-3f)<5`$ or $`(2+f)(4+2/3-2f)<10`$.
  For pairs within classes 2 and 3 omit up to two and four
  exceptional entries respectively, those with fractional part
  at least $\sqrt5-2$ or $\sqrt{10}-3$. Keep the ordinary
  remainders of every guaranteed noncarrying pair. The second
  loop below gives the stated bound using $R\ge10$.

Here is complete integer code for the two row-5 maxima. In
the first loop it suffices to cap $v,l,m$ by $4,9,6$ since
the separate negative quadratic terms make all further
increments negative. The other ranges follow from the reserved
fractional parts. The second loop uses the upper bound on
$3R$ obtained above.

~~~python
from itertools import product

def pairs(n):
    return n*(n-1)

best = 0
for i,j,h,v,l,x,m in product(range(2), range(3), range(5),
                             range(5), range(10), range(5), range(7)):
    if i*j or 30*(3*(j == 2)+h)+35*x >= 147:
        continue
    t = h+v
    r = (4*pairs(v)+pairs(l)+pairs(m)+2*j*t+4*t*l
         +6*l*(j == 2)+8*h*v*(h == 4)+6*v*m*(h == 3))
    n = [0,i,j,t,l,0,x+m]
    score = 343+140*sum(n[a]*a*(32-5*a) for a in range(7))
    best = max(best, score-700*r-600*h-1400*x)
assert best == 32703

best = 0
for x in range(27):
    for y in range(27-x):
        for z in range(27-x-y):
            for w in range(27-x-y-z):
                u, v = max(y-2,0), max(z-4,0)
                loss = (pairs(x)+4*pairs(u)+4*pairs(v)+pairs(w)
                        +4*x*y+6*x*z+8*max(x-2,0)*w
                        +2*y*z+6*max(y-1,0)*w+4*z*w)
                if 33+16*x+26*y+30*z+28*w-3*loss >= 30:
                    best = max(best, 4*x+3*y+2*z+w)
assert best == 27
~~~

Use the [seven-row tail](../seven-rows.md) $Y$ at this ordinary
minimum and its scaled offset $\varepsilon_Y(c)$ as in the
earlier (9). Then
```math
E-\varepsilon\le\gamma U+\varepsilon_Y(c)-\varepsilon .
```
The following bounds are inclusive on the left and strict on
the right.

| row | $\varepsilon\ge$ | $`ck<`$ | $`E-\varepsilon<\zeta`$ |
|---|---:|---:|---:|
| 2 | .75 | 1.09 | .008 |
| 3, first | .5 | 1.08 | .017 |
| 3, second | .899 | .37 | .0065 |
| 5 | .25 | .70 | .007 |
| 6 | .4 | .30 | .012 |

For reproduction put $g=(d-1)/(d-.003172)$,
$v=\sqrt{(1-.003172g)/d}$. From (1) and $A\ge\varepsilon-\gamma U$,
```math
ck(1-1/d-2vgU/1000)
\le 3+(2.5+R/d)/1000-(d+2\varepsilon)v .
```
Use the unrounded quotient for the last column, with
$\gamma U\le g(ck)U/1000$. By the formulas in the earlier
Section 4, the derivative of the scaled offset is at most
$2.86$ in row 2, at most 2 for $G$ and nonpositive otherwise.

## 7. Retaining every equality case

We specify the changes to Sections 4 to 6 of the earlier proof.
In each case the larger neighborhood still leads to the same
ordinary core and the same permitted reverse splits.

* In the [row-2 program](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md)
  replace the first-point cutoffs $752,812$ by $762,822$.
  The first run gives 2090 initial patterns and 38324 interval
  nodes, with the same two surviving patterns. This covers
  both first offsets plus $.008$. The hand proof still uses
  $`E<.92`$ here. For the other two offsets use $`E<1`$ as before.
* In the enlarged row-3 boundary check of the earlier Section 4
  replace $100$ by $200$ in the expression for $A$. It still
  gives $(537,25,25,10)$. At this endpoint the large bracket
  for $b\ge6$ is below $-11.7$ and the small bound is below
  $17.14$, enough for the exclusion. This covers $1/2+.017$.
  The second point already uses the earlier check.
* The row-5 checks at $22/84,43/84$ and $1/2,2/3$ still
  cover the respective rational and irrational offsets plus
  $.007$. In row 6 use $.412$ in the no-$(2,5)$-carry test.
  The bound is $`28+.18(452/15-28)+.412^2<29`$.

Consequently the same ideal values $v_I$ can be assigned to
merged groups of sums $T_I$. Here are upper bounds on the
individual errors $`|T_I-v_I|`$.

| pattern | error below |
|---|---:|
| 2 | .033 |
| 3, first | .071 |
| 3, second | .0391 |
| 5 | .029 |
| 6 | .024 |

Indeed use $4\zeta$ for the $\sqrt{10}$ cliques,
$6\zeta$ for $G$ and $b\zeta/(b-a-\varepsilon-\zeta)$
for a rational carry $(a,b)$ as in the earlier proof.
For restoring deleted even labels in row 2 the largest current
fractional part is below $.30$. At $h=1,2$ all restoration
floors still vanish, and for $h\ge3$ their sum is below
$h/(1-.016)$, so the loss still exceeds one unit.

For projection the error of a product remains below 1.
In row 3 every ideal is at most 5, giving the bound
$`10(.071)+.071^2<1`$. Elsewhere use $`14(.033)+.033^2<1`$.
The gap to the next strictly larger multiple of $d$ is unchanged.
After projection the same ordinary equality patterns therefore
apply, including the one possible deficiency on six highs.

For clarity, the bounds on the largest group fractional part
and largest group sum after this classification can be taken as
```math
(.30,3.2),\quad(.52,3.1),\quad(.46,4.3),\quad
(.53,5.1),\quad(.43,6.1)
```
in the order of the last table. In the rational first point
of row 3 the low fractional part is at most $`E<.517`$.
All these products are below $d$, excluding label-zero children.
Every entry of the earlier reverse-split table still has the
same upper sum of floors on substituting the respective error
from the last table for $.026$. In particular for $G$ the
potential child of label 2 from a class-3 group gives
$`(2+.0391)(\sqrt2+.0391)<3`$ against the first group.
Thus only the same two rational lows can split. The shifted
mass comparisons and uniqueness from the earlier Section 6
give exactly the prescribed tails, with the margins verified
at the start of Section 4 here.

## 8. The two indices

We have $`X>p-1`$. The bound on the increment from the earlier
Section 7 is below $n$, so $`p_d-1\le p\le p_d`$. At a single
index the integer test takes precedence and the fixed offsets
stay strictly ordered. Indeed their changes are below $.032$
by the same formulas, and the gaps at zero within a cell are
above $.10$ by direct substitution.

Consider an integer minimizer at $p$ when a fixed tail qualifies
at $p-1$. In rows 5 and 6 the earlier scaled offsets are below
$.66$ and $.41$ respectively, whereas $`p-X\le\gamma l<.13`$
by Section 3. There is no fixed tail in row 7.

In rows 2 and 3 let $\nu$ be the sum of labels below $d$.
Replacing a main by $d$ unit labels saves mass and loses
$\nu$ points. Hence $`B<N+\nu\le H_d(p-1)+3+\nu`$.
Substituting this into (1), with $A\ge-\gamma l$,
$p=dT/Q-A$ and $\nu\le(d-1)l$, gives
```math
\gamma k(1-2l/(Qk))
\le3.001-(d+2)/Q+(9+2(d-1)l)/k .
```
At $`l/\sqrt k<2.1,2.6`$ respectively and $`c<.003172`$,
this gives $`\gamma k<.35,.51`$. Thus $`p-X<.0233,.042`$
respectively. In row 2 we now also have $`ck<.70`$,
so even the largest scaled tail offset is below
$`6\sqrt{10}-18+2.86(.70)/1000<.976`$.
In row 3 it is below $.91$. This proves that a qualifying
earlier index always takes precedence.

Finally the converse count estimates of the earlier proof
still give main mass above $k-1-(9\sqrt k+199)/\sqrt d$,
which exceeds $.34k$ for $k\ge1000$. The rule with all
candidates of minimum mass retained is therefore exact.
