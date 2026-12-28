# Nonintegral blocks from $k=200$

**Theorem.** Let $`C(k)<N\le C(k+1)`$, $`0<ck\le1.91`$, and
consider any minimum-sum vector scoring at least $N$ in normalized
units. Suppose its $n$ exact copies of $Q=Q_d$ have mass at least
$\theta k$, where $k\ge K$ and $\theta$ is taken from this table.

| $K$ | $d=2$ | $d=3$ | $d=5$ | $d=6$ | $d=7$ |
|---:|---:|---:|---:|---:|---:|
| 200 | .15 | .16 | .21 | .26 | .35 |
| 300 | .12 | .11 | .15 | .18 | .24 |
| 400 | .10 | .10 | .12 | .15 | .19 |

Up to permutation and zeros the vector is an integer-label
profile or one of the fixed tails with padding in row $d$ of
[the full candidate table](../sharp/one-table.md). This includes
all ties and vectors scoring above $N$. No ordering of competing
profiles at different indices is assumed.

Use the notation and the rescaled coordinates of
[the proof from one thousand, Section 1](rescale-refined.md),
called the preceding proof. Use also the
[proof from ten thousand](rescale-upgrade.md) for its remainder
and projection arguments. Throughout,
```math
\begin{gathered}
k\lt T\le k+1,\quad B\ge N,\quad D=T^2-2B\le3k+1,\quad
\gamma=c(d-1)/(d-c),\quad\tau=c/(d-c),\\
X=dT/Q=p+A,\quad p=dn+P,\quad P=\sum b_i,\quad
h=\lceil X\rceil-1-p,\quad h\lt A\le h+1,\\
R=2dB-p(p-d),\qquad
D=\gamma T^2+(d+2A)T/Q-A-A^2/d-R/d. \tag{1}
\end{gathered}
```
The tail labels are $`b_i=f(Qy_i)`$. With $`e_i=z_i-b_i`$,
$E=\sum e_i$, $`q=\sum_{0<b_i<d}(d-b_i)/(d-1)`$,
$\lambda=0,.4,.65,.75,.85$ respectively and
$U=(1+\lambda)q+E$, we have
```math
z_i\ge\max(b_i,dy_i/Q),\quad df(y_i y_j)\le z_i z_j,\quad
A=E-\beta,\quad0\le\beta\le\gamma U. \tag{2}
```
The same proof applies since $2\sqrt{d-\tau d^2}/ (d-\sqrt{d-\tau d^2})\ge1/\lambda$ for $d\ge3$ even at
$c=.00955$. A strictly cheaper list always scores below $N$.

## 1. Integer profiles when $A\le0$

Let $l$ count positive low labels $`0<b_i<d`$. Use the excesses
$v_i$ of [the direct splitting argument](rescale-upgrade.md),
so $`v_i=(1-c)Qy_i+c-b_i`$ on these $l$ entries and $`v_i=e_i`$
otherwise. Put $\eta=\sum v_i$. Then
```math
-\gamma l\le A\le0,\qquad (1-\gamma)\eta\le\gamma l .
```
At least $r\ge l-2d\eta$ low entries have $v_i\le1/(2d)$.
They give the same remainder estimate, since
$`(d-1)/d+1/(4d^2)+\tau d^2<1`$. Class zero has total mass
at most $\eta/Q\le.01l$, so
```math
(1-\gamma(d-1)^2)r^2-(d-1)r\le d(2k+1+.26l).
```
Set $g=.00955(d-1)/(d-.00955)$ and $w=l/\sqrt k$.
Using $r\ge (1-2dg/(1-g))l$ and the positive quadratic root
gives the following strict bounds in row order,
```math
w\lt (2.11,2.70,3.91,4.64,5.53),\qquad
\eta\le\gamma l/(1-\gamma)\lt e=(.15,.25,.43,.53,.65).
```
For the first bound divide by $k$ and use $k=200$ in the
linear and constant terms. For the second use
$\gamma\le1.91(d-1)/((d-.00955)k)$.

We retain the dependence on $l$ in the score estimate. As in
the preceding Section 3, use the coordinates $`b_i+v_i`$, paying
at most $\gamma(d-1)l^2$ for low-low corrections. There is no
positive middle-middle gain. For $d\le5$ all labels above $d$
have negative coefficients. For $d=6,7$ the only potentially
positive large class is $d+1$. We first give the extra estimate
needed for this class. Its coefficient is at most
$(d+1)(2e-1)$. A pair in that class has no carry when both
errors are below $.25$, since $`(d+1)/2+.25^2<d-1`$.
At most two entries exceed or equal $.25$. Thus its total
contribution after retaining the mutual remainders is at most
```math
\max_{m\ge0}\big((d+1)(2e-1)(m+2)-m(m-1)\big)\lt 8 .
```
Now $`2\eta+\eta^2<2`$ and $`r^2\ge l^2-4de\,l`$. We obtain
```math
R\le 10+F l-(1-g(d-1))l^2,\qquad
F=(d+2e)^2/4+d-1+4de .
```
Using $A\ge-\gamma l$ in (1) and $`d+2A>0`$ yields
```math
\eta\le
\frac{w\left(3.005-\sqrt{d(1-g)}
 +(.05+Fw/\sqrt{200}-(1-g(d-1))w^2)/d\right)}
 {(1-g)(\sqrt{200}-2w/\sqrt d)} . \tag{3}
```
The numerator after clearing the denominator is cubic. For the
five rows its quotient is below $.125$ throughout the indicated
intervals. One may check by subtracting $.125$ times the
denominator and evaluating at zero and the positive root of
the derivative. Repeat once for $d=7$ with $e=.125$ in $F$,
now dropping the extra 8. This gives $`\eta<.06`$ in row 7.
Thus $`d\eta+\eta^2+\tau d^2<1`$ and
$`\eta+\eta^2/(2(d+1))<1/(d+1)`$. The direct splitting argument
applies in full. Strict comparison forces every tail entry
already to equal $a_b/Q$ with $`1\le b<d`$.

## 2. A weighted multiplier estimate

Suppose $`A>0`$. Then $h\ge0$, $`B>H_d(p+h)`$ and $`R>0`$.
The original block-to-tail losses give
$A\le(2k+1.25)/(2n)\le1.01\sqrt d/\theta$.
Write $`m=\max(d,\max_i b_i)`$ and $Z=(1+\tau)(m+1)$.
All $z_i\le Z$, since for $b_i\ge d$ we have
$`z_i=(1+\tau)((1-c)Qy_i+c)-d\tau`$.

Let $I$ denote tail class $d$ and put $`E_I=\sum_{i\in I}e_i`$.
For each $i\in I$ every positive tight neighbor is in the tail
and scores more than $b_j$ against $i$. Hence
$`d\le d e_j+z_j e_i`$. Multiply this inequality by the edge
multiplier with vertex sums $y_i$ and sum over $i\in I$,
using both incidences for edges inside $I$. Since
$`y_i=Qz_i/d`$ on $I$ and $`y_j\le Qz_j/d`$ elsewhere, we get
```math
d|I|+E_I\le\sum_j z_j e_j+
             \frac Zd\sum_{i\in I}z_i e_i .                 \tag{4}
```
This retains the diagonal terms from expanding the score.

Here is a common bound for the next two sections. Choose
$0\le u\le1$, $H\ge0$, $C_0\ge0$ with
```math
2(E-H-u)P\le C_0 U .
```
Write $`w_b=(1+\lambda)(d-b)_+/(d-1)`$ and
$`F_b=b(d+2u-b)+C_0w_b`$. Use only positive labels $b\ne d$
with $`F_b>0`$ in the following maxima. For $\delta_{ab}=d-(ab\bmod d)$
and $`s_{ab}=aF_b+bF_a`$, put
```math
\begin{aligned}
L_0&=.01+\max_{a,b}
 \frac{s_{ab}+\sqrt{s_{ab}^2+4\delta_{ab}F_aF_b}}{2\delta_{ab}},\\
t&=1+\max_b L_0w_b/F_b,\qquad
J=\max_b F_b+\begin{cases}5&d=6,\\1&d\ne6,\end{cases}\\
v&=2u(1+\tau)(1+1.01/d),\\
\mathcal P&=\{(2,L_0+C_0),\
(2+v^2/4,v(d+2u+1)+.02+C_0)\}.
\end{aligned}
```
Call an entry among these labels good when $`e_i\le F_{b_i}/L_0`$,
and let $r$ count them. Then
```math
U\le(1+\lambda)r+tE,\qquad
R-2HP\le Jr-r^2+\max_{(a,b)\in\mathcal P}(aE^2+bE).          \tag{5}
```
Indeed on good pairs $`z_i z_j-b_i b_j<\delta_{b_i b_j}`$,
so we save at least $r(r-1)$ in ordered remainders for primes,
or $r^2-5r$ for $d=6$ by the earlier remainder argument.
The other positive coefficients cost at most $`L_0(E-E_I)`$.
The bound on $U$ follows in the same way.

For the class-$d$ term use (4). The expansion by (2) includes
$`E^2-\sum e_i^2-2\sum b_i e_i`$. On adding $`2ud|I|`$ the part
$`2u\sum z_j e_j`$ is absorbed at cost at most an extra $E^2$.
The rest costs at most $v(m+1)E_I$, as $`z_i<d+1.01`$ on $I$.
Retain $-m(m-d-2u)_+$ if $`m>d+2u`$. This gives
```math
v(m+1)E_I-m(m-d-2u)_+
\le v(d+2u+1)E_I+v^2E_I^2/4.
```
Maximize the convex expression in $E_I$ at $0,E$. This proves
(5), with $.02 E$ to spare. In all calculations an upper bound
for $\tau$ may be used in $v$.

## 3. The index on the positive branch

Write $s=ck$. On a cell $`s_-\le s\le s_+`$ take
```math
c_* =s_+/K,\quad
\gamma_*=\frac{c_*(d-1)}{d-c_*},\quad
Q_*=\sqrt{\frac d{1-\gamma_*}},\quad
C_0=2\gamma_*Q_*((1-\theta)K+1).
```
Then $C_0\ge2\gamma P$ by $P\le Q((1-\theta)k+1)$.
Choose
```math
u=\max\left(0,\min\left(
1,\ \frac{(3+1/K)Q_*-d-(d-1)s_-/\sqrt d}{2},
\ \sqrt2 Q_*-\frac d2-\frac{(d-2)s_-}{4\sqrt d}\right)\right).
```
Put $x=A-h$ and $H=h+(x-u)_+$. Then $`E\le H+u+\gamma_*U`$,
so (5) applies. If $h\ge1$,
```math
\frac{R-2HP}{H}\ge 2dn-2d\ge 2\theta Kd/Q_*-2d .             \tag{6}
```
For $x\le u$ this follows from $`B>H_d(p+h)`$. Otherwise use
$D\le3k+1$ or $`D\le\gamma_2T^2+4T/Q_2`$ according to the
smaller expression defining $u$. The latter comparison uses
row 2 at $\lceil2T/Q_2\rceil-1$. Since
$(\gamma-\gamma_2)QT/2\ge (d-2)s/(4\sqrt d)$, (1) gives
$R\ge2XH-dA-A^2$. Subtracting $2HP$ gives
$2dnH+H^2-dH-du-u^2$, sufficient as $H\ge1$.

Here are strict upper bounds on the left side of (6) from (5),
all below the corresponding lower bounds. The last columns use
$h=0$, $u=1$, $H=0$ on the single cell $`[0,1.91]`$.

| $d$ | 200 | 300 | 400 | $`R<`$ at $h=0$ | $`E<`$ at $h=0$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 69 | 78 | 88 | 36 | 1.08 |
| 3 | 92 | 92 | 92 | 82 | 1.21 |
| 5 | 166 | 165 | 165 | 226 | 1.55 |
| 6 | 230 | 237 | 239 | 396 | 1.80 |
| 7 | 304 | 306 | 307 | 521 | 2.20 |

For reproduction take the four cells with endpoints
$0,.5,1,1.5,1.91$ for the first three columns. In (5) use
$`\tau=c_* /(d-c_*)`$ in $v$ and substitute
```math
E\le\frac{u+H+\gamma_*(1+\lambda)r}{1-\gamma_*t}.
```
For each $(a,b)\in\mathcal P$ the resulting quadratic is
$f+g r-wr^2$ with $`w>0`$. Its maximum $f+g^2/(4w)$ divided
by $H$ is convex, so check $H=1,1.01\sqrt d/\theta$.
At $h=0$ use the same maximum without division and the positive
root for $r$ to bound $E$. Thus $h=0$ throughout, $`0<A\le1`$
and $R\ge2d$. In row 2 the same roots give $`U<15`$.
If $E\ge1$, at $p+1$ take the smallest number of unit labels
strictly above $U$ and of the correct parity, at most 17.
The scaled cost is strictly below $X$, and
$`H_2(p+1)-H_2(p)>130>(17^2+36)/4`$, a contradiction.
Hence $`E<1`$ in row 2.

## 4. A first range for the other rows

We use
```math
D\le\gamma_2T^2+4T/Q_2-8+7.5s.                              \tag{7}
```
For $s\ge.6$ use the baseline bound with constant $-3.5$.
Otherwise $c\le.003$. Put $v=\lceil2T/Q_2\rceil-1$.
If $2T/Q_2-v\ge.983$, the strictly cheaper construction at
$v$ gains 3 for even $v$ and 2 for odd $v$ by $`A_6,A_4`$,
whose offsets are below $.983$ as in the preceding Section 4.
Since $H_2(v)-v(v-2)/4$ is $1/4$ for odd $v$, both cases
give the constant $-8$. Otherwise $v(v-2)/4$ improves on
the value at $2T/Q_2-1$ by more than $2.25$ since $`T>200`$,
again sufficient by strict comparison.

Set
```math
u_d=\sqrt{2d}-d/2,\quad
\kappa=(d-2)/(4\sqrt d),\quad
C=1.005/(2\sqrt d),\quad \chi=(d-1)/(d-.00955).
```
Since $2Q/Q_2\le\sqrt{2d}+c$, (1) and (7) give
```math
E\le u_d-\kappa s+c+\gamma U+
\frac{Q}{2dT}\big(R-d(8-A-A^2/d)+7.5ds\big).               \tag{8}
```
We show $`E<u`$ for the values in the next table.
Assume $E\ge u$ and apply (5) with $H=E-u$, $C_0=0$.
Since $1-QP/(dT)\ge nQ/T\ge.99\theta$,
```math
u+.99\theta(E-u)\le u_d-\kappa s+
\frac{(1+7.5dC)s+C\max(0,B_*)}{200},                       \tag{9}
```
where, with $`Y=2.01\sqrt d\,\chi s`$,
```math
B_*=\max_{(a,b)\in\mathcal P}(aE^2+bE)-6d+
YtE+(J+Y(1+\lambda))^2/4.
```
Indeed $QY/(2dT)\ge\gamma$ and $Q/(2dT)\le C/k$.
The last square maximizes the quadratic in $r$.
The right side of (9) is separately convex in $E,s$.
The next four columns bound it from above at the corners
$E=u,E_{\max}$ and $s=0,1.91$, with $E_{\max}$ from Section 3.
Each column is below the left side even for the smallest
$\theta$ across the three bands. Use $\tau=.00955/(d-.00955)$
in $v$ throughout.

| $d$ | $u$ | $u,0$ | $u,1.91$ | $E_{\max},0$ | $E_{\max},1.91$ | $`U<`$ |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 1 | .992 | .914 | 1.003 | .943 | 27 |
| 5 | .73 | .724 | .409 | .794 | .619 | 41 |
| 6 | .56 | .552 | .147 | .658 | .487 | 48 |
| 7 | .32 | .299 | $-.22$ | .535 | .581 | 45 |

This proves $`E<u`$. For the last column apply (5) again with
$H=C_0=0$ and $E$ bounded by $u$. Use $R\ge0$ and the positive
quadratic root for $r$. These bounds give
$`1+7.5dC+\chi U<200\kappa`$. Hence (8) simplifies to
```math
E\le u_d+\frac C{200}\big(R-d(8-E-E^2/d)\big)_+.            \tag{10}
```

## 5. Reaching the ordinary tables

As in Section 5 of the preceding proof, use the ordinary score
of the $z_i$ with divisor $d$, merge pairs of product below $d$
and write $R'$ for the resulting analogue of $R$. Then
$R\le R'$ and $R'$ lies in one of the classes $r(d-r)$
modulo $2d$.

**Row 3.** In [the ordinary row-3 proof](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md)
use the first test with arguments $(4,20,1,18)$. It gives
$(3664,1112,3760,0)$. The prefix and deletion arguments
there use $`E<1`$, so $`S_A+2CX<18`$ in its notation.
In its inequality (1) every large bracket is at most twice
that entry's fractional part since $b\ge5$. Thus $`R'<20`$.

**Row 5.** Use [the ordinary classes](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md)
and the argument from the preceding Section 5 first with
$e=.73$, then with $e=.68$. Use the large-entry bracket
starting at label 7, leaving labels through 6 in the small
part. It is negative there because $`7>5+2e`$ and
$`8(1-e)>1`$. Class 5 has no positive gain within the small part
since $`6e<5`$. For the remainder estimate use the following changes.

* A class 1 cannot coexist with class 2. If class 1 occurs,
  no class-3 entry may have fractional part at least $1/7$,
  since $`(1+.73-1/7)(3+1/7)<5`$. With both classes 1 and 3
  present no class-6 fractional part can reach $1/6$, since
  the first pair requires at least $2/3$.
* Allow $j\le3$ entries of class 2. Three cost at least
  $`3\sqrt5-6>.708`$, precluding either high subclass and
  the cutoff $.68$. Each class 2 then leaves at least
  $2\sqrt5-4$ on the other two, so no pair with a 4 can
  carry. For $j=2$ the original saving on the smaller 2
  still holds as $`.73-(\sqrt5-2)<1/2`$.
* Allow $h\le5$ in the high subclass of 3. After reserving
  $3/7$ for other entries we have less than $.302$, below
  both $2\sqrt{10}-6$ and $1/3$. Thus the $4hv$ saving
  applies for $h\ge4$, and for $h=5$ the high-high pairs
  also have remainder at least 4. Drop the term $iu$.

The integer check below gives $`R'\le3164903/70000<46`$
at the first cutoff, hence $R\le44$. By (10) this gives
$`E<.672<.68`$. At the second cutoff $`R'\le2831568/70000<41`$,
so $R\le40$. Equation (10) with $`E<.68`$ now gives
$`E<.66662<2/3`$.

**Rows 6 and 7.** Use [the ordinary last two rows](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md)
with $e=.56,.32$. The bound $`(*)`$ in that proof still
holds, with an additional $.84$ on the right for row 6.
In row 6 the gains between class 6 and labels through 10
are nonpositive by $`10e<6`$. For $b\ge11$ the bound
$`2e(b+e)/(1-e)<b(b-6-2e)`$ pays for class-6 gains.
Label 7 costs at most $.84$ per copy before the saving
of its self-pair remainders. These are at least 1 by
$`7e+e^2/4<6`$, leaving at most $.84$ overall. In row 7
the original proof of $`(*)`$ uses only $`e<1/2`$.

In both rows $`a_1,a_2\le1`$ after merging.
For row 6 the presence of label 1 precludes 2 and 3,
and permits carries against 4 and 5, requiring $.5$ and
$.2$ respectively. Without label 1 a $(2,5)$ carry costs
at least $.4$. The only additional possible carry is
$(4,4)$, costing more than $.485$. These edges cannot be
disjoint or form a triangle since $`3(\sqrt{18}-4)>.56`$.
There are at most $a_4-1$ such edges when present, and
there can be no other type of carry. Even a $(1,4)$ carry
sharing an endpoint needs at least $6/4.56-1$ on class 1.
For row 7 label 1 precludes 2 through 5. In the $(4,5)$
case no two carrying edges can be disjoint, so at most
$`\max(a_4,a_5)`$ carry. All other restrictions are unchanged.

The check gives $`R'<42,46`$ for rows 6 and 7 respectively.
Hence (10) yields $E\le u_d$ in both, as it also does for
row 3. This proves all the required ordinary ranges.

The loops below use only integer arithmetic. In row 5 keep
the caps on $v,l,m$ from the preceding proof, since even at
$.73$ each separate quadratic decreases beyond the cap.
In the last rows the coefficient of $a_x$ other than
the diagonal $-(x^2\bmod d)a_x^2$ is at most
$x(d-x)+(x^2\bmod d)+2ex+2d\le25(x^2\bmod d)$
for $`3\le x<d`$. Thus reducing a count above 12 to 12
cannot hurt the upper bound. For a maximum of linear
terms apply this argument separately to each choice.

~~~python
from itertools import product

def pairs(n):
    return n*(n-1)

def five(e):
    # e is one hundred times the cutoff, return 70000 times the bound.
    best = 0
    for i,j,h,v,l,x,m in product(range(2), range(4), range(6),
                                 range(5), range(10), range(5), range(7)):
        k = h+v
        if i*j or (i and (h or (v and x))):
            continue
        if j == 3 and (h or x or e == 68):
            continue
        if 600*(3*(j == 2)+h)+700*x >= 42*e:
            continue
        r = (4*pairs(v)+pairs(l)+pairs(m)+2*j*k+4*k*l
             +6*l*(j == 2)+18*l*(j == 3)+8*h*v*(h >= 4)
             +4*pairs(h)*(h == 5)+6*v*m*(h == 3))
        n = [0,i,j,k,l,0,x+m]
        z = 7*e*e+700*sum(n[b]*b*(500+2*e-100*b) for b in range(7))
        best = max(best, z-70000*r-60000*h-140000*x)
    return best

def last(d):
    # Scale e and u by 600 and the result by 600 squared.
    best = 0
    e = 336 if d == 6 else 192
    for z in product(range(2), range(2), *([range(13)]*(d-3))):
        a = (0,)+z
        if a[1] and any(a[2:4 if d == 6 else 6]):
            continue
        B = sum(i*a[i] for i in range(d))
        P = sum(a[i]*(i*(d-i)-(a[i]-1)*(i*i%d))
                for i in range(d))
        P -= 2*sum(a[i]*a[j]*(i*j%d)
                   for i in range(d) for j in range(i))
        cases = [(0,0)]
        if a[1]:
            cases.append((600//(d-1),a[d-1]))
            if d == 6 and a[4]:
                cases.append((300,a[4]+a[5]))
        if d == 6:
            if a[2]:
                cases.append((240,a[5]))
            if a[4] >= 2:
                cases.append((291,a[4]-1))
        if d == 7 and a[4] and a[5]:
            cases.append((120,max(a[4],a[5])))
        for u,n in cases:
            val = (P+2*d*n)*360000+1200*(e-u)*max(0,B-d-1)
            best = max(best,val+e*e+302400*(d == 6))
    return best

assert (five(73),five(68)) == (3164903,2831568)
assert (last(6),last(7)) == (14815296,16280064)
~~~

## 6. Corrections before merging

We have reached the ordinary local ranges. As in the preceding
proof let $\Delta=B-H_d(p)$ and use the ordinary minimum offset
$\varepsilon$ for this increment and residue. An ordinary zero
offset gives a strictly cheaper integer list, excluding row 7.
All patterns fit since $p=dT/Q-A$ and $`T>200`$.
The ordinary tables bound $R$ by $12,12,36,33$ in rows 2, 3, 5, 6.
Use the original labels before merging in this section.
Section 6 of the preceding proof gives $`U<8`$ in row 2 and
$`U<11.81`$ in row 5. The count bounds used there follow from
the ordinary ranges alone.

**Row 3.** Let $x,y,z$ count labels $1,2,4$ respectively.
Their sum is at most 20 by the earlier count estimate (8).
In its proof retain the following guaranteed remainders
instead of the good-pair saving. There is no carry within
class 1. At most two entries of class 1 carry against class 2,
since $`(1+f)(2+.95-3f)<3`$ for a smallest participating
fractional part $f$ among three. Within class 2 at most one
pair carries. Two would have to intersect, and
$`(2+f)(2+.95-2f)<6`$ at the smaller partner error.
In class 4 at most eight errors exceed $.11$, and
$`4.11^2<18`$. Hence
```math
R\le15+4x+6y+4z-x(x-1)-y(y-1)-4(x-2)_+y
 -(z-8)_+(z-9)_+ ,
```
where 15 includes 6 for the possible carry within class 2.
This gives $q\le9$ and $`U<13.555`$.

For later use if $`E<.59`$, drop labels at least 5 by the
ordinary large-entry bracket, and omit class 3 since it has
no positive gain against labels through 4. There is no
class-2 self carry, at most one class-1 endpoint carrying
against class 2 by $`(1+f)(2+.59-2f)<3`$, and at most two
class-4 errors reach $.24$. Thus the same estimate works
with first four terms $.36+3.18x+4.36y+.72z$, and with
1 and 2 in place of the two exceptional counts 2 and 8.
It gives $q\le3.5$ and $`U<5.49`$.

**Row 6.** The number of low labels is at most 25 by the
earlier count estimate (8) at $7/15$. Apply inequality $`(*)`$
of the ordinary row-6 proof before merging. Bound its
$2F(B_S-7)$ term by $2(7/15)B_S$. On the small labels allow
both kinds of carry, with at most two class-1 and one class-2
participating endpoints. For the smallest such error $f$
among three or two endpoints use respectively
$`(1+f)(5+7/15-3f)<6`$ and $`(2+f)(5+7/15-2f)<12`$.
Since $R\ge29$ this gives $5q\le31$, so $`U<11.32`$.

~~~python
from itertools import product

def pairs(n):
    return n*(n-1)

for small in (False,True):
    best = 0
    for x,y,z in product(range(21), repeat=3):
        if x+y+z > 20:
            continue
        if small:
            v = 36+318*x+436*y+72*z
            a,b = 1,2
        else:
            v = 1500+400*x+600*y+400*z
            a,b = 2,8
        v -= 100*(pairs(x)+pairs(y)+4*max(0,x-a)*y
                  +pairs(max(0,z-b)))
        if v >= 600:
            best = max(best,2*x+y)
    assert best == (7 if small else 18)

def tuples(n,t):
    if t == 0:
        yield ()
    else:
        for i in range(n+1):
            for z in tuples(n-i,t-1):
                yield (i,)+z

best = 0
for z in tuples(25,5):
    a = (0,)+z
    S = sum(a[i]*(i*(104-15*i)-15*(a[i]-1)*(i*i%6))
            for i in range(6))
    S -= 30*sum(a[i]*a[j]*(i*j%6)
                for i in range(6) for j in range(i))
    S += 180*a[5]*(min(2,a[1])+min(1,a[2]))
    if S+15 >= 15*29:
        best = max(best,sum((6-i)*a[i] for i in range(1,6)))
assert best == 31
~~~

The [seven-row tails](../seven-rows.md) still attain their
indicated scores throughout $c\le.00955$. Indeed all nonintegral
products in [the explicit comparison](../stability/explicit-continuation.md)
for these rows are at most $3\sqrt2$ with gap greater than $.12$.
The change in the floor argument at such a product $v$ is bounded
using
```math
(1-c)^3v+c\le \text{argument}\le v/(1-c)^2+c ,
```
and is below $.12$. Integral products deform exactly. The strict
multiplier and derivative tests there still hold, since
$`a_2<2.01`$, $`0<a_2-2<a_2/a_3`$ and $h_d^2\ge(d-1)^2/d$.
Here $n\ge18$ suffices for the two redundant-count exchanges.

Use the preceding proof's estimate
$E-\varepsilon\le\gamma U+\varepsilon_Y(c)-\varepsilon$,
where $Y$ is the corresponding shifted tail. Its scaled
offset has derivative at most $2.87$ in row 2, at most 2 for
$G$ and nonpositive otherwise, by the explicit formulas.
The bounds below are strict in the last two columns.

| row | $\varepsilon\ge$ | $`U<`$ | $`ck<`$ | $`E-\varepsilon<\zeta`$ |
|---|---:|---:|---:|---:|
| 2 | .75 | 8 | 1.217 | .042 |
| 3, first | .5 | 13.555 | 1.19 | .054 |
| 3, first again | .5 | 5.49 | 1.132 | .021 |
| 3, second | .899 | 13.555 | .442 | .025 |
| 5, first | .25 | 11.81 | .79 | .038 |
| 5, irrational | .4868 | 11.81 | .512 | .025 |
| 5, rational second | .5 | 11.81 | .496 | .0236 |
| 6 | .4 | 11.32 | .346 | .017 |

For reproduction put $v=\sqrt{(1-.00955\chi)/d}$. Use
```math
ck(1-1/d-2v\chi U/200)
\le3+(2.5+R/d)/200-(d+2\varepsilon)v
```
from (1), and the unrounded quotient in the last column.
The first estimate for the rational point of row 3 gives
$`E<.554`$, justifying the second application.

## 7. Local reductions and equalities

Merge the ordinary tail, then make the same deletions as in
Sections 5 and 6 of [the proof from ten thousand](rescale-upgrade.md).
We give all changes to the reduction and projection. Integer
labels on merged groups are sums of the original labels because
$`E<1`$. The total fractional part on deleted entries is at most
$\zeta$, since each reduced core still needs the ordinary minimum.
In row 3 use the ordinary criterion $6\Delta+r(3-r)$ as there.

### Row 2

In [the ordinary program](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md)
replace $752,812$ by $795,855$ respectively in the first check.
It gives 2090 initial patterns and 59696 interval nodes.
The surviving patterns are $(3^5),(1,3^3),(1,1,3)$.
The two cutoffs cover the first offsets plus $.042$.
For the second offsets keep the original check through $`E<1`$.

On the usual cores put $z=\sqrt{10}$. The earlier high-sum
argument bounds each high by $z\pm.168$ and the possible
low by $4/z\pm.084$. Thus every fractional part is below $.35$.
Restoring even labels $2j+u$ in reverse order, $u\le.042$,
only class 2 can return. Indeed class zero could not have
paired with the core. For $j=1,2$ the restoration floors
$`\lfloor j\{T_i\}+uT_i/2\rfloor`$ vanish since $`T_i<3.331`$.
For $j\ge3$ the sum of these floors is below $j/(1-.084)$,
so subtracting $j(j-1)$ loses at least 2. Induction now applies.
Rounding the groups to their ideals loses no score, since
```math
3.331^2\lt 12,\quad3.331\cdot1.35\lt 6,\quad
3.331\cdot2.042\lt 8,\quad2.042^2\lt 6,\quad2.042\cdot1.35\lt 4 .
```
No zero child can occur by $`.35\cdot3.331<2`$ and the positive
edge condition. A split $2=1+1$ loses one against every high
by $`1.042\cdot3.331<4`$. Thus the usual cores give the same
shifted lists, including the six-high case with a possible
one-unit deficiency.

For the additional core $(1,1,3)$ the two lows must have
product at least 2. Their sum is at most $2.855$, so each
is below $1.625$. The core needs fractional sum at least
$2\sqrt2-2$, leaving less than $.027$ for the high excess
and all deletions. The argument for restoring $2j+u$ still
excludes $j\ge3$. For $j=2$ at most one unit is gained
against both lows together, since $`2(.855)+.027(2.855)/2<2`$,
and none elsewhere. Even a loss of one is impossible as
the core scores at most $1+2+2=5=H_2(5)+1$. For $j=1$
all restoration floors vanish. Again only class 2 can return.
No zero child can occur since $`.625\cdot3.027<2`$.
The high cannot split into positive labels of product below 2,
and $2=1+1$ loses against the high. Each low is therefore
a single original entry and their actual mutual score is 1.

In scaled cost the excess over $p$ is at least
$`4/Q_2+2a_3/a_2-5`$. Its difference from the $A_5$ offset at
zero is $`13+2\sqrt2-5\sqrt{10}>.017`$. The difference has
derivative above $-2.62$ for $c\le.00609$ by differentiating
the two formulas. Since $`c<1.217/200`$, the $A_5$ construction
is strictly cheaper at the same index and reaches the score.
This excludes the additional core.

### Rows 3, 5 and 6

* For the first point of row 3 use the preceding boundary
  check with $A=5633$ in place of $5120+200$. The counts
  are $(537,25,25,10)$. Its endpoint is below $.551$.
  The large bracket at $b\ge6$ is below $-11.38$, and the
  small part is below $`18-2(.95-.551)<17.21`$ for $C\ge1$,
  zero for $C=0$. Thus all labels are at most 5 and the
  surviving $(1,2)$ and $(1,2,2)$ force a $(1,2)$ carry.
  For $G$ use the unchanged second-point reduction.
* In [the row-5 program](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md)
  use the scaled cutoffs $25,44$ for $K=1,2$, with the
  intersecting-edge test through 44. This is allowed since
  $`44/84<4/7`$. The two maxima of $A$ are
  $161737/7056,15619/441$. The large-label bound at 8 is
  below $10K$ in each case, and the excess over $10K$
  before that saving is below 16. The four original loop
  cutoffs each save at least 20 here. The counts passing
  the first tests are 33 and 97. The surviving labels are
  exactly those of the
  [ordinary endpoint check](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md).
  The second cutoff exceeds both $.5+.0236$ and
  $3(\sqrt{10}-3)+.025$. Keep the third test unchanged.
  As before, the extra $(2,4^4,7)$ cannot reach its target
  without a $(2,4)$ carry. With such a carry the projection
  below gives at most $`44+5<52`$, excluding it.
* In row 6 use $e=.417$ in the no-$(2,5)$-carry test of
  the earlier proof. The upper bound
  $`28+.255(452/15-28)+.417^2<29`$ forces the required carry.
  The label cutoff 7 is unchanged.

For projection to the ideal group values, the error bounds
are $.088$ for rational row 3, $.10$ for irrational row 5,
$.066$ for rational row 5 and $.033$ for row 6.
Use $4\zeta$ for the $\sqrt{10}$ cliques and
$b\zeta/(b-a-\varepsilon-\zeta)$ for a rational carry $(a,b)$,
as in the earlier proof. If the second row-5 check leaves
a rational core at an irrational minimum, its carry already
uses $.5$, so the excess over this core's threshold is below
$.0236$ as well.

For rational rows the errors on products are below 1 using
$`10(.088)+.088^2<1`$ for row 3 and
$`14(.066)+.066^2<1`$ for rows 5 and 6. For the irrational
row-5 cores the possible ideals are $\sqrt{10},2,5$.
The next strictly larger multiple of 5 is more than 3 above
every product involving $\sqrt{10}$, and the integer groups
have errors at most $.025$. For $G$ use the weighted
triangles of the earlier proof. The four errors are bounded
by $.025$ times $2,3,3,6$ respectively. All deleted labels
are 3, with error at most $.025$. The gap to the next
strictly larger multiple of 3 is at least $1.5$ on distinct
group pairs, exceeding $(2\cdot4.25+.15)\cdot.15$.
Thus projection preserves every score requirement.

At the projected rational pattern $(5/2,4^a)$ in row 5
also allow $a=3,6$ when checking residues 4 and 1.
These can occur in the enlarged check at the smaller
irrational minimum. They give exactly $\Delta=2$, as do
the other second-point patterns. In every case all pairs
of groups must now realize their projected scores. For rows
3 and 6 and the other row-5 points this is the ordinary
equality argument in the earlier proof.

To pass to individual entries, the products of the largest
group fractional part with the largest group sum are bounded
by
```math
.521\cdot3.09,\quad .465\cdot4.4,\quad
.263\cdot5.025,\quad .524\cdot5.066,\quad .417\cdot6.033
```
for rational row 3, $G$, irrational and rational row 5,
and row 6 respectively. Each is below $d$, excluding class
zero in the original vector. In the reverse-split table of
the earlier proof use the new error bounds for the parent
and the partner in place of $.026$. The upper sums are
unchanged. In particular for $G$ the split of class 3
has largest child at most $2.025$ against a partner of
size at most $\sqrt2+.05$, with product below 3. For the
irrational row-5 split of class 3, the smaller child contributes
zero by $`1.263\cdot3.263<5`$. Thus only the usual splits
of a rational two-unit low are possible.

The shifted mass comparisons and strict convexity of
[the nonintegral classification, Section 4](all-nonintegral.md)
now apply. In particular the only possible extra row-5 forms
would be $`D_3,D_6`$ at the smaller irrational minimum.
Their offsets are at least $.5-3.1c$ by the rational formulas,
while $E_{3,t}$ costs at most $3(\sqrt{10}-3)$ above the
index. Since here $`ck<.512`$ and $k\ge200$, the latter
choice is strictly cheaper. This removes the two extra
multiplicities and proves the theorem.
