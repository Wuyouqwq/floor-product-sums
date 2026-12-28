# The ninth family and the ties at 125

Let $1/20\le c\le1/8$. Use normalized budgets, ignore zeros and
permutations, and write
```math
C(k)=\binom{k}{2},\qquad a_d=\frac{d-c}{1-c},\qquad
a=a_2,\quad b=a_3=2a-1,\quad s=\sqrt a,\quad q=\sqrt b,\quad h=a/q.
```
The price of a target $M$ is the minimum sum of a list scoring at
least $M$. Write $R_d(m,t)$ for $m$ entries $`Q_d=\sqrt{a_d}`$ and
$t$ entries $1/Q_d$, with price $`L_d(m,t)=mQ_d+t/Q_d`$.

We use the reduction to candidate lists proved in the
[coverage theorem](thirteen.md). Specifically, for $M=C(k)+j$, $k\ge12$ and
$1\le j\le k$, the ordinary choices are $k+1$ ones, two $s$ with
$k-2$ ones, and $R_d(m,t)$ for $d=2,3$. The additional lists needed
for inverse equality are treated below. The price comparisons and
family counts here depend on this reduction, in particular on the
exhaustion of minimizers at 93.

## 1. Two rows

A reciprocal list scores $dC(m)+mt$. For $k=14,16$ the following
table gives every ordinary reciprocal choice with positive gain over
$C(k)$ and price at most $k+1$ somewhere in the interval.

| $k$ | $d$ | $(m,t)$ | Score |
|---:|---:|:---:|---:|
| 14 | 2 | $(8,5)$ | 96 |
| 14 | 2 | $(9,3)$ | 99 |
| 14 | 3 | $(8,1)$ | 92 |
| 16 | 2 | $(11,1)$ | 121 |
| 16 | 3 | $(8,5)$ | 124 |
| 16 | 3 | $(9,2)$ | 126 |

Indeed, let $A=a_d(1/20)$, equal to $39/19$ or $59/19$.
If $t\ge mA$, AM–GM gives $m^2A\le mt\le(k+1)^2/4$, whence
$`dC(m)+mt<3(k+1)^2/8<C(k)`$. Otherwise the price increases with $c$.
Thus for $1\le m\le k$ one need only test
```math
t_0=\max\left(0,1+\left\lfloor\frac{C(k)-dC(m)}{m}\right\rfloor\right),
\qquad (mA+t_0)^2\le A(k+1)^2 .
```
The displayed pairs are the passing $(m,t_0)$, and each fails at
$t_0+1$. The offer with two $s$ and ones has gain one.

### Target 93

The extra list and its price are
```math
X=(q^{[6]},h^{[3]},1/h),\qquad W=6q+3h+1/h .
```
Here $qh=a$, $`1<h^2<a`$ and $`1<q/h<a`$, so $X$ scores
$45+36+6+3+3=93$. Since
$`L_2(9,3)-L_2(8,5)=(a-2)/s>0`$, the price of 93 is exactly
```math
\min\{W,L_2(8,5),15\}.
```
Define $c_{93}$ by the zero of
```math
a^2b\big(W^2-L_2(8,5)^2\big)
=(15a^2-4a-1)^2-ab(8a+5)^2
=97a^4-216a^3+16a^2+33a+1 .
```
The derivative in $a$ is $`a^2(388a-648)+32a+33>0`$ for $a\ge2$.
Substitution at the two endpoints gives
$`0.0620047014<c_{93}<0.0620047015`$. The root is irrational by
the rational root theorem in $a$. Also $`L_2(8,5)<15`$ at $c=1/16$.
Consequently $X$ is uniquely forced for $`c<c_{93}`$. At $c=c_{93}$
both $X$ and $R_2(8,5)$ minimize, and only the latter attains 96
at this price. For $`c>c_{93}`$ use the cheaper of $L_2(8,5)$ and 15,
keeping both lists at equality. This last tie occurs at
$a=(145+15\sqrt{65})/128$.

At 92 the extra list is $`(q^{[7]},h^{[2]})`$, tied with $R_3(8,1)$
by $2a=b+1$. Both score 92. They cost less than $W$ since
```math
W-L_3(8,1)=\frac{-a^2+3a-1}{aq}\gt 0.
```
They also cost less than $L_2(8,5)$, as the difference of squares
$`L_2(8,5)^2-L_3(8,1)^2=128-64a+25/a-1/b`$ is positive for
$39/19\le a\le15/7$. Thus they minimize exactly when
$L_3(8,1)\le12+2s$, with the two-$s$ offer also minimizing at
equality. This includes the whole interval up to $1/16$, since
the difference $L_3(8,1)-(12+2s)$ is increasing and negative there.

### Targets 125 and 126

The ordinary price for both is $`\min\{L_3(9,2),17\}`$. Using
$2h=q+1/q$, replace one or both pairs $(q,1/q)$ in $R_3(9,2)$ by
$(h,h)$. The prices agree and the scores are as follows.

| List | Score |
|:---|---:|
| $R_3(9,2)$ | $108+18=126$ |
| $`(q^{[8]},h^{[2]},1/q)`$ | $84+32+8+1=125$ |
| $`(q^{[7]},h^{[4]})`$ | $63+56+6=125$ |

In the middle line $`h/q<1`$. Neither replacement minimizes at
any smaller target, since $R_3(8,5)$ scores 124 at a saving of
$(b-3)/q$. The equation $L_3(9,2)=17$ reduces to $81b^2-253b+4=0$.
Put
```math
b_{125}=\frac{253+\sqrt{62713}}{162},\qquad
c_{125}=\frac{b_{125}-3}{b_{125}-1}=0.0510378710\ldots .
```
For 125 take all three lists below $c_{125}$, also the seventeen
ones at equality, and only the ones above it. For 126 omit the two
replacements. For a maximum-score cover the ordinary list suffices
whenever either replacement minimizes.

## 2. Family counts

Use the [two-multiplicity convention](../sharp/two-multiplicities.md).
Write $R_2(c)$ for the all-budget minimum number of families and
$A_{30}(c)$ for the minimum additions when the thirty in Section 1
of that note are already available. Here the subscript on $R_2(c)$
counts free multiplicities. With $`[P]`$ denoting the indicator of $P$,
put
```math
A=1+\left[c\lt \frac{7-2\sqrt{10}}9\right]+[c\lt 1/13].
```
Let $c_U$ be the target-37 switch from [rows 9–11](../plusone/ninth-row.md).
Throughout $1/20\le c\le1/8$,
```math
\boxed{R_2(c)=4+A+[c\lt c_U]+[c\lt c_{93}],\qquad A_{30}(c)=2+A.}
```
In particular on $1/20\le c\le1/16$ these are
**$`8+[c<c_{93}]`$ families and five additions**, respectively.

To verify the thresholds, put $r=Q_4$. Target 37 uses
$`(r^{[3]},(b/r)^{[2]},r/b)`$ up to the switch
$3r+2b/r+r/b=7+2s$. The cited bounds on $c/(1-c)$ give
$`0.068<c_U<0.069`$. Target 58 uses
$`(q^{[5]},h^{[2]},1/h)`$ until $H=5q+2h+1/h$ reaches 12 at $c_H$.
The price is increasing, and comparing
$H^2=(12a^2-3a-1)^2/(a^2 b)$ with 144 gives
```math
1/20\lt c_H\lt 0.0503\lt c_{125}\lt c_{93}\lt 1/16\lt c_U.
```
The extra list for 38 is already inactive at $1/20$.

By the [small-family theorem](../sharp/small-families.md), the
first nine rows require $4+A$ families. The tests are two ones,
three reciprocal pairs with larger values $\sqrt2,s,q$, and the
active asymmetric lists for 8, 11 and 17. The
[separation proof](../sharp/intermediate-families.md) adds the
target-37 list strictly below $c_U$. For $`c<c_{93}`$ take the
budget $W$. Any maximizer must attain at least 93 there and hence
must equal $X$. Its support is exactly that of the target-58 list,
even when 58 itself no longer forces that list. The same separation
proof applies since $`c<0.07`$. In detail, its squared entries are
$b,a^2/b,b/a^2$, with
```math
\frac{a+2}{3}\lt \frac{a^2}{b}\lt \frac{a+1}{2}.
```
The asymmetric lists have middle squares $(a+1)/2,(a+2)/2,(a+2)/3$
and high squares distinct from $b$. The 37 list has squares
$r^2,b^2/r^2,r^2/b^2$ with $`a<b^2/r^2<b`$. Thus $X$ shares only
$q$ with the $q$ pair and no entries with any of the other tests.
Every comparison leaves at least three different multiplicities,
whereas a single family can vary only two. This proves the lower
bound without counting 58 and 93 separately.

For the matching cover, give the ones family free values $1,s$.
Keep the three reciprocal families and the $A$ asymmetric families.
Use one family with fixed $r/b$ and free values $r,b/r$ when 37
requires it. Use one family with fixed $1/h$ and free values $q,h$
when $`c<c_{93}`$, serving both 58 and 93. At $c_{93}$ use $R_2(8,5)$.
All other choices follow from rows 9–11 and the coverage theorem,
since the ties at 92 and 125 need no extra family.

Finally, the [first twelve rows and stable budgets](../sharp/intermediate-families.md)
already force $2+A$ additions to the fixed thirty. The thirty include
the $s,q$ reciprocal families and both fixed-reciprocal families just
used for 37, 58 and 93. Add the $\sqrt2$ pair, the $A$ asymmetric
families and the family with free values $1,s$. This gives the
claimed number of additions.
