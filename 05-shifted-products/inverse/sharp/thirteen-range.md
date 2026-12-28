# The thirteen-family interval and its four neighboring switches

Use the [candidate rule](one-table.md#1-candidate-rule) and the
[two-multiplicity convention](two-multiplicities.md). Write
$R_{\rm cand}$ for the minimum number of families supplying a
candidate minimizer at every target. Count only additions when the
[fixed thirty](two-multiplicities.md#1-a-cover) are already present,
and denote this number by $A_{\rm cand}$. Put
```math
C(k)=\binom k2,\quad t=\frac c{1-c},\quad a_i=i+(i-1)t,\quad
Q_i=\sqrt{a_i},\quad h_i=\frac{a_{i-1}}{Q_i},\quad l_i=1/h_i .
```
Write $a=a_2$, $b=a_3$, $s=Q_2$, $p=Q_5$, $\rho=a/p$,
$\sigma=b/p$, $L=2s+b/s$, and $c_2=(33-5\sqrt{41})/32$.

**Theorem.** For $1/80\le c\le1/20$ the counts are
```math
\begin{aligned}
 R_{\rm cand}
 &=9+[c\lt c_2]+[c\lt 1/33]+[c\lt r_{381}]+[c\lt r_{212}]
        +[c\lt r_{157}]+[c\lt r_{632}],\\
 A_{\rm cand}&=5+[c\lt 1/33].
\end{aligned}
```
Here $`[P]`$ is one if $P$ holds and zero otherwise. In particular the
maximal interval containing $1/65$ on which the first count is
thirteen is **$`[r_{157},r_{212})`$**. As $c$ increases the count runs
through $15,14,13,12,11,10,9$, taking the smaller value at each switch.

The number $r_M$ is the unique solution of the equality of the two
normalized prices in its row. Each decimal in the last column is a
strict lower bound, with the corresponding upper bound $10^{-8}$
higher. The first row is an additional change of witness that does
not change the family count.

| $M$ | Price below $r_M$ | Competing price | $r_M$ lower bound |
|---:|---|---|---:|
| 1893 | $39s+3p+\rho$ | $58+L$ | 0.01273563 |
| 632 | $16p+2/p$ | $22s+8/s$ | 0.01280083 |
| 157 | $`5p+4h_5+l_5`$ | $19$ | 0.01532293 |
| 212 | $`8Q_4+3h_4+2l_4`$ | $17+L$ | 0.02144050 |
| 381 | $15s+3p+\rho$ | $29$ | 0.02236715 |

**Scope.** These are the exact counts for the unrestricted problem.
The [all-target classification](../all-targets.md) gives the value
at every budget and exhausts the minimizers at the four extra tests
$157,212,381,632$. The latter have $k=18,21,28,36$ respectively.
The proof below uses the original, larger collection of candidates.
There are also independent proofs of the
[lower bound of thirteen at $1/65$](sixty-five.md) and
[uniqueness at 381](../nearcritical/at381.md).

## 1. The extra witnesses and the count

By the [initial and stable count](intermediate-families.md), the first
twelve rows and all sufficiently late rows force
$`9+[c<c_2]+[c<1/33]`$ families and $`5+[c<1/33]`$ additions.
Use its baseline and first jump with free values $1,s$, and its
second jump, when needed, with fixed entry $b/s$ and free values
$1,s$. Among the other families we will use the reciprocal pairs
for $s,Q_3$ and the two with free values $`Q_i,h_i`$ and fixed $l_i$
for $i=3,4$. Call these choices the base. In counting additions
one can still supply both stable jumps with the single additional
family fixing $s,s$ and allowing $1,b/s$.

Section 2 proves that beyond the base it suffices to take just the
left-hand witnesses in the table on $`c<r_M`$. Every such witness
is a unique candidate minimizer there, except at 632 where exactly
two lists minimize. For the upper bound take
```math
\begin{array}{c|l}
  M & \text{list}\\\hline
 157 & p^{[5]},h_5^{[4]},l_5\\
 212 & Q_4^{[8]},h_4^{[3]},l_4^{[2]}\\
 381,\ 1893 & s^{[15]}\ \text{or}\ s^{[39]},\ p^{[3]},\rho\\
 632 & p^{[16]},(1/p)^{[2]} .
\end{array}
```
All belong to the fixed thirty. The 381 and 1893 lists share
the free values $s,p$ and the fixed entry $\rho$.
Since $`r_{1893}<r_{381}`$, this costs one family in total when
$`c<r_{381}`$. In each row the competing price can be used at the
switch itself. In particular the competitor at 632 scores 638.

For necessity, two lists in one family can have unequal multiplicities
at at most two values, counting a missing value as multiplicity zero.
Use the separating tests of the initial and stable count. Here are
details checking the four extra tests, including the tie at 632.

* At 212 all three multiplicities differ from the earlier test at 37
  on the very same support. Every other earlier test shares at most
  one value with 212. Indeed $`a<h_4^2<b`$, $`l_4^2<1/a`$, and the earlier
  asymmetric tests have high squares below $a_4$, middle squares
  below $a$ and low squares above $1/a$.
* At 157 the squares satisfy $`b<h_5^2<a_4<p^2`$ and $`l_5^2<1/b`$.
  No earlier test contains $p$ or $l_5$. This applies to 212 as well.
  For the stable second jump use $`a_4<b^2/a<p^2`$.
* At 381 only the reciprocal $s$ test and the stable second jump
  among the earlier tests contain $s$, and neither contains $\rho$.
  Only 157 contains $p$, and it contains neither $s$ nor $\rho$.
  Thus at most one value is shared in each comparison.
* The reciprocal pair at 632 shares at most $p$ with 157 and 381,
  and is disjoint from the other tests. The second minimizing list is
  $`p^{[15]},\rho^{[2]},\sigma`$. It differs from 381 at all four
  values in their union. It shares only $p$ with 157. In all other
  comparisons $p$ is absent and $`\rho^2>4/5`$ exceeds every earlier
  low square, including $4/(2a+1)$, the largest asymmetric one.

Thus each active extra test costs a separate family regardless of
which minimizer is selected. This proves both counts.

## 2. Certificate over the continuous interval

Only $`12\le k<254`$ needs checking by the
[stable bound](../stable-formula.md), since $`254/80>6-2\sqrt2`$.
Take $`C(k)<M\le C(k+1)`$. The stable first and second offers have
prices $k-2+2s$ and $k-4+L$ on this interval. Their other versions
are strictly dearer by the stable comparisons. The second offer
may be kept when $c\ge c_2$ since then it costs at least $k+1$.

Use the [two-index lemma](one-table.md#2-two-index-choices-really-suffice)
for the integer rows. A qualifying index $m$ with greatest length $n$
has price
```math
(m-nc)/\sqrt{(1-c)(d-c)} .
```
The [inverse menu](../cert/inverse-menu.md) gives $n$ independently
of $c$. At $d=2,3$ it supplies a reciprocal list. At 632 we also take
[all longest words](longest-ties.md) at $d=5,m=82$ to test uniqueness.

Each of the [28 fixed tails](../stability/query_catalogue.py) has
constant pair scores, including against the main entry, throughout
$0\le t\le1/19$. The following substitutions give a quick check.

* For $`Q_i,h_i,l_i`$ the products $`Q_i h_i,h_i l_i`$ are tight,
  $`Q_i l_i`$ scores one, $l_i^2$ scores zero and
  $`h_i^2=a_{i-2}+(1+t)^2/a_i`$ scores $i-2$.
* For $s,p,\rho$ the cross products $sp,s\rho,p\rho$ score
  $3,1,2$ respectively, and $`\rho^2<1`$.
* The exceptional row-3 tail uses $x=\sqrt{b/a}$, $1/x$ and
  $z=\sqrt{ab}$. Against $Q_3$ these score $2,1,4$ respectively.
  Also $x^2$ scores one and $xz=b,z/x=a$.
* The special 213 list has within-group scores two and four for its
  repeated groups, since $`a\le ba_5/a_7<b`$ and
  $`a_4\le ba_7/a_5<a_5`$. The three cross products are thresholds.

Consequently, for internal score $B$ and score $H$ against each new
$Q_d$, use the least $n\ge0$ with $dC(n)+Hn+B\ge M$. These indices
and all prices to be tested are now specified independently of $c$.

**Endpoint bounds.** Every tested price is nondecreasing. For the
integer rows the derivative has sign given by an affine function
with values $(d+1)m-2dn$ and $(d-1)(m-n)$ at zero and one.
The code checks positivity of the former. In the other rows $Q_i$,
$h_i$, $\rho$, $x$, $z$, $b/s$ increase in $t$. Reciprocals occur
in sums $`u h_i+v/h_i`$ with $u\ge v$ or $2x+1/x$. All three squares
of the special 213 list increase by differentiation.

Each left-minus-right price difference in the table increases
strictly. The comparisons against integers are immediate.
In the variable $t$, the derivative of $L$ is below $3/s$,
whereas $8Q_4$ and $39s$ separately have derivative above five.
At 632 the left derivative $(16-2/a_5)2/p$ exceeds thirteen and the
right derivative $(22-8/a)/(2s)$ is below eight. Signs at the
bracketing rationals therefore specify the roots uniquely.

**Reproduction.** Run the following block with Python 3.9 or later
and assertions enabled from the directory containing [inverse.py](../inverse.py).
A triple $(j,m,u)$ for $1\le j\le28$ denotes tail $j$ with $m$ main
entries and $u$ ones. Indices $0,-1,-2,29$ denote the baseline,
two stable offers and 213. For $j=30+d$ the last two fields give
index and length. In units of $10^{-12}$ each returned price is a
lower bound with error less than 1000, by rounding down fewer than
900 main entries and at most twelve other nonunit entries, or a
single radical for an integer row.

On each closed interval the cheapest retained price at the right
endpoint plus the error allowance is compared with the discarded
prices at the left endpoint. Bisect whenever needed. At the five
tests retain just the two displayed prices up to a rational point
strictly above the switch, then verify the ordinary base cover on
the rest. The output counts **32,065 targets and 32,308 interval
checks**, followed by the two longest words
$(0,2,1,0,15)$ and $(2,0,0,0,16)$, expressed as label counts.

~~~python
from fractions import Fraction as F
from functools import cache
from math import isqrt
from inverse import (fixed_tails,score,pair_score,continuation_213,
                     inverse_word,main_index,triangular as C,longest)
D=10**12
def lo(u):
    return isqrt(D*D*u.numerator//u.denominator)

@cache
def data(c):
    a={i:(i-c)/(1-c) for i in range(1,8)}
    out={0:(0,0),-1:(0,lo(a[2])*2),-2:(0,lo(a[2])*2+lo(a[3]**2/a[2]))}
    for j,(d,v) in enumerate(fixed_tails(a),1):
        out[j]=(lo(a[d]),sum(n*lo(x) for x,n in v))
    out[29]=(0,sum(n*lo(x) for x,n in continuation_213(a)))
    return out

@cache
def price(c,j,m,t):
    if j>29:
        d=j-30
        return lo((m-t*c)**2/((1-c)*(d-c)))
    x,y=data(c)[j]
    assert 0<=m<900
    return m*x+y+t*D

# Tail scores and mass against an extra Q_d
a={i:F(i) for i in range(1,8)}
rows=[]
for j,(d,v) in enumerate(fixed_tails(a),1):
    b=score(F(0),v)
    h=sum(n*pair_score(F(0),x*d) for x,n in v)
    rows.append((j,d,h,b))
assert score(F(0),continuation_213(a))==213

def offers(M,k):
    good=[(0,0,k+1)]
    bad=[]
    for i in (1,2):
        if M<=C(k)+i:
            good.append((-i,0,k-2*i))
    if k==21 and M<=213:
        bad.append((29,0,0))
    for j,d,h,b in rows:
        z=2*h-d
        n=max(0,(isqrt(z*z+8*d*max(0,M-b))-z)//(2*d))
        if d*C(n)+h*n+b<M: n+=1
        (good if j in (5,6,7,9,10) else bad).append((j,n,0))
    for d in (2,3,5,6,7):
        p=main_index(M,d)
        for m in (p-1,p):
            v=inverse_word(d,m,M)
            if v is None:continue
            s,l=v
            n=(m-l-sum(map(int,s)))//d+l+len(s)
            assert (d+1)*m>2*d*n
            (good if d<5 else bad).append((30+d,m,n))
    return good,bad

def check(g,b,l,r):
    global calls
    calls+=1
    x=min(price(r,*v) for v in g)+1000
    bad=[v for v in b if price(l,*v)<=x]
    if not bad:return
    if r-l<F(1,10**10):raise AssertionError((M,bad,g,l,r))
    mid=(l+r)/2
    check(g,bad,l,mid)
    check(g,bad,mid,r)

L,R=F(1,80),F(1,20)
extra={157:((15,5,0),(0,0,19),F(16,1000)),
       212:((11,8,0),(-2,0,17),F(215,10000)),
       381:((1,15,0),(0,0,29),F(23,1000)),
       632:((35,82,18),(32,52,30),F(13,1000)),
       1893:((1,39,0),(-2,0,58),F(13,1000))}
calls=0
for k in range(12,254):
    for M in range(C(k)+1,C(k+1)+1):
        g,b=offers(M,k)
        if M in extra:
            u,v,h=extra[M]
            assert u in b and v in g
            check([u,v],[w for w in g+b if w not in (u,v)],L,h)
            i={1893:1273563,632:1280083,157:1532293,212:2144050,381:2236715}[M]
            l,r=F(i,10**8),F(i+1,10**8)
            assert price(l,*u)+1000<price(l,*v)
            assert price(r,*v)+1000<price(r,*u)
            check(g,b,h,R)
        else:
            check(g,b,L,R)
print(M-C(12),calls)
print(longest(5,82,632))
~~~
