# Eleven minimum-sum vectors at a switch from row 6 to row 3

Let $C(k)=k(k-1)/2$, $`C(k)<M\le C(k+1)`$ and let $S_c(M)$ be the
least sum of a finite nonnegative list with
$`\sum_{i<j}\lfloor x_ix_j+c\rfloor\ge M`$. Ignore permutations and zeros.

**Theorem.** Infinitely many integer targets admit a cubic irrational
shift $c$ with $`.03<ck<.06`$ for which **exactly eleven** lists attain
$S_c(M)$. At least a constant times $X^{1/8}$ such targets lie below
$X$ for all sufficiently large $X$. The eleven lists have these scores,
where $u\asymp\sqrt k$ is specified below.

| Row | $M$ | $M+1$ | $M+2$ | $M+u-1$ |
|---:|---:|---:|---:|---:|
| 6 | 5 | 3 | 1 | 0 |
| 3 | 1 | 0 | 0 | 1 |

In particular six are exact hits. At the budget $S_c(M)$ the maximum
score is $M+u-1$ and has a unique maximizing list. Indeed every list at
that budget scoring at least $M$ is already a minimum-sum list for $M$.

## 1. Matching the two target equations

Use $`a,b>0`$ from
```math
a+b\sqrt{18}=(17+4\sqrt{18})^h,\qquad 3\mid h.
```
Then $a^2-18b^2=1$, $a\equiv\pm1$ and $b\equiv0$ modulo 6, as is
seen by cubing the unit. For a positive integer $t\equiv1\bmod3$ put
```math
v=(a+2bt,2b),\qquad w=(9b+at,a).
```
These columns have determinant one. For $Q(x,y)=x^2-10y^2$ and
$`B(v,w)=v_1w_1-10v_2w_2`$ define integers
```math
n=1+Q(v),\qquad 3R+1=B(v,w),\qquad u=(t^2-19)/3.
```
The determinant and the Pell equation give respectively
```math
B(v,w)^2-Q(v)Q(w)=10,\qquad 2Q(w)-9Q(v)=2t^2-29.
```
Thus $2Q(w)=3(3n+2u)$, and
```math
\boxed{\quad M=3R^2+2R-2,\qquad
             M-1=(n-1)(3n+2u)/2.\quad}                     \tag{1}
```

Use indices $p=6R+5$ and $q=3n+u$ in rows 6 and 3. In original
units each part $i$ of a partition in row $d$ gives the entry
$(i-c)/\sqrt{d-c}$. At these indices the longest partitions reaching
$M$ have lengths $R+5$ and $n+u$, respectively.

* Row 6 has $(U,H,b_{\rm bonus})=(5,0,-2)$ in
  [the longest-partition table, Section 3](longest-ties.md).
  Its nine words give the first line of the score table.
* Row 3 has $(U,H,b_{\rm bonus})=(u,0,1-u)$. For $u\ge13$,
  [Section 4 of that table](longest-ties.md) gives just two lists of
  labels. They are $n$ threes and $u$ ones, or $n-1$ threes, two
  twos and $u-1$ ones. The latter hits $M$ exactly by (1).

It remains to arrange that these indices are selected in their rows
and that the two rows tie for the global minimum.

## 2. A window of crossings

Let $\rho=(1+\sqrt{1+8M})/2$, $\beta_i=(\sqrt i-1)/2$,
$\alpha_i=(1-1/i)/2$, $`\delta=\beta_6-\beta_3`$. Take $b\to\infty$
and $t/b$ in the fixed open interval specified by
```math
\delta+.003\lt \gamma:=\frac{(t/b)^2}{216\sqrt3}\lt \delta+.004.
\tag{2}
```
All estimates below are uniform there. We have
$`R\sim2\sqrt2\,b^2t^2`$, $`k\sim\sqrt6 R\sim4\sqrt3\,b^2t^2`$ and
$u^2/(6k)=\gamma+o(1)$. Put $S=p/\sqrt6$. Require in addition
```math
\begin{aligned}
.82&\lt \{S\}\lt .90,             & .82&\lt \{\sqrt2 S\}\lt .90,\\
.40&\lt \{\sqrt5 S\}\lt .90,      & .20&\lt \{\sqrt7 S\}\lt .90.
\end{aligned}                                                  \tag{3}
```

As in the [seven-row theorem](../seven-rows.md), use
$`H_d(m)=[m(m-d)+r(d-r)]/(2d)`$, $r=m\bmod d$.
We have $H_6(p)=M+2$, while $H_3(q)-M=u^2/6+O(u)$.
Since $`H_i(m)-H_i(m-1)=\lfloor(m-1)/i\rfloor`$ and
$`\gamma<1/\sqrt3`$, each preceding index misses by order $k$.
No bounded bonus there can reach $M$. Thus the two integer rows
do use the indicated indices. Expanding the baselines gives
```math
S=\rho+\beta_6+o(1),\qquad
q/\sqrt3=\rho+\beta_3+\gamma+o(1).
```
In particular (3) gives $`.09<\rho-k<.18`$ for large $k$. Hence row 4
is absent, and the stable row uses $k+1$ normalized ones.

Write $T_i$ for the normalized row prices and set $\lambda=ck$.
The exact prices for the selected lists are
```math
T_6=\frac{p-c(R+5)}{\sqrt{(6-c)(1-c)}},\qquad
T_3=\frac{q-c(n+u)}{\sqrt{(3-c)(1-c)}} .
```
For $.03\le\lambda\le.06$, expansion gives
```math
T_6=S+\alpha_6\lambda+o(1),\qquad
T_3-T_6=\gamma-\delta-\lambda/12+o(1).
```
The last expression is positive at $.03$ and negative at $.06$.
There is a unique crossing by the strict slope order of the
seven-row theorem.

For $i=2,5,7$ take $m=\lfloor\sqrt i S\rfloor$. Then
```math
H_i(m)-M=k\left(\beta_6-\beta_i-
                 \frac{\{\sqrt i S\}}{\sqrt i}+o(1)\right).
```
All three coefficients are strictly negative by (3). Hence even
with the bounded bonuses these rows need index at least $m+1$.
Their normalized prices at zero are at least
$S+.10/\sqrt7$ and they increase throughout the window. Row 1
costs at least $S+.10$. All these exceed
$T_6\le S+.025+o(1)$, proving a global switch. The
[integer classification](../maxgain/all-integer.md) and
[nonintegral classification](../maxgain/all-nonintegral.md)
exhaust the minimizers, with precisely the longest partitions
retained at a winning integer index. Lists in the two rows are
distinct since their main counts are unbounded and their main
entries tend to different limits.

## 3. Simultaneous avoidance of the other rows

The interval (2) with $t=3z+1$ gives $N\asymp b$ consecutive values
of $z$. We show that the four phases in (3) become jointly uniform
there as $h\to\infty$ through multiples of three.

Consider a fixed nonzero integer Fourier mode $`(m_i)_{i=1,2,5,7}`$
and put $`\xi=\sum_i m_i\sqrt{6i}`$. Since $S=\sqrt6 R+5/\sqrt6$ and
```math
3R+1=2ab t^2+(36b^2+1)t-11ab,
```
the combined phase is a quadratic in $z$ with leading coefficient
$D\xi$, where $D=6ab\asymp N^2$. The special property of this
coefficient is
```math
(36b^2+1)^2-2D^2=1.                        \tag{4}
```

Here is the elementary differencing estimate we need. If a quadratic
phase with leading coefficient $\theta$ has exponential sum of
magnitude at least $\epsilon N$ on $N$ consecutive integers, then
some $1\le l\ll_\epsilon1$ has $`\|l\theta\|\ll_\epsilon N^{-2}`$,
where $`\|\cdot\|`$ is distance to an integer. Indeed squaring the
sum and bounding geometric progressions gives
```math
\epsilon^2N^2\le N+2\sum_{r=1}^{N-1}
             \min(N,1/(2\|2r\theta\|)).
```
Thus $\gg_\epsilon N$ values of $r$ have
$`\|2r\theta\|\ll_\epsilon N^{-1}`$. Two have bounded positive
difference $s$. Put $`\eta=\|2s\theta\|\ll_\epsilon N^{-1}`$.
For every selected $r$, $`\|r\eta\|\ll_\epsilon N^{-1}`$. If $`\eta>0`$,
the numbers $r\eta$ are spaced by at least $\eta$ in a bounded
interval, so there are $O_\epsilon(1+1/(N\eta))$ such $r$.
This proves the claim with $l=2s$, also when $\eta=0$.

If our mode failed to tend to zero on averaging, along a subsequence
the estimate and (4) would give $Q'=lD\to\infty$ with
```math
\|Q'\xi\|+\|Q'\sqrt2\|\ll 1/Q'.
```
But $1,\sqrt2,\xi$ are linearly independent over $\mathbb Q$ since
the other radicals have squarefree parts $6,3,30,42$. The
[Subspace Theorem argument in Section 2 of the tie proof](row-ties.md)
applies to $X,Y-\xi X,Z-\sqrt2 X$ at $Q'$ and its two nearest
integer approximants. Their product is $O(1/Q')$, and no fixed
proper rational subspace can contain an unbounded subsequence.
This contradiction proves joint uniformity by the Fourier criterion.

Thus a positive proportion of the $N$ choices satisfy (3). Their
targets are distinct since $R$ increases with $t$. Each is
$O(b^8)$ and successive eligible $b$ have bounded ratio, giving
the claimed lower bound by taking $b\asymp X^{1/8}$ sufficiently
small for the whole block to lie below $X$.

## 4. The degree of the shift

The crossing solves
```math
P(s)=(p-s(R+5))^2(3-s)-(q-s(n+u))^2(6-s)=0 .
```
Dividing by $k^2$ gives coefficientwise limit
$s(6-s)(3-s)/6$. Each root is therefore near one of $0,3,6$.
For a rational root $A/B$ in lowest terms, $`B>0`$, neither 3 nor 6
is possible since the weights $6(R+5)-p=25$ and $3(n+u)-q=2u$
are positive. The numbers $6B-A,3B-A$ have the same sign, and their
absolute values are $`Gx_6^2,Gx_3^2`$ for a common gcd $G\mid3$ and
coprime positive integers $`x_6,x_3`$. Clearing the squared equality
gives $x_6\mid Bp-A(R+5)$ and $x_3\mid Bq-A(n+u)$. Since both
$x_i$ are coprime to $B$, it follows that
```math
x_6\mid25,\qquad x_3\mid2u.
```
Thus $`|6B-A|=O(1)`$, ruling out roots approaching 0 or 3 by bounded
denominator. We already excluded 3, and 0 cannot be a root since $p/\sqrt6$
and $q/\sqrt3$ cannot agree. For a root approaching 6 we have
$B=O(u^2)=O(k)$ by the bound at 3. But with $s\to6$, the equation
gives
```math
k^2|6-s|\ll(1+k|6-s|)^2,
```
since $`|q-s(n+u)|\asymp k`$. Absorbing the quadratic term gives
$`|6-s|\ll k^{-2}`$, impossible for a rational distinct from 6 with
this denominator. The cubic is therefore irreducible for large $k$.

## 5. An explicit instance

Take $h=9$ and $t=82651646043682$. Then $k\approx2.386\cdot10^{54}$
and the switch has $ck=0.0420000000231\ldots$. The following
integer and rational checks run in the [parent directory](..).
They verify the two index choices and signs, rule out other rows
using their prices at zero, count both sets of partitions, and
certify irreducibility modulo 13. The monotonicity used here is
exact in this range by the seven-row theorem.

~~~python
from fractions import Fraction as F
from math import isqrt
from sharp.longest import longest
a,b=1,0
for _ in range(9):
    a,b=17*a+72*b,4*a+17*b
t=82651646043682
n=1+(a+2*b*t)**2-40*b*b
R=((a+2*b*t)*(9*b+a*t)-20*a*b-1)//3
u=(t*t-19)//3
M=3*R**2+2*R-2
k=(1+isqrt(8*M-7))//2
p,q=6*R+5,3*n+u
def H(i,w):
    h,r=divmod(w,i)
    return i*h*(h-1)//2+h*r
def P(c):
    return (p-c*(R+5))**2*(3-c)-(q-c*(n+u))**2*(6-c)

assert k>=10**49 and M-k*(k-1)//2>2
assert 2*(M-1)==(n-1)*(3*n+2*u)
lo,hi=F(3,100*k),F(6,100*k)
assert P(lo)<0<P(hi)
assert ((n+u)**2-(R+5)**2)%13 and all(P(i)%13 for i in range(13))
upper=(p-hi*(R+5))**2/((6-hi)*(1-hi))
assert upper<(k+1)**2
for i in (2,5,7):
    r=isqrt(i*p*p//6)
    assert H(i,r)+3<M and i*upper<(r+1)**2

def excess(d,counts):
    score=0
    for i,x in enumerate(counts,1):
        score+=x*(x-1)//2*(i*i//d)
        for j in range(1,i):
            score+=x*counts[j-1]*(i*j//d)
    return score-M

for d,r,L,expected in [(6,p,R+5,[0]*5+[1]*3+[2]),
                       (3,q,n+u,[0,u-1])]:
    assert H(d,r-1)+3<M<=H(d,r)
    words=longest(d,r,M)
    assert all(sum(w)==L for w in words)
    assert sorted(excess(d,w) for w in words)==expected
assert P(F(420000000231,10**13*k))<0<P(F(420000000232,10**13*k))
~~~
