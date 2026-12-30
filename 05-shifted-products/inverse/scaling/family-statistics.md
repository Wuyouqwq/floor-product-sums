# How often does another family improve the leading error?

Let $D_K$ be the coefficient of $1/c$ in the least worst-case
loss with $K$ families of one free multiplicity, as $c\downarrow0$.
The [eleven-point rule](family-staircase.md) determines it for
any individual $K$. Now let $K$ tend to infinity.

**Theorem.** Adding one family strictly improves the coefficient
for **37.4203%** of the positive integers $K$, to four decimal
places. For the other $K$ it stays the same. Here is the full
distribution. A run consists of all the consecutive $K$ with
one value of $D_K$.

| Length | Share of the runs | Share of the integers $K$ |
|---:|---:|---:|
| 2 | 59.5603% | 44.5753% |
| 3 | 27.1075% | 30.4311% |
| 4 | 2.0409% | 3.0548% |
| 5 | 9.1848% | 17.1849% |
| 6 | 2.0409% | 4.5822% |
| 7 | 0.0655% | 0.1716% |

The algebraic degrees of $D_K$ have natural densities

| Degree | Share of the integers $K$ |
|---:|---:|
| 2 | 47.7876% |
| 4 | 48.0463% |
| 8 | 4.1660% |

There is also a sharp estimate, with $B=\sum d A_d$ as before,
```math
 \boxed{\frac{B}{K+20}\lt D_K\lt\frac{B}{K}.}                 \tag{1}
```
Both constants 20 and 0 are best possible. Section 3 gives the
limiting distribution of the correction between them.
All percentages refer to the limiting coefficients. Conclusions
about exact equality at a particular nonzero shift would require
control of the lower order terms.

## 1. The correction at a prescribed accuracy

Use $s,a_d,\alpha_d,P_d,g,p_d,q_d$ and $M(u),r_d(u),J(u)$ from
the [eleven-point rule](family-staircase.md#1-five-irrational-numbers).
The extra two families counted by $J$ correct a shortfall in row 2
exposed by either row 6 or row 7. As $w\downarrow0$,
```math
 A_7(w)=A_7+w,\qquad
 A_6(w)=A_6+\kappa w+O(w^2),\qquad
 \kappa=\frac{8\alpha_6 s-a_6}{s}=0.1247244177\ldots .          \tag{2}
```
Indeed for row 7 the second parabola still wins at its vertex
$q_7$ for $w\le g(q_7)$. For row 6 the maximizing point is
$v=2(s+\sqrt{s^2-w})$ for $w\le g(p_6)$ since it lies between
$p_6$ and $q_6$ and $g(v)=w$. Differentiate $P_6(v)$ at zero.

For large $u$, away from a shrinking neighborhood of two planes,
(1) of the [same rule](family-staircase.md) now gives
```math
 J(u)=\mathbf1\{r_7+r_2\gt1\ \text{or}\ r_6+\kappa r_2\gt1\}.
                                                                    \tag{3}
```
The five coordinates $r_d$ are jointly uniform in the unit cube
both for real $u$ sampled uniformly up to $U\to\infty$ and for
$u=1,\ldots,N$ with $N\to\infty$. This follows by integration or
geometric summation of each nonconstant Fourier mode using the
rational independence already proved. Sets of zero boundary
measure are handled by continuous approximation. In particular
the shrinking neighborhoods have density zero.

Conditioned on $r_2=z$, the probability of no correction in
the limit is $(1-z)(1-\kappa z)$. Hence
```math
 \Pr(J=1)=1-\int_0^1(1-z)(1-\kappa z)\,dz
          =\frac12+\frac{\kappa}{6}=0.52078740295\ldots .
```
For example, at prescribed coefficients $1/n$ the initial sum
of five separate counts misses two families for just over 52%
of the integers $n$.

## 2. Counting the jumps and their degrees

A jump of $M(u)$ of size $l$ corresponds to one run of length $l$.
Write $v_l$ for the number of such jumps per unit $u$ in the
limit. The exact table is
```math
\begin{aligned}
 v_2&=A_2+A_6/2+(1-\kappa/2)A_7,& v_3&=A_3,\\
 v_4&=A_6/2,& v_5&=A_5+(1-\kappa/2)A_7,\\
 v_6&=A_6/2,& v_7&=\kappa A_7/2 .
\end{aligned}                                                     \tag{4}
```
The share among runs is $v_l/\sum v_i$ and the share among
integers is $lv_l/B$, since $M(u)=Bu+O(1)$. A strict
improvement occurs once at the end of every run.

Here are the details. At a point $u=n/A_i$ the other four
phases are jointly uniform as $n$ varies. This time divide
the rational independence relation by $A_i$. At label 6 the
correction remains exactly when the row 7 test still requires
it. In the limit this has probability $1/2$ by (3), giving
equal rates for sizes 6 and 4. At label 7 the row 6 test
retains the correction with probability $\kappa/2$, giving
sizes 7 and 5. Rows 3 and 5 contribute their own fixed
sizes. The [jump classification](family-staircase.md#4-exactly-which-lengths-occur)
leaves only size two. Subtraction from $\sum l v_l=B$ proves
the remaining entry and its existence.

To determine the degrees, row 2 itself ceases to give jumps
for large $u$, since at $u=n/A_2$ the row 7 correction is
active just before the reset and disappears just after it.
The degree four jumps from row 6 account for $5A_6$ integers
per unit $u$ on average. The other degree four jumps at large
$u$ occur when the row 7 correction first becomes necessary.
These candidate points are
```math
 u=n/(A_2+A_7),\qquad r_2+r_7=1.
```
The phases $r_2,r_6$ there are jointly uniform by rational
independence of $A_2+A_7,A_2,A_6$. The correction from row 6
is absent with limiting probability $1-\kappa/2$. Thus these
points contribute $2(A_2+A_7)(1-\kappa/2)$ integers per unit $u$.
For sufficiently large $u$ all the remaining size two jumps
come from the interior crossing in row 6 by (2), so have
degree eight. The degree counts per unit $u$ are therefore
```math
\begin{array}{c|l}
 2 & 3A_3+5A_5+(5+\kappa)A_7\\
 4 & 5A_6+(2-\kappa)(A_2+A_7)\\
 8 & A_6+\kappa A_2
\end{array}
```
and dividing by $B$ proves the second table.

## 3. The complete bounded correction

Let $U_2,U_5,U_6,U_7$ be independent uniform variables on $[0,1]$.
Independently let $H$ be uniform on $\{0,1,2\}$. Define
```math
 Z=2U_2+5U_5+6U_6+7U_7+H
 -2\,\mathbf1\{U_7+U_2\gt1\ \text{or}\ U_6+\kappa U_2\gt1\}.
```
**Theorem.** For $K$ sampled uniformly from $1,\ldots,N$,
```math
 B/D_K-K\ \Longrightarrow\ Z,\qquad
 K^2(B/K-D_K)\ \Longrightarrow\ BZ\qquad(N\to\infty).
```
The support of $Z$ is $[0,20]$ and its mean is $10-\kappa/3$.

First prove the global bounds. Write
```math
 Y(u)=M(u)-Bu=1-\sum d\,r_d+2J(u).
```
We claim $-20\lt Y(u)\lt1$ also for the right limits at
jumps. With a correction we have $r_2+r_d\ge1$ for some
$d=6,7$ by $A_d(w)\le A_d+w$. Thus $\sum d r_d\gt2$
and it is strictly below 23. Both strict inequalities use
that at most one coordinate can be an endpoint.
Without a correction we need $\sum d r_d\lt21$.
For $u\le52$ the sum is at most $16+7\cdot52 A_7\lt21$.
For $u\gt52$ use
```math
 A_7(w)-A_7\ge\min(w,0.0055)
```
from (2), since $g(q_7)\gt0.0055$ and $A_7(w)$ is nondecreasing.
Thus $1-r_7\ge\min(r_2,0.0055u)\ge2r_2/7$, so
$7r_7+2r_2\le7$. The other three contributions sum to strictly
less than 14. At $u=1/D_K$, $M(u)\le K\le M(u+)-1$.
This proves (1) by the two strict bounds on $Y$.

It remains to convert continuous sampling of $u$ into integer
sampling of $K$. Between jumps $Y$ has constant slope $-B$.
At a jump of height $l$ it passes upwards through $l$ unit
intervals with left endpoints $K-B/D_K$ for the $l$ consecutive
values of $K$ there. Consequently for every continuous function
$\varphi$ on $[-20,1]$,
```math
 \sum_{K\le M(U)-1}\int_0^1\varphi(K-B/D_K+t)\,dt
    = B\int_0^U\varphi(Y(u))\,du+O_\varphi(1).
```
Apply a primitive of $\varphi$ on each interval and telescope.
Only bounded endpoint terms remain. The possible last incomplete
run also changes the sum by a bounded amount.

In the continuous limit $Y$ has law
$1-\sum d U_d+2J$ with independent uniforms and $J$ given
by (3). The independent term $3U_3$ has the law of $H+V$
with $V$ a further independent uniform on $[0,1]$. Thus $Y$
has the law of $-Z+V$. The identity above says that every
subsequential limit of $K-B/D_K$, after addition of an
independent uniform, has this same law. It determines that
limit uniquely. For example recover each moment in order by
the binomial formula and use polynomial approximation on the
bounded interval. This proves the first convergence. The second
follows by multiplying by $B K/(K+(B/D_K-K))$.

Taking $U_2$ arbitrarily close to zero and keeping the other
coordinates in the interior without a correction gives every
point of $[0,20]$ in the support, by closure. This proves
sharpness of both constants in (1). The mean follows from
the correction probability in Section 1.
