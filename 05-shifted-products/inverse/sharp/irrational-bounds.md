# Effective exclusion of three equal prices at an irrational shift

**Theorem.** Let $C(k)=\binom k2$, $`C(k)<M\le C(k+1)`$,
$k\ge10^{12}$ and $`0<ck\le4`$. If $c$ is irrational, no three
distinct rows of the [seven-row formula](../seven-rows.md)
have equal prices, even above the lower envelope.

We give explicit margins for Section 3 of the
[row-tie proof](row-ties.md). Use its table of original prices $t_i(s)$,
with the chosen multiplicities held fixed, $r_i^2=i-s$ and
$`F_i=t_i/k`$. When $s$ is a conjugate of $c$ the same radical has
the same image in every row. All estimates below allow complex $s$.

## 1. Bounds at the actual target

For integer rows let $p=p_i$ be the label sum, $n=n_i$ the length,
$W=in-p$, and $\nu$ the sum of labels below $i$. Thus
$`t_i(s)=n r_i-W/r_i`$. We have
```math
|p-\sqrt i\,k|\le11,\qquad
\nu\lt 2.31\sqrt k,\qquad 0\lt W\lt 14\sqrt k,\qquad
|n-k/\sqrt i|\lt 2.4\sqrt k.                                      \tag{1}
```
Indeed $p$ is the first baseline index reaching $M$ or the preceding
one, so the first bound follows from the seven-row estimates. The
chosen word has at most eight nonunit letters, with internal score
$z_0\le140$. Its score is
$`[p(p-i)-\nu(\nu-i)]/(2i)+z_0`$. Since $`H_i(p-1)<M`$,
```math
\nu(\nu-i)\lt 2p-i-1+2iz_0.
```
This gives (1), using $0\le(i-1)\nu-W\le8i(i-2)$ and the fact
that splitting one main into $i$ unit labels saves cost and loses
$\nu$ points. Thus the score excess is less than $\nu$, also
excluding $W=0$. Every fixed-tail main count satisfies
$`|m-k/\sqrt i|<40`$ by the same index bounds and the displayed tails.

We need one lower bound for $w=W_h^2/k$ when an integer row $h$
ties a reciprocal row $h+1$ with $j$ lows. It is
```math
w\ge J:=j(h-1).                        \tag{2}
```
This also holds for $h=2$ and row 3 of type $G$, with $j=1$.
In fact the strictly ordered slopes of the normalized prices in the
seven-row proof imply that at zero row $h$ was dearer. Put
$B=\sqrt{2M}$. By the excess
bound above,
```math
\frac{p_h}{\sqrt h}
\le B+\frac{\sqrt h}2+\frac{\nu^2/h+\nu+h/4}{2B}
\le B+\frac{\sqrt h}2+\frac{w}{2h(h-1)^2}+.0001 .
```
For the last step use $`B>k-1`$, (1) and
$`0\le\nu-W_h/(h-1)<47`$. At index $p'$ of the other row,
$M\le H_{h+1}(p')+3$. Its ordinary price is therefore at least
```math
B+\frac{\sqrt{h+1}}2+\frac{j}{h\sqrt{h+1}}-4/k,
```
since the offset for $G$ is larger than the one for a single low.
Comparison gives (2) directly for $h=2,3,5$, the only possibilities.

## 2. A disk about zero

On $`|s|\le.001`$ use the analytic square roots positive at zero as
reference branches. In row $i$ the principal sign is the sign of
$r_i$ relative to this choice. For a positive principal sign and
arbitrary secondary sign,
```math
|F_i-1|\lt .001,\qquad
|F_i'+1/(2i)|\lt .0003 .
```
The derivative error is below $4\cdot10^{-6}$ on $`|s|\le3\cdot10^{-9}`$.
Indeed an integer row has derivative
$`-n_i/(2kr_i)-W_i/(2kr_i^3)`$, so (1) applies. For a fixed tail
its part after $m r_i$ has modulus below 40 on $`|s|\le1/2`$ by
the table, and derivative below 100 on the smaller disk by Cauchy's
estimate. For the leading term use
$`|(r_i/\sqrt i)''|\le1/(4\sqrt i(i-.001)^{3/2})`$.

In particular no signed difference of two distinct rows is identically
zero, by the values for opposite principal signs and the derivatives
for equal signs. Multiplying a price difference over radical signs
gives a nonzero rational function over $\mathbb Q$. A tie thus forces
$c$ algebraic. Choose a conjugate $s\ne c$ and extend the embedding
to all radicals, so the same three prices agree there.

Suppose $`|s|\le.001`$. The three principal signs agree by the value
bound. Reverse all signs if needed. Let $L_i$ be zero unless a
secondary sign changes, in which case it is the secondary term at zero.
The possibilities are

| $i$ | Nonzero $L_i$ |
|---:|---|
| 1 | $13/\sqrt5,4\sqrt5$ |
| 2 | $17/\sqrt5,22/\sqrt5,25/\sqrt5,30/\sqrt5$ |
| 3 | $7\sqrt6/3$ |
| 5 | $3\sqrt2,4\sqrt2$ |

For $X=k(s-c)$ integrate along the reference branches from $c$ to
$s$, then subtract twice any secondary term that changes sign. This gives
```math
t_i(s)-t_i(c)=-X/(2i)-2L_i+E_i,\qquad
|E_i|\le .0003|X|+200|s|.
```
The left sides agree. Since the half-reciprocals differ by at least
$1/84$, $`|X|/84\le27+.0006|X|+.4`$, whence $`|X|<2500`$.
Now $`|s|<3\cdot10^{-9}`$ and the improved derivative bound gives
$`|E_i|<.011`$. If all $L_i=0$ the original derivative bound alone
excludes $s\ne c$, since the signed branches did not change.

Otherwise order the labels $`i<j<l`$ and put
$\omega=i(l-j)/(j(l-i))$. Eliminating the common difference and
$X$ gives
```math
|L_j-\omega L_i-(1-\omega)L_l|\lt .011 .
```
In fact this quantity exceeds $.05$.

* For $L_j=0$ both coefficients are at least $1/36$.
* For $j=2$ with $`L_2>0`$, label 5 is absent, and label 3 if
  present cannot change its secondary sign since all three of
  $`r_1,r_2,r_3`$ then have positive principal signs. Thus $L_l=0$
  and $`\omega L_1<4.5`$.
* For $j=3$ with $`L_3>0`$, if $l=5$ then $L_i=0$ because $r_5$
  has positive sign, and $`7\sqrt6/3-4\sqrt2>.05`$. Otherwise
  $L_l=0$. For $i=1$ one has $`\omega L_1<2`$, and for $i=2$
  the three weights $1/3,1/2,8/15$ give distances from $7\sqrt6/3$
  exceeding $.12$ by the table.
* For $j=5$ with $`L_5>0`$, the only possible other nonzero term
  is $L_3$, with coefficient at most $3/10$.

## 3. Localizing the remaining conjugates

Assume $`|s|>.001`$ and write $\delta=10^{-5}$. Call a row regular
if $`|d-s|\ge\delta`$ at each radical index $d$ in its denominators.
For every regular row,
```math
|F_i^2-(1-s/i)|\lt .006|s|.                         \tag{3}
```
For integer rows use the exact difference
```math
\frac{p_i^2}{ik^2}-1+s\left(\frac1i-\frac{n_i^2}{k^2}\right)
       +\frac{W_i^2s}{k^2i(i-s)}
```
and (1). For fixed tails put $`H=1+|s|`$. We have $`|r_j|\le3\sqrt H`$
and $`|r_a/r_d|\le\sqrt{1+6/\delta}<775`$ at a regular denominator.
The table then gives
$`|F_i-r_i/\sqrt i|\le2.5\cdot10^6\sqrt H/k`$.
In particular the reciprocal term uses
$`r_1^2/r_{i-1}^2=1-(i-2)/(i-1-s)`$ with $j(i-2)\le8$.
Squaring and using $`H\le1001|s|`$ gives (3).

Two regular rows cannot agree since $1/i$ differ by at least $1/42$.
Thus $`|h-s|<\delta`$ for a unique index $h$ occurring in at least
two denominators. The possible labels with such a denominator are
```math
2:\{2,3\},\qquad 3:\{3,4\},\qquad 4:\{4,5\},\qquad
5:\{1,2,5,6\}.
```
Put $v=1/(kr_h)$, $z=1/(k(h-s))$, so $`|v|=\sqrt{|z|/k}`$.
Call a row weak here if it is neither integer row $h$ nor
reciprocal row $h+1$. The following estimates follow directly
from the price table.

* Regular rows satisfy $`|F_i^2-(1-h/i)|<.0001`$ by the preceding
  calculation with all denominator distances at least $1-\delta$.
* A weak fixed-tail row satisfies
  $`|F_i-r_i/\sqrt i|\le10^{-8}+8|v|`$.
  The only unbounded terms are multiples of $v$ with coefficient
  at most 7 in modulus, including $`2r_1r_3`$ or $`r_1r_2`$ for $G$.
  For the reciprocal type at its own index use
  $`r_{i-1}^2/r_i=r_i-1/r_i`$.
  The other denominators are at distance at least $1-\delta$.
  In particular if $`|z|\le256`$ then every weak row satisfies
  $`|F_i^2-(1-h/i)|<.001`$.
* Integer row $h$ satisfies
  $`|F_h^2-wz|<.00004`$, by expanding
  $`(n_h r_h/k-W_h v)^2`$ and using (1).
* For reciprocal row $h+1$, with $u=1/\sqrt{h+1}$, one has
  $`|F_{h+1}\mp(u-Jz)|<.00001`$ for one sign. Indeed its expression
  is $`r_{h+1}((m+j)/k-Jz)+a(h-s)/(kr_{h+1})`$ and the square
  root of $1+h-s$ near 1 differs from 1 by at most $`|h-s|`$.

## 4. Excluding the poles

If the reciprocal row occurs, every other price divided by $k$ has
modulus at most $`3+14\sqrt{|z|}`$. Hence $`|z|<256`$.
Two weak rows would contradict their different leading squares,
so integer row $h$ occurs as well. Write $l$ for the third label
and $D=1-h/l$. Comparing both squares with that of row $l$ gives
```math
|wz-D|\lt .002,\qquad |(u-Jz)^2-D|\lt .002 .
```
By (2), $`0<J/w\le1`$, so
$`|(u-JD/w)^2-D|<.022`$ using $`|D|\le4`$. This real comparison
excludes $`D<0`$ since then $`|D|\ge1/4`$. Otherwise $l\ge h+2$,
$D\ge2/(h+2)$ and $1-D\ge2/7$. Thus
$`(u-JD/w)^2\le\max(u^2,D^2)<D-.08`$, also impossible.

Without the reciprocal row only $h=2,5$ remain. At 2 we need
integer row 2 and type $G$ in row 3. The regular third row and
(2) give $`|z|<2`$, again leaving two weak rows with different squares.

At 5 the only possible nonregular prices, divided by $k$, are as
follows, with $\mathrm i^2=-1$ and $\sigma_i=\pm1$.
```math
\begin{array}{c|c|c}
 i & \text{approximation} & \text{absolute error below}\\ \hline
 1 & 2\sigma_1\mathrm i-2v & .00001\\
 2 & \sqrt{3/2}\,\sigma_2\mathrm i-3v & .00001\\
 5 & -b v & .002
\end{array}
```
Here $b$ is the positive integer $W_5,a$ or $3$ for integer,
reciprocal or $E$ type. These bounds use $`r_3^2=r_5^2-2`$,
$`r_2^2=r_5^2-3`$, $`r_4^2=r_5^2-1`$ and $`|r_5|<\sqrt\delta`$.
Write $Y$ for the common divided price.

If the first two are nonregular, $`Y=3F_1-2F_2`$ lies within
$.00005$ of $`\mathrm i(6\sigma_1-2\sqrt{3/2}\,\sigma_2)`$.
Its magnitude exceeds 3.5, so the third must be nonregular too.
Eliminating $v$ with row 5 gives
$`|(1-2/b)Y-2\sigma_1\mathrm i|<.0041`$.
But $(1-2/b)(6\pm2\sqrt{3/2})$ differs from 2 by more than
$.12$ for every positive integer $b$, by monotonicity and the
neighboring integers $2,3$ or $4,5$.

Finally suppose row 5 and just one of the first two are nonregular.
The remaining label $l$ has
$`\big||Y|-\sqrt{|1-5/l|}\big|<.001`$ by its regular square bound.
With row 1, $`|(1-2/b)Y-2\sigma_1\mathrm i|<.0041`$ contradicts
$`|Y|\le\sqrt{3/2}+.001`$. With row 2 we would need
```math
\left||1-3/b|\sqrt{|1-5/l|}-\sqrt{3/2}\right|\lt .009 .
```
For $b=1,2$ the possible labels $1,3,4,6,7$ give gaps above $.15$.
For $b\ge3$ only $l=1$ could suffice. The nearest values of
$2-6/b$ bracketing $\sqrt{3/2}$ occur at $b=7,8$, both more
than $.025$ away. This excludes the last case.
