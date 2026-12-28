# The integer cases for every minimum-sum vector

Use normalized coordinates, $a_i=(i-c)/(1-c)$, $`Q_d=\sqrt{a_d}`$,
$\delta=c/(1-c)$, $f(v)=\lfloor(1-c)v+c\rfloor$ and $C(k)=\binom k2$.
Fix a target $M=C(k)+j$, $1\le j\le k$, and write $T$ for the minimum
sum giving score at least $M$. Consider **any** vector of sum $T$
and score $B\ge M$, ignoring permutations and zeros.

**Theorem.** If $k\ge10^{12}$ and $`0<ck\le4`$, each such vector
satisfies one of the following descriptions.

* For some $`d\in\{2,3,5,6,7\}`$, exact copies of $Q_d$ have total
  mass at least $0.1k$.
* It is the row 4 vector in the table below, possible only for
  $j\le2$ and $`ck<2`$.
* It is the stable vector in the table below.

Write $Q=Q_4$, $h=a_3/Q$, $l=1/h$. For row 4 put $a=j+1$ if $k$
is odd and $a=j+3$ otherwise, and $n'=(2k+1-3a-j)/4$.
Brackets indicate multiplicities.

| Target increment | Stable vector | Row 4 vector |
|---:|---|---|
| $1$ | $`(1^{[k-5]},Q_5^{[2]},a_3/Q_5)`$ | $`(Q^{[n']},h^{[a]},l)`$ |
| $2$ | $`(1^{[k-8]},Q_5^{[4]})`$ | $`(Q^{[n']},h^{[a]},l^{[2]})`$ |
| $3\le j\le k$ | $`1^{[k+1]}`$ | |

A table entry is optimal exactly when its sum is $T$. This allows
ties with other rows. The assertion applies even if $B$ is below the
maximum at budget $T$, including at $T=k+1$. It does not require an
exact hit on $M$.

## 1. Left limits and the endpoint of the tail bound

The [sampling inequality](../finite-method.md) and $k+1$ ones give
$`k<T=k+u\le k+1`$. Write $\lambda=ck$ and
```math
\lfloor x\rfloor_-=\lceil x\rceil-1,\qquad
\{x\}_-=x-\lfloor x\rfloor_-\in(0,1].
```
Every strictly cheaper vector scores less than $M$. For
$`d\in\{2,3,5,6,7\}`$ put $`X_d=dT/Q_d`$ and $`p=\lfloor X_d\rfloor_-`$.
The ordinary baseline at index $p$ uses $\lfloor p/d\rfloor$
copies of $Q_d$ and $r=p\bmod d$ copies of $1/Q_d$. Its sum is at
most $`pQ_d/d<T`$, so
```math
B\ge M\gt H_d(p)=\frac{p(p-d)+r(d-r)}{2d}.
```
The given vector minimizes the sum for its own full edge demands.
It therefore has the [tight-edge weights](../finite-method.md),
and every vertex has a positive edge. Put
```math
D=T^2-2B,\qquad I=u-(B-C(k))/k,\qquad 2kI=D-k-u^2.
```
Since $`B>C(k)`$ and $p\ge X_2-1$ in row 2,
```math
D\le\min\{3k+1,(2\sqrt2+\lambda/2)k+20\},\qquad
I\le\sqrt2-\tfrac12+\lambda/4+20/k. \tag{1}
```
Indeed $`H_2(p)\ge T^2/Q_2^2-2T/Q_2`$ and
$1-2/Q_2^2=c/(2-c)$.

We need a closed endpoint in the [two-point bound](two-point-bound.md).
For **any** positive shift and any finite positive vector let
$`b_i=f(y_i)`$, $`e_i=y_i-b_i`$, $A=\sum b_i$ and $E=\sum e_i$.
Then
```math
E\le1\quad\Longrightarrow\quad B-C(A)\le2. \tag{2}
```
Indeed
```math
B-C(A)=\sum_{i\lt s}\big(f(y_i y_s)-b_i b_s\big)-\sum_i C(b_i).
```
It suffices to treat $E=1$. Zero error forces $y_i=1$.
If one error equals one, every other entry is a one and the gain
is $-C(b_i)$ for that exceptional index. Otherwise all $`e_i<1`$.
Use the ordinary floor on
```math
z_i=\max(1,b_i)+\beta e_i
```
with $`\beta<1`$ sufficiently close to one. The diagonal costs
$C(b_i)$ are unchanged. Every old positive pair gain
$`q-b_i b_s`$, $`q=f(y_i y_s)`$, persists.

* With both parts positive, $q\ge2$ implies $`y_i y_s\ge a_q>q`$.
* Two zero parts cannot score. A zero part cannot score against
  a one part since $`e_i(1+e_s)<1`$ when $`e_i<1`$ and $`e_i+e_s\le1`$.
  Against $b_s\ge2$ the new limiting product is
  $`(1+y_i)y_s>b_s+q`$, using $`y_s\ge a_{b_s}>b_s`$.

All new ordinary pair gains are nonnegative. The ordinary total
error is $`\beta<1`$, proving (2).

## 2. Many exact ones

Let $n$ count the exact ones and suppose $n\ge0.61k$.
The diagonal and their losses against the
other entries give $D\ge n+2nE$, hence $`E<2`$. In particular
$k-1\le A\le k+1$. With $V=T-n$, expansion off the exact ones gives
$B-C(A)\le VE$. Thus $A=k-1$ would give $`B<C(k)`$.
At $A=k+1$ all entries equal one.

If $A=k$, then $E=u\le1$ and (2) forces $j\le2$.
The two displayed stable vectors attain gains one and two,
respectively, at strictly increasing sums below $k+1$.
Indeed $c\le4\cdot10^{-12}$ is below both crossings in the
[stable formula](../stable-formula.md). Thus $`u<1`$. The equality
cases of the [first](../plusone/first-jump.md) and
[second](two-point-bound.md) jump bounds now give precisely the
displayed vector for $j$. In particular the all-ones case above
requires $j\ge3$.

## 3. Transferring the first-block argument

Assume henceforth $`n<0.61k`$. Apply Section 1 of the
[first-block proof](first-anchor.md). It only uses (1), the
multipliers and $k\le T\le k+1$, so the same labels
$`s_i=m_i\sqrt d`$, $G$, $`A=\sum_G s_i`$, $`v_i=y_i-s_i`$,
$`U=\sum_G v_i`$, $W=T-A-U$, $H$, $D_W$ and $R_i$ are available.
Here $A$ is local to that proof. In particular $`W<0.04k`$ and
$`A>0.959k`$. We detail the change to its rounding step because
equality at an index can occur at any of our prices.

Set $b=T(1-\sqrt d/Q_d)$, $`\theta=\{dT/Q_d\}_-`$,
$L_0=(\sqrt d-1)/2+b+\theta/\sqrt d$ and $L=\min(u,L_0)$.
For $d=1$ this gives $b=0$ and $L=L_0=u$ even at $u=1$.
The baseline comparison in Section 1, expanded as in the
[row estimate](../scaling/finite-concentration.md#2-costs-of-the-rows-including-rounding),
gives $I\le L+1/k$. Compare **ordinary** fractional parts
$`\{y_i W\}`$ with the left limits at the row prices. When
$`v_i W<s_i(U-b)`$ we have
```math
y_i W+s_i A=s_i(T-U)+v_iW\lt m_i dT/Q_d .
```
The left side has fractional part $`\{y_i W\}`$. Comparing its
floor with $`\lfloor m_i dT/Q_d\rfloor_-`$ gives
```math
\frac{s_i-1}{2}+U+\frac{\{y_i W\}}{s_i}
\ \ge\ L_0+\frac{(m_i-1)\sqrt d}{2}
            -\frac{\lfloor m_i\theta\rfloor_-}{m_i\sqrt d}.
```
The extra term remains at least zero, and at least $1/3$ on $H$,
since $`\lfloor m_i\theta\rfloor_-\le m_i-1`$.

When $U\ge b$, a failing row loses at most one in this estimate
after multiplying by $s_i$, since $`\{m_i\theta\}_-\le1`$.

* For $d=1$, $U=0$ would make every retained entry exactly one,
  excluded by $`n<0.61k`$. Summing $`s_iU\le v_iW`$ on failing
  rows bounds their total label mass by $W$.
* For $`d>1`$ the estimate is only needed with $H\ge4.1dW$.
  Then $U-b\ge\delta W$ by Section 2 of the first-block proof,
  using $\delta\le4.001/k$. For $`W>0`$ a failing row has
  $`v_i\ge\delta s_i`$, already enough to preclude tight edges
  within $G$ since $`(1+\delta)s_i s_l>a_{s_i s_l}`$.
  Its multiplier mass, summed over all such rows, is at most $W$.
  If $W=0$ and $`U>b`$, every row passes. If $W=0$ and $U=b$,
  equality in $`U\ge\sum_G y_i(1-s_i/Q_{s_i^2})\ge b`$
  forces only exact $Q_d$ entries, giving the first alternative.

The same substitution in Section 2 there proves
```math
D_W+\tfrac23 H+2\sum_G R_i\le5W+17/4. \tag{3}
```
For $`d>1`$ its Section 3 now gives the claimed $0.1k$ block.
For $d=1$ we first have $H\le7.5W+51/8$, so initial labels
one and two have total mass above $0.658k$. Both are retained in
the second application of (3), on labels one through five and
intervals $`[Q_{s^2},s+0.05]`$. Thus $U=0$ in that application
would again give too many exact ones.

Section 4 there, down through its discarding step, now gives
two groups $G_i$ with $`Q_{i^2}\le y_s\le i(1+\delta)`$ for
$s\in G_i$, $i=1,2$. Their outside mass $W'$ is below
$22000\le2.2\cdot10^{-8}k$. All estimates up to this point
use the shift bound only through the displayed small-$c$ inequalities.

## 4. Excluding a mixture and identifying row 4

We finish using the [integer catalogue](integer-catalogue.md).
If $G_2$ has mass at most $0.01k$, every nonunit in $G_1$
needs all its tight neighbors outside $G_1$, giving mass off the
exact ones at most $2(0.01k+W')$, contrary to $`n<0.61k`$.

Suppose $G_1$ still has mass at least $10^{-6}k$.
Write $U'$ for the sum of deviations from the two labels and
$t$ for the median used in Section 2 of the integer catalogue.
Then $`2>U'>0.002\lambda`$ and $`(t-1)W'\le\delta W'<0.01U'`$.
For its outside errors $`e_s=t y_s-f(t y_s)`$, write
$E'=\sum e_s$ and
$`r=k-|G_1|-2|G_2|-\sum_{s\notin G_1\cup G_2} f(t y_s)`$.
The median argument there gives
```math
E'\le u+r-0.99U',\qquad
B-C(k-r)\le r(k-r)-|G_1|r/2+(2r+4)W'.
```
These inequalities include $u=1$ since $`U'>0`$ supplies the
strict slack in the floor estimate. They force $r\ge0$ and
then $r=0$, using $`|G_1|>0.99\cdot10^{-6}k`$.

Hence $B-C(k)\le4W'$ and $`E'<1-10^{-4}`$.
For $\lambda\ge0.1$ use $`U'>0.002\lambda`$, and otherwise
use $`u\le I+4W'/k<0.94`$ from (1). The individual product
error is bounded by
$`2\delta\max y_s\le2\delta\sqrt{3k+1}<14/\sqrt k`$.
Thus no label-one row can gain and each label-two row gains at
most one, covered by its diagonal cost. As in the median argument,
the ordinary tail $(t y_s)$ off the groups has gain at least
$B-C(k)$. The ordinary jump bounds supply this required gain
with integer-part sum at most eight and error at most $E'$.
Scaling that witness by $1+\delta$ and padding by ones gives
score at least $B$ with sum at most
```math
k+E'+9\delta\le T-0.99U'+9\delta\lt T,
```
impossible even at a tie.

There remains mass below $10^{-6}k$ in $G_1$.
As in Section 3 of the integer catalogue, remove all $N$ exact
copies of $Q$ and put $`V=\sum_{\rm rest} y_s`$,
$`A_4=\sum_{\rm rest} f(Qy_s)`$, $`E_4=QV-A_4`$ and $P=4N+A_4$.
That proof uses only $`B>C(k)`$ and the multipliers to obtain
```math
V\le2(10^{-6}k+W')\lt 2.1\cdot10^{-6}k,\qquad
B\lt  P(P-4)/8+10^{-5}k,\qquad 2T\gt P+E_4+0.73\lambda .
```
Together with $T\le k+1$ these give $P=2k+1$ and $`\lambda<2`$.
Now (1) gives
```math
E_4\le2u-1-0.73\lambda
\le2\sqrt2-2-0.23\lambda+2\cdot10^{-5}+40/k\lt 0.829 .
```
Thus the ordinary main-entry-2 comparison there applies and
$`\eta=B-C(k)\in\{1,2\}`$, $E_4\ge\eta/3$.

Let $T'$ be the table's row 4 price at increment $\eta$.
Its score is $B\ge M$, so $T\le T'$. This is exactly the
weak comparison allowed at the end of Section 4 of the integer
catalogue. In its (3) the middle inequality is weak, while
$`E_4-\eta/3<3\cdot10^{-5}`$ remains strict since
$`A_4<4.3\cdot10^{-6}k`$ and now $`\delta<3/k`$.
Its reverse reduction gives $T\ge T'$ and forces the displayed
vector at equality. Finally the increase from increment one to
two is
```math
h+l-Q=\frac{1-2\delta-2\delta^2}{a_3 Q}\gt 0 .
```
Consequently $`\eta>j`$ would give a strictly cheaper row 4 vector
at the requested target. This proves $\eta=j$ and completes
the classification.
