# A first exact block from one bounded interval

Use the normalized notation of the [uniform catalogue](../stability/uniform-catalogue.md).
Put $`Q_j=\sqrt{a_j}`$, $a_j=(j-c)/(1-c)$, $\delta=c/(1-c)$,
$f(v)=\lfloor(1-c)v+c\rfloor$ and $\ell(v)=v-f(v)$.

**Proposition.** Suppose $k\ge10^{12}$ and $`0<ck<24/7`$.
Take a maximum-score vector of minimum mass for a budget in $`[k,k+1)`$,
omitting zeros. Then at least one of the following holds.

1. For $`d\in\{2,3,5,6,7\}`$, exact copies of $Q_d$ have total mass
   at least $0.1k$.
2. The stable term or one of the four fixed tails of row 4 attains
   the optimum. For $ck\ge2$ only the stable term is needed here.

The first alternative has a [separate tail reduction](mixed-rescaling.md).
The main point of this proof is to keep the diagonal and internal losses
of the omitted coordinates in the estimate for the rounding error.

## 1. A common system of labels up to 80

Write $T=k+u$ for the actual mass, $B$ for the score and $\lambda=ck$.
We have $T\ge k$ by $B\ge C(k)$ and $2B\le T(T-1)$, the
[sampling inequality](../seven-rows.md). The row-2 construction with
$\lfloor2T/Q_2\rfloor$ units gives

```math
D=T^2-2B=\sum_i y_i^2+2\sum_{i\lt j}\ell(y_i y_j)
\le\min\{3k+1,(2\sqrt2+\lambda/2)k+20\}.
```

Indeed its score is at least $`T^2/Q_2^2-2T/Q_2`$. We use the usual
tight-edge multipliers, whose incident sums are the coordinates.

Some interval $`[Q_j,Q_{j+1})`$, $1\le j\le8$, carries mass at least
$0.01k$. Otherwise the mass $P$ on $`[1,Q_9)`$ is below $0.08k$.
The mass below one is at most $`\sqrt D<2\sqrt k`$ by its internal
losses. Thus the mass $V$ on $`[1,\infty)`$ is at least $0.999998k$,
on at most $`(V+2P)/3<0.387k`$ vertices. Since $\ell(v)\ge c(v-1)$,

```math
D\ge (1-c)(3V-2P)+c(V^2-(V+2P)^2/9)
\gt (2.839+0.84\lambda)k,
```

contradicting the row-2 bound.

In the selected interval all pairs score $j$. Its count exceeds
$0.0033k$ and $\sum(y_i-\sqrt j)\le455$ by the mutual losses.
Therefore more than $0.0017k$ entries there lie within $3\cdot10^{-7}$
of $\sqrt j$. Call this set $P_0$. By averaging choose $t\in P_0$
with $`\sum_i\ell(t y_i)\le1800`$, including its diagonal term.

Write $j=d h^2$ with $d$ squarefree. For $1\le y_i\le80$ first
retain only $\ell(t y_i)\le0.0002$. Write
$`p_i=f(t y_i)`$ and $`s_i=p_i/\sqrt j`$. Then

```math
|y_i-s_i|\le0.000224,\qquad
|y_i y_l-s_i s_l|\lt 0.036 .
```

Within one residue class of $p_i\bmod j$ with $j\nmid p_i^2$, each
pair incurs loss at least $`1/j-0.036>0.08`$. Their counts $n_r$ satisfy
$`0.08\sum_r n_r(n_r-1)\le D`$ and $\sum n_r\le T$, giving at most
$18\sqrt k$ discarded vertices by Cauchy–Schwarz. Every remaining
label is $`s_i=m_i\sqrt d`$ with positive integer $m_i$.
Discard also $`y_i<Q_{s_i^2}`$. Any pair of discarded entries in this
last step has product below $`a_{s_i s_l}`$, since
$(rs-c)^2-(r^2-c)(s^2-c)=c(r-s)^2$. Its loss exceeds $0.96$,
so there are at most $2\sqrt k$ such entries.

Use as $G$ all vertices of size at most 80 satisfying
$`Q_{s_i^2}\le y_i\le s_i+0.00023`$ for one such label $`s_i=m_i\sqrt d`$.
The mass $W$ outside $G$ satisfies

```math
W_{\le80}\le2\sqrt k+80(1800/0.0002+20\sqrt k)\lt 0.0024k,
\qquad W_{\gt 80}\le D/80,\qquad W\lt 0.04k.
```

## 2. Charging the omitted coordinates

We give the estimate for any such collection $G$ with
$`y_i y_l<s_i s_l+1`$ on its internal pairs. Put $`v_i=y_i-s_i`$,
$`U=\sum_G v_i`$, $`A=\sum_G s_i`$, $W=T-A-U$ and

```math
D_W=\sum_{i\notin G}y_i^2+2\sum_{i\lt l,\ i,l\notin G}\ell(y_i y_l),
\qquad
R_i=\sum_{l\notin G}\ell(y_i y_l)-\{y_i W\}\ge0\quad(i\in G).
```

Here $H$ denotes the sum of labels with $m_i\ge2$ for $`d>1`$,
or $m_i\ge3$ for $d=1$. We claim

```math
D_W+\tfrac23 H+2\sum_G R_i\le5W+17/4 \tag{1}
```

when $d=1$, or when $`d>1`$ and $H\ge4.1dW$.

Let $I=u-(B-C(k))/k$, $b=T(1-\sqrt d/Q_d)$, $X=dT/Q_d$,
$`L_0=(\sqrt d-1)/2+b+\{X\}/\sqrt d`$, and $L=\min(u,L_0)$.
Then $I\le L+1/k$ by comparing with $H_d(\lfloor X\rfloor)$ as in
[the row bound](../scaling/finite-concentration.md#2-costs-of-the-rows-including-rounding).
For $d=1$ simply take $b=0$, $L=L_0=u$. From $2kI=D-k-u^2$
and the internal score bounds,

```math
2kI\ge
2\sum_G s_i\left(\frac{s_i-1}2+U+\frac{\{y_iW\}}{s_i}\right)
+D_W-W+U^2-U+u-u^2+2\sum_G R_i .
```

If $`v_iW\le s_i(U-b)`$, we can compare floors using
$`y_iW\equiv s_i(T-U)+v_iW\bmod1`$. The bracket is then at least

```math
L_0+\frac{(m_i-1)\sqrt d}2-\frac{\lfloor m_i\{X\}\rfloor}{m_i\sqrt d}.
```

This is at least $L_0$ and exceeds it by at least $1/3$ on the
labels counted in $H$. Provided $U\ge b$, a failing row loses at most
one after multiplication by $s_i$, since it can lose at most one
fractional part. For $d=1$ the sum of labels on failing rows is
at most $W$, by summing $`s_i U<v_iW`$.

For $`d>1`$ put $`\alpha_j=1-\sqrt j/Q_j`$. We have
$\alpha_d\le0.501c$ and
$`\alpha_{m^2d}-\alpha_d\ge0.3749c/d`$ for $m\ge2$, by differentiating
$(1-x)^{-1/2}$. Thus

```math
U-b\ge0.3749cH/d-0.501cW\ge\delta W .
```

Every failing row has $`v_i>\delta s_i`$, so cannot meet $G$ tightly.
Its product with any member lies strictly between the thresholds for
$`s_i s_l`$ and $`s_i s_l+1`$. The multiplier condition therefore bounds
the mass of all failing rows by $W$. This proves the same bound on their
number in both cases. Substituting and using $(k-A)L\le W+U$
(since $k-A=W+U-u$ and $0\le L\le1$)
and $3U-U^2\le9/4$ proves (1).

## 3. The noninteger case

For the first set $G$, $`A>0.959k`$ by its definition and $`U<2`$ by
$2AU\le D$. If $d\ge5$ the diagonal alone gives
$\sqrt d(A+H)\le D$, so $`W+H<0.43k`$. If $d=2,3$ and (1)
applies, then $`W+H\le8.5W+51/8<0.35k`$.
Otherwise $`W+H<(1+4.1d)W`$. The diagonal bound
$`80W_{>80}+\sqrt d A\le D`$ gives $`W<0.023k`$ when $d=2$
and $`W<0.0195k`$ when $d=3$. Again $`W+H<0.35k`$.

The mass outside the first label is at most $W+H+U$.
All members of this first label strictly above $Q_d$ have no tight
neighbor inside it. By the multipliers the exact copies of $Q_d$
therefore carry mass at least $`T-2(W+H+U)>0.1k`$.

## 4. The integer case

Here $\sqrt j$ is 1 or 2. Reapply (1), now with the five labels
$s=1,\ldots,5$ and intervals $`[Q_{s^2},s+0.05]`$. Internal products
still satisfy $`y_i y_l<s_i s_l+1`$ and all of $P_0$ are retained.

Split the omitted entries into mass $l$ below one, mass $V$ at
least six, and three types in $`[1,6)`$.

* Count by $a$ those within $`[-0.0001,0.02]`$ of an integer.
  They lie below their thresholds, so mutual losses exceed $0.9$.
* Count by $b'$ those within the same deviations of a nonintegral
  half-integer. Their products differ from the ideal products by
  between $-0.002$ and $0.221$, so their mutual losses exceed $0.2$.
* Each of the remaining $N$ entries incurs a loss of at least $0.01$
  against every member of $P_0$. Indeed a smaller loss forces the
  entry into one of the preceding two ranges.

In particular (1) gives

```math
\begin{aligned}
V+\tfrac23H+0.0034k(0.01N-1)_+
&\le5l-l^2+30a-0.9a^2+30b'-0.2(b')^2+30N+17/4\\
&\le1386+30N .
\end{aligned}
```

Hence $N\le100$, $V\le4386$, $H\le6579$ and, by the first line,
$l\le70$, $a\le100$, $b'\le250$. Thus $`W<7200`$ and $`U<2`$
as before. Discard labels above two and entries with $`v_i>\delta s_i`$.
The latter have total mass at most $W$ by the same tight-edge argument.
We are left with groups on labels one and two and outside mass below
$`2W+H+U<22000`$.

Apply the **proof** of the [integer argument](integer-catalogue.md)
at budget $T$, taking $G_j$ to be all members of
$`[Q_{j^2},j(1+\delta)]`$, $j=1,2$. These intervals replace its
original narrower ones and contain the surviving groups. Assume
strict improvement over the stable term and any applicable row-4
tails. The comparison with the row-2 baseline only needs the weak
inequality $`B\ge H_2(\lfloor 2T/Q_2\rfloor)`$, valid by maximality.
In Section 2 there the outside mass now obeys $W'\le2.2\cdot10^{-8}k$.
In the mixed case $`U'>0.002ck`$ on the retained groups, and the median
has $t-1\le\delta$, so $`(t-1)W'<0.01U'`$. Also
$`(2r+4)W'<m_1r/2`$ for $r\ge1$ since $`m_1>0.99\cdot10^{-6}k`$.
The pointwise product error is now bounded by
$`2\delta\max y_i<16/\sqrt k\le0.000016`$.
Thus $`E<1-10^{-4}`$ still precludes two simultaneous gains at a
label-two row. The transfer requires only $`9\delta<0.99U'`$.
In Section 3 we have $`2(10^{-6}k+W')<2.1\cdot10^{-6}k`$,
so the estimates through (3) there, using $`\delta<4/k`$, remain valid.
The reverse reduction depends only on that error bound.
This proves the second alternative including the shifted row at 2.
