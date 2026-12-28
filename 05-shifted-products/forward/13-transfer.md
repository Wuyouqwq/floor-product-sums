# XIII B. Transferring a two-value construction from a demand graph

Use the normalized notation of [Part I](01-stable.md).
Take $k\ge9$, $0\le c\le1/8$, $ck\le6-2\sqrt2$, and fix a target
$B=C(k)+j$ with $1\le j\le k$. The upper bound $k+1$ comes
from the list of $k+1$ ones. Write
```math
a=\sqrt2,\quad H=\sqrt3,\quad s=a-1/2,\quad r=\sqrt{a_2(c)},
\quad t=r/a,\quad K=49/20 .
```
Let $M(c)$ be the minimum mass for score at least $B$ and $L(c)$
the minimum over lists made of $r$ and $1/r$ alone. Write
$U(c)=k+\min(1,\tau_j(c))$ with $\tau_j=1$ for $j\ge3$.
Define the elementary prices
```math
R=\frac{H+\sqrt{8B-34/5}}2,\qquad
h=2s+2\sqrt{(H-a)R+s^2-K},\qquad Z(c)=h+(R-h)t .
```

**Theorem.** For every such target,
```math
\boxed{\quad
\min\{U(c),L(c),Z(c)\}\le M(c)\le\min\{U(c),L(c)\}.
\quad} \tag{1}
```
Thus, if a budget $T=k+u$ has an attained score $B-1$ and neither
the stable nor the two-value candidates reach $B$, the single
strict test $`T<Z(c)`$ proves exactness. In particular the score
is given by the stable and two-value candidates throughout
$`T<Z(c)`$ for $j=1$, since $Z$ increases with the target. The
ordinary and extra $d=2$ levels suffice as explained in the
[middle-row bound](13-middle.md).

For fixed $j$, uniformly for bounded $ck$ in this range,
```math
Z(c)=k+\frac{\sqrt3-1}2+\frac{ck}4
      -\frac{ck\sqrt{\sqrt3-\sqrt2}}{2\sqrt k}+O_j(1/k).
```
At $c=0$, $`R>k+(\sqrt3-1)/2`$. More precisely $R$ is the positive
root of $Y^2-2B=HY-K$. The other price $h$ is positive and below
$R$ for $R\ge9$. We prove (1) by following a **fixed** graph
back to zero shift. Its minimum there need not maximize the score.

## 1. A transfer lemma

Fix a finite graph of positive integer edge demands of sum at
least $B$, omitting isolated vertices. Suppose its minimum mass
at zero shift is $`Y<k+1`$ and $Y\le R$. We claim that **every**
shifted realization has mass at least $L(c)$.

Choose a minimum realization $x$ at zero. Its actual ordinary score
$B_x$ may exceed the demand sum. Write $D=Y^2-2B_x$. Then
$`k<Y`$ by the elementary diagonal bound, and
```math
D\le HY-K.
```
Also $E=Y-\sum\lfloor x_i\rfloor\ge1+Y-k$. Indeed if the label
sum is $k$, Part I gives $j\le2$ and $`Y\ge k+\tau_1(0)>k+.81`$.
But for $j=1,2$ direct substitution gives respectively $`R<k+.4`$
and $`R<k+.55`$.

In logarithmic coordinates there are nonnegative weights
$\lambda_e$ on tight edges with incident sums $x_i$. Let $n$ count
the exact ones, $b$ the exact copies of $a$, and $S$ the mass below
one. Use the unequal-pair estimate in
[Part IX, supplement, Section 3](09-sharp.md) at **zero**
shift. In this case all tight unequal pairs of product 2 have
larger endpoint strictly below 2. The estimate uses only the
weights and ordered losses within the smaller and larger endpoint
sets, leaving a shortfall below $.93$. It applies to the fixed
graph because the weights need only be supported on tight positive
edges. With $`E_2=\sum_{x_i\ne1}(a x_i-\lfloor a x_i\rfloor)`$, it gives
```math
D\ge HY-(H-1/2)^2-.93-(H-a)ab+2bE_2+n(1+2E-H).
```
Here the lows, the high weight paired to them, and the remaining
high weight first give $S^2+S+H(Y-n-2S)$ before completing the
square. The ones contribute $n(1+2E)$ exactly.

Since $`(H-1/2)^2+.93<K`$, we have $`b>0`$. Also $n=0$: otherwise
the last term is at least $`(3-H)E\ge(3-H)b(a-1)>(H-a)ab`$.
Consequently
```math
E_2\lt (H-a)a/2\lt .225 .
```
By Section 1 of the same supplement replace each label
$`b_i=\lfloor a x_i\rfloor`$ by $\lfloor b_i/2\rfloor$ copies
of $a$ and a reciprocal when odd. This yields $N$ main entries
and $l$ reciprocals with
```math
N(N+l-1)\ge B,\qquad aY=2N+l+E_2,\qquad aS\le l+E_2 .
```
All highs have label at least two, because $`a-1>.225`$.

**An oversized label.** Let $Y'$ be the mass of any realization
at shift $c$. As in [the growth lemma](13-growth.md), apply AM–GM
to the ratios of new to old coordinates with weights $\lambda_e$.
Each tight edge of demand $d$ contributes at least
$`2\lambda_e\sqrt{a_d(c)/d}`$. The multiplier is at least $t$ on
high pairs and at least 1 on mixed pairs.

If $b_i\ge3$, the tight high edges at $i$ have demand at least
three. Their multiplier exceeds or equals $t+(t-1)/4$, by
$a_3(c)/3=1+4(t^2-1)/3$ and $`t<1.04`$. The mixed edges at $i$
meeting a low of label one have demand at least two and multiplier
at least $t$. The total incident weight in these two cases is
at least $`x_i-E_2/a\ge(3-E_2)/a>1.9`$. Therefore
```math
\begin{aligned}
Y'&\ge tY-2(t-1)S+.95(t-1),\\
Y'-(Nr+l/r)
&\ge (2-t)E_2/a+(t-1)\big(.95-(t-1)l/(at)\big)\ge0.
\end{aligned}
```
In the last line use $l\le aY$ and
$`(t-1)(k+1)\le c(k+1)/(4(1-c))<.95`$.

**Labels at most two.** A label zero would have no positive
edge, since all coordinates are at most $(2+.225)/a$ and that
entry is below $.225/a$. Every high is at least $a$, and every
low at least $1/a$. High products are below 3 and mixed products
below 2. Thus a term strictly above its replacement cannot lie on
a tight edge. All entries must already be the two values.

Let $m$ be the difference between $N(N+l-1)$ and the demand sum.
If $m\ge l$, use $N-1,l+2$ instead. This costs exactly $l$ points
and saves $r-2/r=a(t-1)(1+1/t)$. The preceding bound for $Y'$
without the $.95(t-1)$ term suffices, since
$`(t-1)l/(at)<.95`$.

Suppose $`m<l`$. On the $N$ highs the demand-two graph is missing
at most $m$ edges. We show it has a fractional perfect matching.
First
```math
(S-s)^2\le (H-a)Y+s^2-K,
```
by $D\ge S^2+S+a(Y-2S)$. Thus $`S<Y/3`$ for $Y\ge9$, by squaring.
It follows that $`l<N`$ and $N\ge5$. When $N=5$, $l\le3$ since
$l=4$ would violate this last square bound.

If an independent set of size $i$ has fewer than $i$ neighbors,
the number of missing edges is at least
```math
\binom i2+i\max(0,N-2i+1)
\ge\min\{N-1,(N^2-1)/8\}.
```
Use concavity up to $(N+1)/2$ and monotonicity afterwards. This
exceeds $m\le N-2$ for $N\ge6$, and exceeds $m\le2$ for $N=5$.
The bipartite double cover therefore satisfies Hall's condition:
from any deficient set $I$ one could obtain a deficient independent
set $I\setminus N(I)$. Symmetrizing a perfect matching gives
nonnegative edge weights on the demand-two graph with incident
sums one.

At the deformed list $r,1/r$, all formerly tight edges remain
tight. Scale the old multipliers by $1/t$, then add
$a(t-1/t)$ times these new matching weights. The incident sums
are now exactly the new coordinates. AM–GM on the ratios proves
minimality, hence $Y'\ge Nr+l/r$. This proves the transfer lemma.

## 2. Higher zero-shift costs

It suffices to consider $`c>0`$ and $`M(c)<U(c)`$, the case $c=0$
following directly from the transfer lemma. Fix the graph of a
minimum shifted realization. Its minimum mass $Y$ at zero is
below $k+1$. For $Y\le R$ the lemma applies, so assume $`Y>R`$.
In particular $`R<k+1`$.

For $w\ge R$ put
```math
H_0(w)=2s+2\sqrt{w^2-2B-aw+s^2}.
```
Then $H_0(R)=h$. If $`Y<U(0)`$, the support estimate (3)–(4)
of [the growth lemma](13-growth.md) gives
```math
M(c)\ge tY-(t-1)H_0(Y).
```
The proof of those two inequalities uses only the integer estimate
for the ones and the diagonal and holds unchanged for $k\ge9$.
This right side increases with $`Y\in[R,k+1]`$. Indeed its derivative
is positive by
```math
(1-1/t)(2Y-a)
\le\min\{(k+1)/14,1.9\}
\lt \sqrt{.317k-1.62}\lt \sqrt{R^2-2B-aR+s^2}.
```
Check the middle strict inequality by squaring at $9,18$ and
concavity between them, then use the constant bound above 18.
This proves the lower bound $Z(c)$.

Finally suppose $Y\ge U(0)$, possible only for $j=1,2$. Apply the
last-crossing argument of the growth lemma to this fixed graph
with $`H_1=H_0(k+1)`$. At the left endpoint of its final interval
below the cap the cost equals that cap. Since $U$ is concave in
$r$, the argument gives
```math
M(c)\ge\min\{U(c),\,tU(0)-(t-1)H_1\}.
```
For these two targets $`U(0)-R>1/3`$ by the bounds on $R$ in
Section 1. Moreover
```math
H_1-h\le2(\sqrt{3-a}-\sqrt{.137})\sqrt k\lt 1.8\sqrt k,
\qquad
(1-1/t)(H_1-h)\le1.8\sqrt{.95/28}\lt 1/3 .
```
Here $`(H-a)R+s^2-K>.317k-1.62\ge.137k`$ and
$`t-1\le\min\{1/28,.95/(k+1)\}`$. Thus $tU(0)-(t-1)H_1\ge Z(c)$.
This proves (1).
