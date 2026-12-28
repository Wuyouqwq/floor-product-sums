# The second critical shift, in isolation

For arbitrary finite nonnegative lists write
```math
f(v)=\lfloor(1-c)v+c\rfloor,\quad
\delta=c/(1-c),\quad a_j=j+(j-1)\delta,\quad z_j=\sqrt{a_j}\quad (j\ge1).
```
Let $\widehat F_c(k+u)$ maximize $`\sum_{i<j} f(y_i y_j)`$ at $\sum y_i\le k+u$, where $k$ is integral and $`0\le u<1`$. This is the original problem at budget $\sqrt{1-c}(k+u)$. Write $C(s)=s(s-1)/2$.

**Theorem.** For each $`0<c<1`$, uniformly in $u$ for all sufficiently large $k$, the gain over $C(k)$ is at most two. It is two exactly when
```math
u\ge\min\{U,V\},\qquad
U=2z_2+a_3/z_2-4,\qquad V=4z_5-8.
```
When $`\min(U,V)<1`$, the tails of least excess $E$ for gain two are precisely the cheaper of the following two forms, or both at equality, ignoring zeros, ones and permutations. The triple $`(z_2,z_2,a_3/z_2)`$ costs $U$ and four copies of $z_5$ cost $V$ whenever the corresponding price is below one. Thus
```math
\boxed{0\lt c\lt \frac{33-5\sqrt{41}}{32}}
```
is the entire range admitting two. At $c=1/65$ one has $V=1$ but $`U=113/(2\sqrt{129})-4<1`$.

## 1. Two estimates for arbitrary real tails

Set $`b_i=f(y_i),\ e_i=y_i-b_i,\ A=\sum b_i,\ E=\sum e_i`$ and
```math
g_{ij}=f(y_i y_j)-b_i b_j,\qquad K=\sum_{i\lt j}g_{ij}-\sum_i C(b_i).
```
For $k\ge A$, appending $k-A$ ones gives gain $K$ at mass $k+E$. We first treat **every** list with $`E<1,\ K\ge2`$. As $f(v)\le\lfloor v\rfloor$, the labels $b_i$ equal $\lfloor y_i\rfloor$. Since $`a_ba_d-a_{bd}=(b-1)(d-1)\delta(1+\delta)`$ for positive labels,
```math
0\le g_{ij}\le b_i e_j+b_j e_i+e_i e_j .
```
Delete entries while this does not decrease $K$. Each remaining entry must have incident gain at least $C(b_i)+1$.

Call labels 0 and 1 low. The gain $I$ among lows is at most one. Only pairs of labels 1 can gain, each by one at error cost at least $2\sqrt2-2$. Indeed a label 0 of error $x$ gives product below $x(2-x)\le1$ with any low, and two labels 1 have product below $9/4$. Two pairs sharing an entry of error $x$ cost at least $x+2(1-x)/(1+x)\ge1$.

Write $L,T$ for the low and high error totals, $B$ for the sum of high labels, $m$ for the largest label, $r$ for the number of twos, and $`D=\sum_{b_i\ge4}b_i(b_i-3)/2`$. A high $b+x$ has total gain $q$ against lows satisfying $q(1-x)\le(b+x)L$, since each gain $`g>0`$ needs low error at least $(g-x)/(b+x)$. Thus $`q<b+x`$, giving $q\le b$. Summing first over high pairs and then using $`L<1-T`$ gives
```math
\begin{aligned}
 K&\le I+\sum_{\rm high}(q-C(b)-bx)+BT+T^2/2\\
 &\lt  I+r-D+T-T^2/2-\sum_{\rm high}(b-q)x. \tag{1}
\end{aligned}
```

If there is a two, choose one of least error $t$ and select two units of incident gain. Count the distinct partners once, even if a single partner supplies both units. Let $a$ count the twos among them and $H$ sum their labels. Then
```math
1\gt E\ge(r-a)t+\frac{2-Ht}{2+t},\qquad 2(r-a)\le H . \tag{2}
```
Indeed $`t>0`$ and $`(r-a)(2+t)<1+H`$. For $a=0,1,2$ use $H\le2m,m+2,4$, respectively. Thus $r\le\max(m,4)$. Now (1) excludes $m\ge5$.

## 2. The two alternatives

**If $I=1$** then $`T<3-2\sqrt2`$, so no high pair gains, as $`4T+T^2/4<1`$. Every high must be a two with $q=2$. From $`2(1-x)<(2+x)(1-T)`$ we have $`x>2T/(3-T)>T/2`$, so there is just one. Each of its gaining lows needs error greater than $1/5$, hence belongs to the low pair. Each supplies at most one unit since $(2+x)(2-x)\le4$. The three scores are $2,3,3$, giving $K=2$. If the geometric mean of the lows is $w\ge z_2$, their sum plus the high is at least $2w+a_3/w$, strictly increasing since $`2a_2-a_3=1`$. Thus $E\ge U$, with equality only for the stated triple.

**If $I=0$** then (1) gives $r\ge2$. In fact every $q\le b-1$. Otherwise $q=b$ needs $b$ different low partners, as fewer require $L\ge(b-(b-1)x)/(b+x)\ge1-x$. Reserve $x$ and error $p=(1-x)/(b+x)$ per partner. Less than $R=xp\le1/8$ remains. A different two of error $v$ cannot gain with any other remaining high since $`4R+R^2/4<1`$. It gains at most one with $b+x$ since $`2x+(b+x)v<2x+x(1-x)<2`$. It cannot gain with a low since
```math
(2+v)(1+p+R-v)\le2(1+p+R)\lt 3 .
```
Here and below testing low label 1 also excludes label 0, since raising that label adds at least the high label to the product. This contradicts the required two units.

Thus $`2\le K<r-D-T^2/2`$, forcing $r=3,4$ and $m\le3$. By (2) the chosen partners are two distinct highs. Let $j$ of them be threes. Reserve $t$ for each two, raising it to $\max(t,p_2)$ on selected twos, and reserve $p_3$ on selected threes, where $p_b=(1-bt)/(2+t)$. The remaining error is below both $1-3t$ and
```math
R_j=1-(1+j)t-(2-j)p_2-jp_3
    =\frac{t[(3-j)-(1+j)t]}{2+t}.
```
In particular it is below $1/3$ by $\min(1-3t,3t/2)$. On any high-low pair the product is maximized by giving the remaining error to the smaller factor. This excludes a gain with an unselected three. For a selected three use $`R_j\le R_1`$. For any two when $t\le p_2$, its reserved error is at most $p_2$ and $`R_j\le R_0`$. The corresponding bounds are
```math
(3+p_3)(1+R_1)=\frac{7(2+3t-2t^2)}{(2+t)^2}\lt 4,\qquad
(2+p_2)(1+R_0)=\frac{5(2+4t-t^2)}{(2+t)^2}\lt 3 .
```
The numerator gaps are $2-5t+18t^2$ and $2(1-2t)^2$. When $t\ge p_2$, use $(2+t)(2-3t)$, decreasing from the same strict bound at $t=\sqrt5-2$.

No lows remain. The first line of (1) gives $`K\le r-B(1-T)-2T+T^2/2<r-3/2`$, so $r=4$. By (2) both partners are twos. Error outside the twos is below $R_0-t=t(1-2t)/(2+t)\le1/16$. No threes gain together, and a three of error $x$ gains at most $`(3+x)(1-x)+8x<4`$ against the twos. This leaves just four twos.

Their sum $`S<9`$ gives $`28+K\le3S^2/8<31`$, whence $K=2$. In increasing order the first gains with the third and fourth by (2) and monotonicity. Thus **pairs 13 and 24 both score at least five**. AM–GM gives $S\ge4z_5$, and equality gives $`y_1=y_3,\ y_2=y_4`$, so all four are equal by ordering. Hence $E\ge V$.

Deletions could only raise $K$ and lower $E$. Equality in minimum cost permits restoring only entries of error zero, hence only zeros and ones. Conversely
```math
U\lt 1\iff16\delta^2+31\delta-1\lt 0,\qquad
V\lt 1\iff64\delta\lt 1.
```
In these ranges the respective lists have the required labels and scores directly from $a_j$ (for the triple use $`a_3^2-a_2^3=1-2\delta^2-\delta^3>0`$). Substituting $\delta=c/(1-c)$ proves the claimed open interval.

## 3. Why tails suffice uniformly

Take a minimum-mass maximizing list of score $`M>C(k)`$. Such a list exists since the score is a bounded integer, at most $2M$ entries are nonisolated, and integer score lower bounds are closed product constraints. Write $W\le k+u$ for its mass, $S$ for the mass below one, $Q=W-S$, $l$ for the count at least one, $n$ for the count exactly one. Put $A=\sum f(y_i)$. The diagonal plus twice the pair losses equals
```math
D'=W^2-2M\le3k+1,\quad
D'\ge S^2+c(Q^2-l^2),\quad
D'\ge W-1/4+2n(W-A).
```
Indeed the small block contributes $S^2$. For the large block use $v-f(v)\ge c(v-1)$ for $v\ge1$ in the first lower bound. In the second use its diagonal alone, $S^2-S\ge-1/4$, and losses incident to ones.

Consequently $W=k+x$ with $`0<x<1`$, $S=O(\sqrt k)$ and $Q-l=O(1/c)$. The mass in $(1,\sqrt2)$ cannot exceed $S$ plus the mass at least $\sqrt2$. Otherwise shrink that middle group slightly and inflate the other two groups reciprocally, keeping ones fixed. All decreasing products still score one. Hence $W-n\le2S+2(2+\sqrt2)(Q-l)=o(k)$ for fixed $c$, uniformly in $u$.

If $A\le k-1$, then for large $k$
```math
W(1+x)-1/4\le D'-W\le2xW-x-x^2-2,
```
impossible. So $A=k$, $E=x\le u$ and the whole list is a tail. Conversely both constructions fit once $k\ge8$ whenever their prices fit. This proves the theorem.

[The full phase diagram and all minimum tails](01-stable.md) · [Sharp uniform onset](04-last.md)
