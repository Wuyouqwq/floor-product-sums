# IX, supplement. The sharp initial interval for the two-value formula

Use the normalized notation of [Part I](01-stable.md), including $c=0$. Write
```math
a=\sqrt2,\quad H=\sqrt3,\quad \beta=(H-1)/2,\quad
\delta=c/(1-c),\quad r=\sqrt{2+\delta},\quad z_4=\sqrt{4+3\delta}.
```

**Theorem.** For every integer $k\ge0$, $`0\le c<1`$ and $0\le u\le\beta$,
```math
\boxed{\quad
\widehat F_c(k+u)=
\max\Big(\{C(k)\}\cup
\{n(n+l-1): n,l\in\mathbb Z_{\ge0},\ nr+l/r\le k+u\}\Big).
\quad} \tag{1}
```
At a strict gain over $C(k)$, every maximizing list of least mass uses only $r$ and $1/r$, up to permutation and zeros. A gain requires $k\ge6$ and $`ck<1`$. The endpoint $\beta=0.3660254\ldots$ is optimal even if any finite number of rows is omitted and only positive shifts are allowed.

**One integer test.** For $k\ge6$ put
```math
p=1+\lceil a(k-1/2)\rceil .
```
Take the least positive integer $l\equiv p\pmod2$ satisfying
```math
l\le p,\qquad pr/2-\delta l/(2r)\le k+u .
```
If none exists, use $C(k)$. Otherwise compare it with $((p-1)^2-(l-1)^2)/4$.

In particular the fixed-budget formulae for the first quarter in [Part X](10-fraction.md) and the counting arguments in [Part XI](11-counting.md) can use the same two-value reduction on this larger interval whenever they need only (1) and the stated numerator test.

The argument develops the weighted diagonal and replacement proofs of [Part IX](09-first.md). To charge $H$ per unit of high endpoint mass we will need to pay for unequal tight pairs of product $r^2$. For those near $(1,2)$ we use the total loss at the smaller endpoint. For the others the losses among smaller endpoints and among larger endpoints leave an absolute shortfall below $.93$. All finite decimals in the proof are exact.

## 1. A replacement with error below one quarter

For a finite list $y_i$ put $`b_i=f_c(ry_i)`$, $`e_i=ry_i-b_i`$ and $E=\sum e_i$. If $`E<1/4`$, replace each entry by $\lfloor b_i/2\rfloor$ copies of $r$ and $b_i\bmod 2$ copies of $1/r$. The cost cannot increase since
```math
a_b\ge \lfloor b/2\rfloor a_2+(b\bmod 2).
```
The score cannot decrease and strictly increases if some $b_i\ge3$.

Indeed the score between two replacement groups is $`\lfloor b_i b_j/2\rfloor`$. Any positive integer gain $g$ of the old pair over this value satisfies
```math
2g-(b_i b_j\bmod2)\le b_i e_j+b_j e_i+e_i e_j
```
by $`f_c(y_i y_j)\le y_i y_j`$ and $r^2\ge2$. Both labels cannot be at most two since $`2E+E^2/4<1`$. Retain on the right only the terms $`b_i e_j`$ and $`b_j e_i`$ with the corresponding label at least three. If the smaller label is 0 or 2, the discarded part is at most $2E$ and the product of the labels is even. If the smaller label is 1 the discarded part is at most $E$, since $`e_i(1+e_j)\le e_i+e_j`$. For two labels at least three the discarded part is just $`e_i e_j\le E`$. In every case the retained sum is at least $3g/4$. Thus the total possible loss is at most
```math
\frac43 E\sum_{b_i\ge3}b_i .
```
The score internal to a group with label $b\ge3$ is $\lfloor(b-1)^2/4\rfloor\ge b/3$, proving the claim. When all labels are at most two, equality of cost requires each entry to equal its own replacement, allowing zeros.

## 2. A bound on the shift

Suppose the maximum is $C(k)+J$, $J\ge1$. The case $k=0$ is immediate, so take $k\ge1$. Choose a maximizing list of least mass $T=k+v$, omitting zeros. The diagonal bound $T^2-2(C(k)+J)\ge T-1/4$ gives $`0<v\le u`$. Prescribe the positive pair scores as integer edge demands. The log-coordinate multiplier argument of Part IV gives nonnegative weights on tight edges summing at each vertex to its coordinate.

Call entries above one high and those below one low. Let $Q,S$ be their respective masses and let $n$ count the ones. All low weight goes to highs. The high endpoints remaining after this matching have weight $X=Q-S$.

We show that for $k\ge6$ a gain requires $`ck<1`$. By normalized monotonicity it suffices to exclude a gain at $c=t=1/k$. Strip the $n$ ones and put $W=T-n$, $m=k-n$. On the remainder write $A$ for the sum of labels $`f_c(y_i)`$ and $B$ for the score. We have $A\le m-1$, since otherwise the full label sum is $k$ with total error $v$, contrary to the tail prices of Part I. Consequently
```math
W^2-2B=(1+2v)W-v-v^2-2J-2n(m-A)
\le HW-2-2n. \tag{2}
```

For completeness the weighted lower estimate is
```math
W^2-2B\ge (d+\gamma W)W-(d-1/2+\gamma W)^2,\qquad
d=2/\sqrt{a_2(t)},\quad \gamma=7t/16 .
```
To see this, let $h$ count highs and put $sS=\sum_{\rm low}y^2$, taking $s=0$ if $S=0$. Summing reciprocals with high endpoint weights gives $h\le3X/4+sS$. A tight high pair has reciprocal average at most $3/4$, a high tight with a one is at least 2, and a high tight with a low $y$ has reciprocal at most $y$.

High pair losses are at least $t(xx'-1)$. Combining them with the high diagonal leaves the endpoint sum of $\phi(x)=(1-t)x+t/x$ and the term $t(Q^2-h^2)$. The endpoint sum is at least $S+dX$ by convexity and monotonicity of $\phi$ and $\phi(\sqrt{a_2(t)})=d$. Mixed losses are at least $ty(xy-1)$ on a high $x$ and low $y$, and also nonnegative. Hence
```math
t(Q^2-h^2)+2tXS[s-3/4]_+\ge \gamma XW,
```
by $`1-3s/4+[s-3/4]_+\ge7/16`$. Adding the low block $S^2$ gives $S^2+S+(d+\gamma W)(W-2S)$, as required by completing the square.

Now $4/3\le d\le a$, $`\gamma W<.47`$, and $\gamma W\ge7/16-\gamma n$. It follows that
```math
W^2-2B\ge(d+7/16)W-\gamma nW-(d-1/2+\gamma W)^2
\gt  HW-2-2n ,
```
contradicting (2).

## 3. Paying for unequal pairs

For now assume either $c=0$, $k\ge1$, or $k\ge6$, $`ck<1`$. Thus $`r<3/2`$. We use the full defect
```math
D=T^2-2(C(k)+J)=(1+2v)T-v-v^2-2J.
```
It is the sum of the diagonal and the ordered losses $`y_i y_j-f_c(y_i y_j)`$ on distinct entries. Charge $S^2$ for the entire low block. Write the high diagonal as the sum of endpoint values against their weights. Its portion matched to lows contributes at least $S$. We aim to charge $H$ per unit on the remaining high weight $X$. This holds outright for a high tight with a one and on average for any high pair of product at least $a_3(c)$. If $b$ counts exact copies of $r$, the deduction on equal tight pairs of product $r^2$ is at most $(H-r)br$. We also aim to charge $H$ for every one, which needs a supplement of $H-1$ beyond its own diagonal.

### Entries close to one

For any actual entry $x$ with $1\le x\le r^2/z_4$, we have
```math
x\le1+\delta/7,\qquad xT\lt k+.55 .
```
The first follows by squaring. For $`c>0`$ use $`\delta<1/(k-1)`$ and $k\ge6$ for the second. The scaled list $xy_i$ has score at least $C(k)+1$, so its label sum is at most $k-1$. Otherwise the label sum is $k$ with total error below $.55$, impossible by Part I. Thus the ordered losses with this particular $x$ as first entry sum to at least
```math
xT-(k-1)-(x^2-1)=1+v+(x-1)(T-x-1)\ge1+v.
```
For $k=1$ here $x=1$. Use just three quarters of these losses. This covers $H-1$ for a one. For $`x>1`$ the possible deduction on all its unequal tight pairs $xy=r^2$ is at most
```math
[2Hx-x^2-r^2]_+\le 2H-3\lt .47 ,
```
since their weights total at most $x$ and $x-1\le\delta/7$.

### All remaining unequal tight pairs

Write such a pair as $`x<r<y`$, $xy=r^2$, $`y<z_4`$. Consider only positive weights $\lambda_{xy}$. Let $L$ be the smaller endpoints occurring in these pairs, counted by vertex, with $`m=|L|`$. Let $Y$ be the larger endpoints. Their required deduction is
```math
\sum_{xy}\lambda_{xy}(2H-x-y).
```
We show that after the ordered losses within $L$ and within $Y$, the uncovered amount is below $.93$.

Every pair in $L$ scores one, so their ordered losses total at least $2(m-1)\sum_L(x-1)$. For $m=1$ the deduction is at most $`2Hr-2r^2\le2\sqrt6-4<.93`$. For $m=2$, after the indicated losses, the deduction per smaller endpoint is at most
```math
[2Hx-x^2-r^2]_+-2(x-1)\le 2H-3 ,
```
by $x\ge1$. Twice this bound is below $.93$.

For $m\ge3$, distributing these losses over the weights at $x$ reduces the required deduction per unit to at most
```math
g_m(x,y)=2H-x-y-2(m-1)(1-1/x).
```
Since $x\ge\max(1,2/y)$,
```math
g_m(x,y)\le g_3(x,y)\le G(y):=
\begin{cases}
 2H-4+y-2/y,& y\le2,\\
 2H-1-y,& y\ge2 .
\end{cases}
```
In particular $`G(y)>0`$ requires $`y>1.70`$, and $`y[G(y)]_+\le2(2H-3)<.93`$.

Let $y_0$ be the largest member of $Y$. If $`y_0<1.77`$, then $`G(y)<.105`$. For $m=3$ the total deduction left is at most $`.105\cdot3r<.93`$. For $m\ge4$ we have $`g_m\le G(y)-2(1-y/2)<0`$.

If $y_0\ge1.77$, reserve the allowance $.93$ for this one vertex. For every other $y$ with $`G(y)>0`$ the pair with $y_0$ scores at most three since $`y,y_0<z_4`$. Its two ordered losses cover the entire remaining deduction at $y$, since
```math
2(y_0y-3)\ge yG(y).
```
For $y\ge2$ the left side is at least 2. For $`1.70<y\le2`$ their difference is $y(2y_0-y+4-2H)-4$, increasing up to $y_0$ and positive already at $1.70$ when $y_0=1.77$. This proves the claimed allowance, including the trivial case $m=0$.

## 4. Finishing the reduction

The ordered losses used in the two preceding calculations are disjoint. Let $R$ denote the still unused losses between the $b$ copies of $r$ and all other entries, counting both directions. We have
```math
\begin{aligned}
D&\ge S^2+S+H(T-2S)-(H-r)br-.93+R\\
 &\ge HT-(H-1/2)^2-(H-r)br-.93+R .
\end{aligned}
```
Consequently
```math
(H-r)br\ge(H-1-2v)T+v+v^2+2-(H-1/2)^2-.93+R\gt R .
```
Indeed the part before $R$ decreases in $v\le\beta$ and at $\beta$ equals $`H-3/4-.93>0`$. Thus $`b>0`$.

If a vertex $1\le x\le r^2/z_4$ occurs, each pair with a copy of $r$ scores one because $`x<r`$. The full ordered loss starting at $r$ and at least one quarter of its reverse are unused. Hence
```math
R\ge(5/4)b(r-1)\gt (H-r)br ,
```
since $`(5/4)(a-1)>\sqrt6-2\ge(H-r)r`$. This contradiction excludes every such vertex. Now both directions are completely unused for all pairs between copies of $r$ and the remaining entries. Therefore
```math
\sum_{y_i\ne r}\bigl(ry_i-f_c(ry_i)\bigr)
=R/(2b)\lt  (H-r)r/2\le(\sqrt6-2)/2\lt 1/4 .
```
Apply Section 1 to the list outside the copies of $r$. Interactions with those copies are preserved. Maximality and minimum mass force every entry to equal its own replacement. This proves (1) for $c=0$ and for every $k\ge6$.

At $c=0$ any two-value gain with $k\ge1$ requires
```math
T\ge\sqrt{k(k-1)+2}+1/\sqrt2
```
by AM–GM applied to $n$ and $n+l-1$. The right side minus $k$ decreases with $k$ and exceeds $\beta$ at $k=5$. Thus for $k\le5$ there is no gain even at zero shift, settling the remaining cases by monotonicity.

## 5. The test and optimality of the endpoint

Suppose $k\ge6$ and a two-value list wins. Then $`l<2n`$, since otherwise
```math
n(n+l-1)\lt 3nl/2\le3(k+\beta)^2/8\lt C(k)+1 .
```
For $p'=2n+l$ we have $T-p'/a=(r-a)(n-l/(ar))\ge0$. The score identity $4n(n+l-1)=(p'-1)^2-(l-1)^2$ gives
```math
a(k-1/2)\lt p'-1\le a(k+\beta)-1\lt a(k-1/2)+1 .
```
Hence $p'=p$. At this numerator, replacing one copy of $r$ by two reciprocals when $l=0$ preserves the score without increasing cost. For positive $l$ the score decreases with $l$. This proves the stated test.

Finally write $\beta_d=(\sqrt d-1)/2$ and
```math
p_d=\lceil\sqrt d(k+\beta_d)\rceil,\qquad
\xi_d=p_d-\sqrt d(k+\beta_d)\qquad (d=2,3).
```
Since $1,\sqrt2,\sqrt3$ are rationally independent, averaging each nonconstant Fourier character gives joint equidistribution of the two phases. Thus for successive large integers $j$ choose increasing $`k>j^2`$ with $`\xi_2>1/2`$ and $`1/(2j)<\xi_3<1/j`$. Take the positive shift $c=k^{-3}$ and write $p_3=3N+b$, $`0\le b<3`$. Use $N$ copies of $`z_3=\sqrt{a_3}`$ and, when $`b>0`$, one copy of $`a_b/z_3`$. The score is
```math
3C(N)+Nb=C(k)+k\xi_3/\sqrt3+O(1)\gt C(k)
```
for large $j$, and the mass is $p_3/\sqrt3+O(kc)=k+\beta+o(1)$. In contrast, any two-value list with a gain and mass below $k+1$ must have $`l<2n`$ for large $k$ by the same quadratic bound. Its numerator is at least $p_2$, so it costs at least
```math
p_2/\sqrt2=k+\beta_2+\xi_2/\sqrt2\gt k+\beta_2+1/(2\sqrt2).
```
This exceeds the price of the $z_3$ construction by a fixed margin. Thus every longer initial interval admits counterexamples in arbitrarily large rows.

For example, at $k=413$ and $c=413^{-3}$, take 238 copies of $z_3$ and one copy of $`a_2/z_3`$. Their score is $C(413)+7$ and their mass is below $413.383$. A two-value gain requires mass at least $`585/\sqrt2>413.65`$.
