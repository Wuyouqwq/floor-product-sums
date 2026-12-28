# A two-value formula all the way down to row 200

Set $L=6-2\sqrt2$, $Q=\sqrt{(2-c)/(1-c)}$, and use the [normalized notation](stable-formula.md). All terminating decimals in the proof are rationals.

**Theorem.** For $`0<c\le1/65`$ and $ck\ge3.07$, simultaneously for $`0\le u<1`$,

```math
\widehat F_c(k+u)=\max\left(
 C(k)+P_c(u),\quad
 \max_{\substack{r,\ell\ge0\ {\rm integers}\\rQ+\ell/Q\le k+u}}
 r(r+\ell-1)\right).
```

Every strict improvement over the first term requires $`u>0.97455`$ and a gain of at least three. Consequently a whole row fails the stable formula precisely when some such pair of counts earns at least $C(k)+3$ at sum **strictly less** than $k+1$. The hypotheses imply $k\ge200$.

This proof uses the [strong and mixed blocks](nearcritical/sharp-uniform-bound.md), their [refined estimates](nearcritical/refined-bound.md) and only the elementary splitting lemma of [the two-value test](two-value-cutoff.md), Section 1. It needs neither the asymptotic classification nor an exhaustive search. The part with $ck\ge L$ already follows from the sharp uniform bound, so suppose $`3.07\le ck<L`$.

## 1. A bound on the total loss available for exceptions

Suppose a strict improvement occurs. Choose a maximizing vector of least sum and remove $n$ exact ones. Write $m=k-n$, $Z$ for the remaining mass, $B$ for its internal score and $A$ for its score against a unit anchor. Then $`m<Z\le m+u`$ by [sampling](finite-method.md), and $A\le m-1$ by the definition of $P_c$. The gain over $C(k)$ is exactly

```math
g=B-C(m)-n(m-A)=\Delta-n(m-A-1),\qquad
\Delta=B-C(m)-n .
```

Use $K=k+1$, $a=Q^2$, $\beta=c/(2-c)$, $p=2/Q$,
$w_Z=p/2+\beta Z$, $D=Z^2-2B$. Define

```math
H_0(Z)=(5-p)Z-4-2k-\beta Z^2+w_Z^2,\qquad
U=D-\beta Z^2-pZ+w_Z^2 .
```

Direct expansion gives

```math
2\Delta=H_0(Z)-U-(m+1-Z)(m+Z-4). \tag{1}
```

The case $m\le3$ is impossible since $`2B<16`$ while $2n\ge394$. Write $\lambda=ck$. Then $`1.535\le\beta K=\lambda/2+(1+\lambda/2)\beta<1.61`$ since $\beta\le1/129$. We have $`w_Z<2.32`$ and $`H_0'(Z)>0.36`$ on $`[0,K]`$. Moreover

```math
\begin{aligned}
H_0(K)
&=(3-\sqrt2-\lambda/2)K
  +\beta K\left(\frac2{\sqrt2+p}-1-\lambda/2\right)-2+w_K^2\\
&\lt 0.0508 k+0.65,
\end{aligned}
```

using $`2/(\sqrt2+p)<0.71`$ and $`0.0508+1.535(0.71-1-1.535)-2+2.32^2<0.65`$.

Let $S$ be the mass below one. The high-high and high-one tight edges supply strong blocks of total mass $G=Z-2S$. Their type-two part, of mass $G_2$, consists of high-high edges with product $a$. The remaining strong mass is $H=G-G_2$. Section 1 of the [refined estimates](nearcritical/refined-bound.md) gives $U\ge-7$ for all $Z$ and $U\ge0$ for $Z\ge100$. Only $c\le1/65$ and $`\beta K<1.61`$ are used in that section. The stronger condition on $k$ in its Section 2 is unnecessary here. By (1) and $g\ge1$,

```math
0.36(K-Z)\lt 0.0508k+5.65 ,
```

so $`Z>0.78k>100`$. If $`G_2<3`$, the estimate there before minimizing in $S$ gives

```math
U\ge S^2-(2p-1+2\beta Z+2/5)S+(Z-3)/5+w_Z^2
\ge(Z-3)/5-5.46^2/4 .
```

This already exceeds $0.0508k+0.65$, a contradiction. Thus $G_2\ge3$.

If $u\le0.97455$, then $(m+1-Z)(m+Z-4)\ge0.02545(2Z-5)$. Use $U\ge0$ in (1) and $`H_0'>0.36`$ to obtain
$`2\Delta<0.0508k+0.65-0.02545(2K-5)<2`$.
This rules out such an improvement. For larger $u$ the stable candidate already gains two, since $`4Q-1/Q-4\le113/(2\sqrt{129})-4<0.97455`$. Hence $g\ge3$ and

```math
0.36(K-Z)+U+2n(m-A-1)\lt d,\qquad d=0.0508k-5.35 . \tag{2}
```

## 2. Finding many exact copies of $Q$

Call a type-two block good if both endpoints are at least $1.04$, and let $X$ be the mass of the other type-two blocks. Let $I$ be the mass of type-two blocks whose endpoints are unequal. Put $`G_*=G_2-X`$ and $P=0.061-2.6/k$. We claim

```math
U\ge(S-w_Z)^2+0.28H+PX+0.0076 I(G_*-6.1)_+ . \tag{3}
```

Here and below $t_+=\max(t,0)$. We detail the margins in this application of the refined block proof.

* The diagonal term of a strong block is the average of $\phi(x)=(1-c)x+c/x$ at its two endpoints. For type two the surplus above $p$, after paying for overlapping blocks, is at least $0.46(x+y-2Q)$. For the other strong blocks it is at least $`(1-2c)(\sqrt3-Q)>0.30`$.
* Charging $\beta$ on all ordered pairs of strong blocks incurs a remaining shortfall of at most $\beta^2G(H+X)$, since the extreme blocks of that proof have an endpoint below $`a/2<1.04`$. This charge is at most $(2.6/k)(H+X)$. For a block counted by $X$, the diagonal surplus is at least $`0.46(1.04+2/1.04-2\sqrt2)>0.061`$, using that $1.04+a/1.04-2\sqrt a$ increases with $a\ge2$. These are the reserves $0.28H+PX$.
* For an ordered pair of disjoint type-two blocks with first in $I$ and second good, every cross product is at least $`1.04>a/2`$. All four relative losses are at least $\beta$. The product of the two smaller endpoints is strictly below $a$, so its loss is at least $1-1/1.04$. The average thus exceeds $\beta$ by more than $`(1-1/1.04-1/129)/4>0.0076`$. The overlapping second blocks have total mass at most $`2(x+y)\le2(a+1)<6.1`$ for each fixed first block. This gives the final term in (3), with no need to count an ordered pair twice.
* Since $G_2\ge3$, the mixed-block argument in the refined proof pays $pS$ on their high endpoints. The other terms are $S^2$ from low-low interactions, at least $2\beta GS$ from strong-mixed interactions, and $\beta G^2+pG$ from the strong part. Substituting $G=Z-2S$ and completing the square gives (3).

Using $`2S\le 2w_Z+t+(S-w_Z)^2/t`$ for $`t>0`$, first with $t=P$ and then with $t=0.28$, equations (2)–(3) imply

```math
\begin{aligned}
G_*&\gt K-4.64-P-d/P\gt 0.14k,\\
G_2&\gt K-4.64-0.28-d/0.28\gt 0.818k+15 .
\end{aligned}
```

Indeed $`d<0.833kP`$ and $k\ge200$. In particular
$`I<0.0508/(0.0076\cdot0.1095)<62`$. The mass $`G_e=G_2-I`$ of type-two blocks with **both endpoints equal to $Q$** therefore exceeds $0.58k$.

There can be no removed ones. Each type-two endpoint scores exactly one against a unit anchor. On a block with endpoints $x,y$ the average relative deficit is $`1-(1/x+1/y)/2\ge (a-1)/(2a)>1/4`$ since $x+y\le1+a$. Hence $`m-A>Z-A-1\ge G_2/4-1`$. If $n\ge1$ the term $2n(m-A-1)$ alone exceeds $d$ in (2). Thus $n=0$ and $`Z>k`$.

## 3. Charging every other high endpoint

Let $V$ denote the strong-block mass on endpoints **different** from $Q$. The many exact copies just found improve (3) to

```math
U\ge(S-w_Z)^2+0.63V. \tag{4}
```

For the unequal type-two blocks use the last term of (3) with $G_e$ in place of $`G_*`$. It pays more than $0.63I$. For the other strong blocks, continue to allow the shortfall charge $0.013$ per unit mass. The following checks pay $0.63$ per unit of their non-$Q$ mass.

1. Suppose an endpoint $x$ lies in $(1,Q)$ or $`[1.45,a_3/Q)`$. Its product with an exact copy of $Q$ has relative loss above the linear estimate $c(1-1/(Qx))$ by, respectively, $(1-c)(1-1/(Qx))$ or $(1-c)(1-Q/x)$. Either is greater than $0.02$, since $`Q<1.42`$. In the strong-block estimate for a pair involving a block outside type two only the linear bound was used. Thus these ordered pairs supply at least $`0.02G_e/2>0.63`$ per unit of the entire block even if just one endpoint qualifies. Their baseline diagonal surplus already covers the shortfall charge.
2. The remaining endpoints lie in $`[Q,1.45)`$ or $`[a_3/Q,\infty)`$. An endpoint in the latter interval has diagonal surplus at least $`(64/65)3/1.42-\sqrt2>0.665`$. This covers both the case when both endpoints are there and the case when the other endpoint equals $Q$, since $`0.665/2-0.013>0.63/2`$.
3. Two endpoints in $`[Q,1.45)`$ cannot form a strong block outside type two. If $`Q<x<1.45`$ and $y\ge a_3/Q$, their tight product is strictly greater than $a_3$, hence at least $`a_4>4`$. The average diagonal surplus after the charge is at least $`(64/65)(1.45+4/1.45)/2-\sqrt2-0.013>0.63`$. A doubled high endpoint from a high-one edge has value at least $a$, so needs no additional case.

Combining (2) and (4) now gives
```math
2S+V\lt 4.64+0.63+d/0.63\lt 0.0807k .
```
The number of exact copies of $Q$ is at least $`(Z-2S-V)/Q>0.914k/\sqrt2`$. By the [splitting lemma](two-value-cutoff.md) the score is attainable with $Q$ and $1/Q$ alone. Even at $k=200$ the error bound there is $`3.005\sqrt2/1.828-1-0.914\cdot3.07/(2\sqrt2)<0.332724<1/3`$. This proves the theorem.

## 4. The entire last exceptional row at $c=1/65$

Now $Q=\sqrt{129}/8$. In row 202 the first two gains are the stable ones. The **third and last** occurs at

```math
u_*=\frac{18445}{8\sqrt{129}}-202=0.9989620897\ldots .
```

Indeed at $r=141,\ell=4$ the sum is $`202+u_*`$ and the score is $C(202)+3$. For this target the least index $m=2r+\ell$ with $\lfloor(m-1)^2/4\rfloor$ large enough is 286. At that index the largest permissible even $\ell$ is 4. To gain four one still needs index 286 but now $\ell\le2$, with least sum $`142Q+2/Q>203`$. The [two-index calculation](two-value-cutoff.md) excludes any gain from larger indices since $`\beta\ell\le(1+\sqrt{11\cdot202})/129<1`$. The [refined bound](nearcritical/refined-bound.md) proves stability from row 203 onwards. Thus the last three-point plateau has length less than $0.00104$.
