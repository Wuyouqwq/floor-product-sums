# XIX D. Two short rounding bounds from the second-root price

Let $k\ge40$, $a=\sqrt2$, $a_d=(d-c)/(1-c)$,
$`t_d=\sqrt{a_d/d}`$ and $`0\le c<1`$. Fix positive pair demands
totaling $B=C(k)+j$, $j\ge1$, without isolated vertices. Let
$x_i$ minimize their ordinary mass $Y$, let $B_x$ be the actual
ordinary score, and set $`E_d=\sum_i\{\sqrt d\,x_i\}`$. Suppose
```math
k+1/2\lt Y,\qquad t_2Y\le M\lt k+1
```
for a shifted realization of mass $M$. Assume that no two-value
list at the second root, and no applicable exceptional list of
[Part II, §1.3](02-transition.md), reaches $B$ within
mass $M$. Then
```math
\boxed{\qquad E_4\ge.874,\qquad E_2\ge1\ \Longrightarrow\
E_8\ge1/2 .\qquad}
```
There is no required number of copies of either square root.

## 1. The fourth root

Suppose $`E=E_4<.874`$. Write $`T_i=2x_i=b_i+e_i`$ in integer
and fractional parts. Then $P=\sum b_i=2k+1$. Use the
[ordinary reduction for main value 2](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md).
Merge pairs of product below four in the $T$ coordinates first,
then delete even labels when this does not decrease
$\Delta=B_x-C((P-1)/2)$, updating $B_x,P$ as we go.
The integer test in that proof with grid denominator $64$ gives

| Parameters $(d,h,r)$ | Count vectors | Surviving reduced labels |
|---|---:|---|
| $(4,3,874)$ | 2052 | none |
| $(4,1,556)$ | 130 | $(1,3^2),(1,3^4)$ |
| $(4,2,778)$ | 1016 | $(2,3^3),(2,3^5)$ |

To reproduce these rows, keep the definitions of `vectors` and `possible` in the linked proof, then run the following loop.

~~~python
for h, r in [(3, 874), (1, 556), (2, 778)]:
    rows = list(vectors(4, h, r))
    print(h, r, len(rows), [w for w in rows if possible(w, 4, h, r, 64)])
~~~

To check the scope of the test, for $R\le.874$ the increment on
a pair of threes is below $`3R+R^2/4<3`$. Hence (4) there still
holds. Its terms in $`n_3,n_5`$ are bounded respectively by
$`9.25n_3-n_3^2<22`$ and $`4.75n_5-n_5^2+3(n_5-4)_+<6`$.
For largest label $H\ge13$, (2) there gives $`2n_2,4n_4\le H`$.
Using $`n_1n_2=0`$, $n_1\le1$, we get
$`11<30+5.5H-H(H-5.75)<11`$. Thus $H\le12$ and either
$n_3$ or $n_5$ reaching eighteen already makes (4) impossible.
These bounds justify the same loops for all three rows.

The first row gives $j\le2$. Put $z=t_4$, $R=2z$, $s=a_3/R$,
$q=j+1$ for odd $k$ and $q=j+3$ otherwise, and
$N=(2k+1-j-3q)/4$. The exceptional list scores $C(k)+j$.
Since $`1<s\le3z/2`$ and $qx+j/x$ increases for $x\ge1$,
```math
M\lt NR+qs+j/s\le z(k+\theta),\qquad \theta=1/2+j/6.
```
Now $t_2^2=(1+2z^2)/3$, so $t_2\ge(1+2z)/3$. Maximizing at
$z=(k+1)/(k+\theta)$ gives
```math
Y\lt \frac{3\min(k+1,z(k+\theta))}{1+2z}
\le\frac{3(k+1)(k+\theta)}{3k+2+\theta}
\lt k+\theta+(1-\theta)/3 .
```
Thus $`E=2(Y-k)-1<(3+2j)/9`$. The last two test rows now leave
$(j,3^p)$, with $p=j+1,j+3$. Pairs of threes score two, and
each three scores at most $j$ against the first entry. Summing
these maxima gives exactly $\Delta=j$, so the scores are full,
every operation preserved $\Delta$, and the original ordinary
scores equal the demands.

Let $d$ be all deleted error and $W$ the sum of the remaining
threes in $T$ coordinates. The first entry is at least $4jp/W$.
The derivative of $W+4jp/W$ for $W\ge3p$ is at least $19/27$,
so
```math
d+(19/27)(W-3p)\le E-j/3\lt (3-j)/9.
```
In particular $`d+W-3p<1/3`$.

Restore deleted entries in reverse order. Only fours can return.
Indeed, at the first other label $h$ of error $u\le d$, zero is
impossible since all products are at least four. Put
$`g_i=4\lfloor(h+u)T_i/4\rfloor-hb_i`$. The change of $8\Delta$ is
$h(4-h)+2\sum g_i$. For $h=2$, multiplication gives $g_i=-2$
on the at least three odd labels and zero otherwise. For $h\ge6$
every positive $g_i$ is at least two and at most $(h+u)e_i+4u$.
Thus
```math
\sum g_i\le(h+u)\frac{E-u}{1-2u}
\le(h+u)\frac67\lt h\le h(h-4)/2 ,
```
using $`E<(3+2j)/9`$, $`u<(3-j)/9`$. Both changes are negative.
Every restored four scores the label of its partner, since
$`(4+u)e_i+4u\le4E+E^2/4<4`$.

Undo the merges. A zero label would stay isolated since
$`(7/9)(4+2/9)<4`$. Splitting a four into one and three, or a
three into one and two, loses a point against another three.
Indeed the new one and that three have combined error below
$1/3$, so their product is below four. The other piece scores
at most two or one respectively. The only remaining split is
the exceptional two into two ones, each scoring one against
every three. Thus $P$ modulo four forces $p=q$ and there are
$N$ fours.

In the shifted realization let $V$ be the mass of these fours
and $y$ the smallest entry among the threes. The full demands
give $V\ge NR$ by AM–GM round a cycle, $`y\ge Na_3/V>1`$ since
$N\ge(k-8)/2$, and remaining mass at least $j/y$. Hence
```math
M\ge V+qy+j/y\ge V+qNa_3/V+jV/(Na_3)\ge NR+qs+j/s .
```
The final function increases for $V\ge NR$ since $`q<N`$ and
$`a_3<R^2`$. This is the required contradiction.

## 2. The eighth root

Suppose $`F=E_8<1/2`$ and $E_2\ge1$. Now use $`T_i=2ax_i=b_i+e_i`$,
$P=\sum b_i$, $H=\max b_i$. The number of odd labels is
$m=2E_2-F\ge2$. At $Q=\lfloor P/2\rfloor$ the second-root
list with $Q\bmod2$ reciprocals costs at most $t_2Q/a\le M$
and scores $I(Q)=\lfloor(Q-1)^2/4\rfloor$. Consequently
```math
16B_x-P^2+8P\gt 2P\gt 224.5
```
since $16I(Q)\ge P^2-6P$ and $`P>2ak-1/2`$.

Let $`N_4,N_8`$ count nonintegral entries of labels four and eight.
On an ordinary tight edge oriented from one of these indices,
$`T_iT_j`$ is a multiple of eight strictly above $`b_i b_j`$, so
$`b_i\le D_{ij}:=T_iT_j-b_i b_j\le T_i e_j+T_j e_i`$.
Scale the tight weights to incident sums $T_i$, multiply by
$`\lambda_{ij}/(T_iT_j)`$ and sum over these orientations. Thus
```math
4N_4+8N_8\le2F(H+1)\lt H+1 .
```

Write $`g_{ij}=8\lfloor T_iT_j/8\rfloor-b_i b_j`$. In the identity
```math
16B_x-P^2+8P=\sum b_i(8-b_i)+2\sum_{i\lt j}g_{ij},
```
remove exact fours and eights. Their respective contributions
are $16-8m\le0$ and zero. Put $w_i=1$ on odd labels, $2$ on
labels congruent to two modulo four and zero otherwise, and
$w=\sum w_i$. All remaining pairs have $`g_{ij}\le D_{ij}`$.
When $`w_iw_j>0`$ we have $`g_{ij}\le2D_{ij}-w_iw_j`$ since $g_{ij}$
is a nonzero multiple of $`w_iw_j`$.

Twice the sum of $D_{ij}$ on any vertex subset is at most
$2F\sum b_i+F^2$ on that subset. Apply this on all remaining
vertices and once more on those with positive $w_i$. Besides
$2F^2-w^2$, the vertex bounds are $`b_i(10-b_i)+w_i^2\le26w_i`$
when $`w_i>0`$ and $`b_i(9-b_i)`$ otherwise. The latter positive
terms total at most $`20N_4+8N_8`$. If $`H>10`$ the largest label
saves at least $H(H-10)$ from these estimates. Thus
```math
16B_x-P^2+8P\lt 1/2+26w-w^2+5(H+1)-H(H-10)_+
\le1/2+169+55=224.5 ,
```
a contradiction.
