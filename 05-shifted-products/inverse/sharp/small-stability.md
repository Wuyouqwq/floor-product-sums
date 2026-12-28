# The sharp uniform bound in rows 5 through 15, by inequalities

Let $L=6-2\sqrt2$, $C(k)=k(k-1)/2$, and use the normalized score
$f_c(v)=\lfloor(1-c)v+c\rfloor$ with thresholds $a_j=1+(j-1)/(1-c)$.

**Claim.** For $5\le k\le15$ and $ck\ge L$, every list of sum
less than $k+1$ has score at most $C(k)$.
Together with the [large-row proof](../nearcritical/sharp-uniform-bound.md)
this gives the sharp uniform bound without any computer-assisted catalogue.

By monotonicity it suffices to work at $c=\tau=L/k$. For $k=5,6$
this exceeds the threshold of the [binary formula](../nearcritical/all-budgets.md).
Assume $7\le k\le15$, so $`1/5<\tau<1/2`$. The zero-correction result
at these shifts follows, for instance, from the first-jump theorem as
$c\uparrow1/5$ and comparison of normalized scores.

## 1. Use the mixed blocks as well

Use the tight-edge decomposition of Sections 1–2 of the large-row proof.
Remove the $n$ exact ones from an optimizer of least sum. Write
$m=k-n$, $`Z<m+1`$ for the remaining mass, $S$ for its mass below
one, $G=Z-2S$ for the strong-block mass, and $B$ for its score.
Call entries above one high. If a unit anchor scores $m$ against this
list, the zero correction suffices. Otherwise exceeding $C(k)$ requires
```math
2B\ge m(m-1)+2n+2. \tag{1}
```
We shall contradict this. Put
```math
a=a_2,\quad s=\sqrt a,\quad p=2/s,\quad
\beta=\frac{\tau}{2-\tau},\quad \gamma=\beta-\beta^2/2,\quad
b=\frac{2\tau}{3-\tau}=\frac{4\beta}{3+\beta}.
```
The diagonal correction is $\phi(x)=(1-\tau)x+\tau/x$ on high
entries. Our strengthened inequality is
```math
\begin{split}
 Z^2-2B\ \ge\ &S^2+\gamma G^2+pG\\
 &+\min\{\,2\beta GS+\beta S^2+qS,\quad 2bGS+S\,\},
\end{split} \tag{2}
```
where $q=1$ for $k=7$ and $q=11/10$ for $k\ge8$.

**Strong blocks.** Their mutual relative losses and their diagonal
corrections give at least $\gamma G^2+pG$. Here are the details needed
to extend the large-row argument past $1/5$. A block has two high
endpoints with equal shares, allowing a doubled endpoint for a high-one
edge. Type two means a true pair of product $a$. Every other block has
product at least $a_3$. The linear loss bound gives the same average
$3\tau/(2(3-\tau))\ge\gamma$ whenever either block is outside type two.
For disjoint type-two blocks the opposite-products argument still works
since $f_c(a^2)=\lfloor a+2\rfloor=4$ when $`c<1/2`$.

For overlapping type-two blocks with the same endpoint values $x,y$,
write $`z=x+y\in[2s,a+1]`$. The deficit below $\gamma$ is bounded by
the positive part of
```math
\gamma-\tau\left(1-\frac{z^2}{4a^2}\right).
```
This convex function after taking the positive part vanishes at $2s$
and is $\beta(1-3\beta)/8\le1/96$ at $a+1$.
The chord therefore bounds it by $(z-2s)/(96(s-1)^2)$.
For a fixed first block all overlapping second blocks have mass at most
$2z$. The entire deficit per unit of first-block mass is covered by
the unused diagonal average $(z-2s)/a$, since
$`2a(a+1)<24\le96(s-1)^2`$. No diagonal reserve is needed elsewhere.

**Mixed blocks.** Each carries weight $\lambda$ at a high endpoint
$u$ and the same weight at a low endpoint, with $\sum\lambda=S$.
Write $\theta_u=\min(1,(u-1)/(s-1))$.
For each pair of a strong and a mixed block, the two opposite products
multiply to at least $a$, or at least $a_3$ for a strong block
outside type two. Accordingly their two losses sum to at least
$\beta$ or $b$, by the linear bound if both products are at least
one, and trivially otherwise.

For a type-two block and $`u<s`$, the low endpoint is $1/u$.
The larger strong endpoint $y\ge s$ gives $`1<y/u<a`$, and its
opposite product exceeds one. Beyond the linear bound this single
product gives at least $(1-\tau)(1-u/s)$. Averaging the four
products and counting both orders, the extra contribution per unit
of strong mass is at least
```math
\lambda(1-\tau)(1-1/s)(1-\theta_u)
\ge 2\lambda(b-\beta)(1-\theta_u).
```
Indeed the coefficient on the left is at least $1/6$, and
$2(b-\beta)=2\beta(1-\beta)/(3+\beta)\le1/6$.
The same lower bound beyond $2\lambda\beta$ holds outside type two.

The useful remaining term is the interaction of the **high endpoints
of mixed blocks**. Including their modified diagonals, their total
loss is at least
```math
\tau\left[S^2-\left(\sum\lambda/u\right)^2\right]
\ge \tau S\sum\lambda(1-1/u^2)
\ge \beta S\sum\lambda\theta_u .
```
The last two steps use Cauchy–Schwarz and concavity of $1-1/u^2$
on $`[1,s]`$. Also
$\phi(u)\ge1+(1-2\tau)(u-1)\ge1+(q-1)\theta_u$,
since $`\tau<2/5`$ when $k\ge8$ and $s\ge3/2$.
The low-low term is $S^2$. All these bounds together are affine
in $`\sum\lambda\theta_u\in[0,S]`$. Taking the lesser endpoint gives (2).

## 2. Two elementary quadratics

Let $K=k+1$, $\ell=3-\sqrt2$, $Y=\beta K=\ell+(\ell+1)\beta$.
Subtract $5Z-6-2k$ on the right of (2) and insert $G=Z-2S$.
For the two branches the result is
```math
H_i(Z,S)=\gamma Z^2+(p-5)Z+6+2k-N_i(Z)S+A_i S^2,
\qquad N_i(Z)=2p-q_i+c_i Z ,
```
where
```math
\begin{array}{c|ccc}
 i&q_i&c_i&A_i\\ \hline
 1&q&2\beta(1-\beta)&1+\beta-2\beta^2\\
 2&1&2\beta(1-\beta)(2+\beta)/(3+\beta)&
       1-2\beta^2-4\beta(1-\beta)/(3+\beta).
\end{array}
```
Minimizing over all real $S$ gives
```math
F_i(Z)=\gamma Z^2+(p-5)Z+6+2k-\frac{N_i(Z)^2}{4A_i}.
```
Both functions decrease on $`[0,K]`$. Indeed
$`0.118<\beta<0.293`$, $`0.57<A_i\le9/8`$ and $c_i\le2\beta$
give convexity. At $K$, $`(2-\beta)Y+p-5\le 2^{1/4}-1<0.19`$,
since the expression increases with $\beta$ up to its value at $k=7$.
But $`c_i>0.138`$ and $`N_i(K)>3.47`$, using
$`(1-\beta)Y>1.65`$ and $p\ge2^{1/4}$.
Thus $`F_i'(K)<0.19-0.138\cdot3.47/(9/4)<0`$.

For $8\le k\le15$, $`0.118<\beta<1/4`$ and $`1.87<Y<2.24`$.
At $K$ the common part of $F_i$ is
```math
4+\gamma K^2+(p-3)K
=4+Y\left(\ell+1-Y/2-\frac2{\sqrt2+p}\right)\gt 5.57 .
```
Indeed $`2/(\sqrt2+p)<0.76`$, and it suffices to check the two endpoints
of the interval for $Y$. To bound the subtracted terms use
$p\le\sqrt2(1-\beta/2)$ and $(1-\beta)Y=\ell+\beta-(\ell+1)\beta^2$.
All terminating decimals below are rational bounds.

* $`A_1>1.09`$ and
  $`N_1(K)\le4.9+(2-\sqrt2)\beta-2(\ell+1)\beta^2<4.92`$.
* For $k\ge9$, $`\beta<0.214`$, hence $`A_2>0.699`$.
  Using $(2+\beta)/(3+\beta)\le 2/3+\beta/9$ gives
  $`N_2(K)<3.943+0.272\beta-3.22\beta^2<3.94`$.
* For $k=8$, $`0.247<\beta<0.248`$ gives $`p<1.228`$,
  $`A_2>0.647`$ and
  $`N_2(K)<1.456+2(0.753)(2.232)(2.248/3.248)<3.79`$.

In each case $`N_i(K)^2/(4A_i)<5.57`$, so both branches are positive.

## 3. The remaining row $k=7$

Here $a=2\sqrt2$, $\gamma=1/4$,
$`1.189<p<1.190`$, $`0.292<\beta<0.293`$ and $`0.355<b<0.356`$.
Direct substitution gives $`F_1(8)>1/2`$ and $`F_2(7)>1/2`$.
This suffices unless $n=0$ and the second branch applies.

Suppose the score is at least $22$. Write $Q=Z-S$, and let $h$
count the high entries. If $h\le3$, the linear score bound on high
pairs and $QS$ on mixed pairs give
```math
B\le3\tau+(1-\tau)Q^2/3+Q(8-Q)
\le3\tau+\frac{16}{1-(1-\tau)/3}\lt 22 .
```
Thus $h\ge4$. At least one high pair earns an extra point above one,
by the binary bound and monotonicity in the entries. Hence
$`Q\ge h+2s-2>h+4/3`$, so $h\le6$. If only one such unit occurs,
```math
B\lt C(h)+1+(h+4/3)(8-h-4/3)\lt 22\qquad(h=4,5,6).
```
Two units force $Q\ge h+7/4$. Indeed the two extra edges are disjoint,
share a center, or form a double on the same pair. Their excess costs
are respectively at least $`4s-4,\ 2\sqrt{2a}-3,\ 2\sqrt{a_3}-2`$,
each above $7/4$. Thus $`S<9/4`$.

For $0\le S\le9/4$,
```math
H_2(8,S)\gt 5.512-3.7S+0.576S^2\gt 0.1 .
```
Its $Z$-derivative at 8 is at most $`p-1<0.19`$. The coefficient
of $Z^2$ is $1/4$, so $`H_2(Z,S)>0.1-0.19^2>0`$ for $Z\le8$.

We have proved $`Z^2-2B>5Z-6-2k`$ in every remaining case.
For $m\ge4$, maximize $Z^2-5Z$ on $`[0,m+1]`$ at the right
endpoint to contradict (1). For $m\le3$ the bound
$`2B\le Z^2<(m+1)^2`$ suffices since $k\ge7$. This proves the claim.

## Optional extension to all larger rows

The same mixed-block estimate also handles $k\ge16$, giving a single
alternative to the large-row closing argument. Now take
$\tau=L/k\le c\le1/5$, $a=a_2(c)$, $s=\sqrt{a_2(\tau)}\le\sqrt a$.
For larger $c$ use monotonicity from $1/5$. As in the large-row proof,
the case of integer mass $m$ is covered by the tail function itself.

The chord estimate starts at $2\sqrt a$ in place of $2s$. Its upper
endpoint deficit decreases with $a$, so it is still at most $1/96$.
The corresponding diagonal reserve is at least $(z-2\sqrt a)/a$,
since $1-\tau+\tau/a\ge2/a$ and $\phi(\sqrt a)\ge p$.
Here $`2a(a+1)\le 2(9/4)(13/4)<96(\sqrt2-1)^2`$.
In the mixed bound $`(1-\tau)(1-1/s)\ge(4/5)(1-1/\sqrt2)>1/6`$.
Take $q=13/10$, since $(1-2\tau)(s-1)$ decreases to $3/10$
on $0\le\tau\le1/5$. This follows by differentiation, using
$1-2\tau\le(1-\tau)^2$.

For $`0<\beta\le1/9`$ convexity is unchanged and
$`(2-\beta)Y+p-5<0`$ already at the right endpoint, so both quadratics
decrease up to $K$. In Section 2 use $`1.58<Y<1.88`$, giving common
part $`>5.58`$. The same numerator bounds yield $`N_1(K)<4.72`$ and
$`N_2(K)<3.949`$, with $`A_1\ge1,\ A_2>0.699`$. Both subtractions
are less than $5.58$, completing this extension.
