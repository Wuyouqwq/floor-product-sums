# Effective concentration at the last transition

Use $f(v)=\lfloor(1-c)v+c\rfloor$, $Q_j=\sqrt{(j-c)/(1-c)}$, $C(k)=k(k-1)/2$. The mass of a set of coordinates is their sum. All terminating decimals in this proof are exact rationals.

**Proposition.** Suppose $k\ge3000$ and $3.07\le ck\le24/7$. Let a finite positive vector have mass $`T<k+1`$ and score $`B=\sum_{i<j}f(y_i y_j)\ge C(k)`$. Then either

* the mass in $`[1,1.1)`$ exceeds $0.30k$, or
* the mass $W$ outside $`[Q_2,Q_3)`$ satisfies $1.51W\le0.0508k+39$.

In the second case, if the vector has tight-edge multipliers, it contains at least $0.914k/\sqrt2$ **exact** copies of $Q_2$. This includes any maximum-score vector of minimum mass. No hypothesis on the phase of the budget is needed.

## Loss estimates

Put $\ell(v)=v-f(v)$. Then $T\ge k-1$, $`c<0.00115`$, and
```math
D=\sum_i y_i^2+2\sum_{i\lt j}\ell(y_i y_j)
=T^2-2B\le3k+1 .
```
For a block of $n$ entries of mass $H$ its diagonal and internal pair losses contribute at least
```math
(1-c)\sum_{\rm block} y_i^2+c(H^2-n^2)
\tag{1}
```
by $\ell(v)\ge c(v-1)$. In that block we may also count the excess $2(\ell(v)-c(v-1))$ on any specified pairs. If every internal score is at most $j$ and every entry is at least $`a>0`$, another bound for the same contribution is $H^2-jn(n-1)\ge(1-j/a^2)H^2$.

Let $b,p,a,q,r$ denote the respective masses on
```math
(0,1),\quad [1,1.1),\quad [1.1,Q_2),\quad [Q_2,Q_3),\quad [Q_3,\infty).
```
The first and third blocks contribute at least $b^2$ and $0.17a^2$ respectively. By Cauchy–Schwarz,
```math
a+b\le\sqrt{(1+1/0.17)(3k+1)}\lt 0.084k.
\tag{2}
```

## The interval $0.002k\le p\le0.30k$ is impossible

Apply (1) to the union of the $p,q,r$ blocks of mass $H=p+q+r$. The number of entries is at most $N=p+q/\sqrt2+r/\sqrt3$. A product between the $p$ and $q$ blocks lies in $`[\sqrt2,1.1Q_3)`$, so its score is 1 and its excess in (1) is at least $0.58$ times the product. Consequently
```math
D\ge b^2+0.17a^2-6+F(H,p,q)+0.58pq ,
```
where
```math
F(H,p,q)=p+\sqrt2 q+\sqrt3(H-p-q)
+\frac{3.07}{k}\left[H^2-
\left(p+\frac{q}{\sqrt2}+\frac{H-p-q}{\sqrt3}\right)^2\right].
```
Here $`c\sqrt3 H\le (24/7)\sqrt3(1+1/k)<6`$. At fixed $H,p$ the derivative in $q$ is bounded below by $-1.2$ since $N\le k+1$. Thus $0.58pq$ pays for the difference from $F(H,p,0)$ when $p\ge0.002k$. Also $F(H,p,0)$ decreases with $p$ and has derivative in $H$ between 0 and 6 for $p\le H\le k+1$. By (2), $`H\ge k-1-a-b>0.30k`$. For $p\le0.30k$ we obtain
```math
\begin{aligned}
D&\ge F(k,0.30k,0)-12-6(a+b)+b^2+0.17a^2\\
&\ge 3.06k-12-9(1+1/0.17)\gt 3k+1,
\end{aligned}
```
a contradiction.

## When $`p<0.002k`$

Let $`h=q+r=T-p-a-b>0.91k`$. The block of entries at least $Q_2$ has size at most $h/\sqrt2$. Using (1) and keeping the additional diagonal cost of entries at least $Q_3$ gives
```math
D\ge b^2+0.17a^2+\sqrt2 h-5+0.316r+1.535h^2/k.
```
Indeed $`c\sqrt2 h<5`$ and $`(1-c)(\sqrt3-\sqrt2)>0.316`$. With $P(x)=\sqrt2 x+1.535x^2/k$ we have $`P'(x)<4.52`$ up to $k+1$. Thus
```math
0.316r\le 0.0508k+10.52+4.52p+
\frac{4.52^2}{4}(1+1/0.17)\lt 0.316(0.24k).
\tag{3}
```
The mass in $`[1.44,Q_3)`$ is below $0.17k$, since a mass $m$ there contributes at least $`(1-2/1.44^2)m^2>0.035m^2`$ when positive. Therefore the mass $J$ in $`[Q_2,1.44)`$ exceeds $0.50k$.

Separate the remaining ranges as follows.

| Range | Mass |
|---|---:|
| $`[1,1.38)`$ | $A$ |
| $`[1.38,Q_2)`$ | $C_0$ |
| $`[Q_3,2.08)`$ | $F_0$ |
| $`[2.08,\infty)`$ | $R$ |

In particular $`W=A+b+C_0+F_0+R`$ and $F_0+R=r$. In (1) for the block of mass $h$ the count is now at most
```math
h/\sqrt2-\alpha R,\qquad \alpha=1/\sqrt2-1/2.08.
```
Beyond $P(h)-5$, the extra diagonal cost and counting improvement together contribute at least
```math
\begin{aligned}
&(1-c)(2.08-\sqrt2)R+
\frac{3.07}{k}\big(\sqrt2\alpha h-\alpha^2 R\big)R\\
&\qquad\ge\big[0.66+3.07(0.319\cdot0.91-0.052\cdot0.24)\big]R
\gt 1.51R
\end{aligned}
```
when $`R>0`$. The $F_0$ to $J$ products lie in $`[\sqrt6,2.08\cdot1.44)`$ and score 2, so their excess in (1) contributes at least $0.34F_0J$. The $A$ to $J$ products are below $`1.38\cdot1.44<2`$ and contribute at least $0.58AJ$ on edges outside (1). The $C_0$ block contributes at least $0.47C_0^2$. Combining the disjoint estimates,
```math
D\ge P(h)-5+1.51R+0.34F_0J+0.58AJ+b^2+0.47C_0^2 .
```
Since $h\ge k-1-A-b-C_0$ and $`J>0.50k`$, this yields
```math
D\ge P(k)-9.52+1.51W-6.03(b+C_0)+b^2+0.47C_0^2 .
```
Completing the squares gives
```math
1.51W\le(1.465-\sqrt2)k+10.52+
\frac{6.03^2}{4}(1+1/0.47)
\lt 0.0508k+39 .
```

Finally a member of $`(Q_2,Q_3)`$ cannot have a tight edge to $`[Q_2,Q_3)`$ because the product lies strictly between the two thresholds. The nonnegative tight-edge weights with vertex sums $y_i$ therefore bound the mass in $`(Q_2,Q_3)`$ by $W$. If $n$ entries equal $Q_2$, then
```math
nQ_2\ge T-2W\ge k-1-2(0.0508k+39)/1.51
\gt 0.914\,kQ_2/\sqrt2 ,
```
using $`Q_2/\sqrt2<1.0003`$ and $k\ge3000$. This proves the proposition.
