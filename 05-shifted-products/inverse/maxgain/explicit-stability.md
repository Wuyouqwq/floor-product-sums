# An effective stabilization bound for every positive shift

Write $f_c(v)=\lfloor(1-c)v+c\rfloor$, $C(k)=k(k-1)/2$, and let
$\widehat F_c(T)$ be the greatest sum of pair scores over finite nonnegative
lists of sum at most $T$. For a tail $y$ put

```math
A=\sum_i f_c(y_i),\qquad E=\sum_i y_i-A,\qquad
K=\sum_{i\lt j} f_c(y_i y_j)-C(A),\qquad P_c(u)=\max_{E\le u}K.
```

**Theorem.** For $`0<c<1`$ and every integer $k\ge5$ with $ck\ge24/7$,

```math
\widehat F_c(k+u)=C(k)+P_c(u)\qquad(0\le u\lt 1).
```

Consequently $`k_0(c)\le\max\{5,\lceil24/(7c)\rceil\}`$. This implies
stability for $k\ge4/c$. The constant $4$ is optimal in a sufficient
condition of the form $k\ge B/c$ on the entire interval. Indeed, for
$c$ arbitrarily close to one, two copies of $\sqrt{3/2}$ and three of
$\sqrt{2/3}$ score seven at cost $`2\sqrt6<5`$, while $P_c=0$.

For $5\le k\le7$ the hypothesis gives $`c\ge24/49>(2\sqrt2-1)/(2\sqrt2+1)`$,
so the [all-budget binary theorem](../nearcritical/all-budgets.md) applies.
In this range $P_c=0$ also follows by appending arbitrarily many ones.
For $k\ge8$ the lower bound follows from the
[first](../plusone/first-jump.md) and [second](two-point-bound.md) jump
theorems. Every positive jump below one has a witness with $A\le8$, and
appending $k-A$ ones gives score $C(k)+K$. Here the absence of jumps for
$c\ge1/5$ follows as well by comparison with $c'\uparrow1/5$.
Indeed, a fixed tail with $`E<1`$ has $`f_{c'}(y_i)=\lfloor y_i\rfloor=f_c(y_i)`$
for all $`c'<c`$, and its pair scores can only increase. The first jump
cost tends to one.

We prove the upper bound for $k\ge8$ independently of the tail classification.

## 1. Two moment bounds from tight edges

Choose an optimal list of least total mass. Such a list exists because
the score is a bounded integer, and a given score can be certified by
finitely many integer edge demands with at most twice that many nonisolated
vertices. Their product constraints are closed. In logarithmic coordinates
these constraints are linear and strictly feasible. The multiplier equations
for minimizing the sum give nonnegative weights on tight edges, with total
incident weight equal to the value of each vertex. A tight edge of demand
$j\ge1$ has product $1+(j-1)/(1-c)$.

Remove the $n$ entries equal to one, keeping their incident weights for
the following estimates. Write $Q$ for the sum of the $h$ high entries
$`x>1`$, and $S$ for the sum of the low entries $`y<1`$. Put

```math
t=\frac{24}{7k}\le\min(c,3/7),\quad
a=\frac{2-t}{1-t},\quad d=4-2t,\quad q=\frac1d,\quad
L=\sum_{y\lt 1}y(1-y).
```

We claim

```math
h+L\le (1-q)Q+qS,\qquad
\sum_{x\gt 1}x^2\ge ah-(a-1)S+(1+a)L. \tag{1}
```

For the first inequality give each high endpoint the value $1-1/x$.
On a tight high pair $x,x'$ the product is at least $a$ and
$1/x+1/x'\le1+1/(xx')$, so the two values sum to at least $2q$.
A high endpoint tight with a one has $x\ge a$ and contributes at least $q$.
One tight with a low $y$ contributes at least $1-y$. All the low weight
$S$ goes to high endpoints. Summing with the multipliers gives
$Q-h\ge q(Q-S)+L$.

For the second inequality give each high endpoint the value
$x+a(1-1/x)$. On a tight high pair the sum equals
$2a+(x+x')(1-a/(xx'))\ge2a$. A high endpoint tight with a one
contributes at least $a$. One tight with $`y<1`$ contributes at least
$1+(1+a)(1-y)$. Thus

```math
\sum_{x\gt 1}x^2+a(Q-h)\ge a(Q-S)+S+(1+a)L,
```

as required.

## 2. The cost of losing a unit of integer part

Let $B$ be the score among the remaining entries. Set $m=k-n$,
$W=m+1$ and $`Z=Q+S<W`$. We have $A\le m$. If $A=m$, then $E\le u$
and the full score is $C(k)+K\le C(k)+P_c(u)$. Suppose $A\le m-1$.
To score at least $C(k)+1$ we need

```math
2B\ge m(m-1)+2n+2. \tag{2}
```

Every high pair scores at most $(1-t)xx'+t$. On a mixed pair the loss
$xy-f_c(xy)$ is at least $t(xy-1)_+\ge ty(xy-1)$, where $v_+=\max(v,0)$.
The mixed losses thus total at least $`t[Q(S-L)-Sh]_+`$. Low pairs score
zero. Expanding $Z^2-2B$ and using (1) gives

```math
\begin{aligned}
Z^2-2B
&\ge S^2+t(Q^2-h^2+h)+(1-t)\sum_{x\gt 1}x^2+2t[Q(S-L)-Sh]_+\\
&\ge D(Q,S,h,L),\\
D(Q,S,h,L)&=S^2-S+2h+t(Q^2-h^2)+(3-2t)L+2t[Q(S-L)-Sh]_+ .
\end{aligned}
```

Increase $Q$ to $W-S$, still denoted by $Q$. This preserves the first
constraint in (1) and strictly increases $(Q+S)^2-D$, whose one-sided
derivatives in $Q$ are at least $2(1-t)(Q+S)$. Since
$W^2-m(m-1)-2n-2=5W-6-2k$, it suffices to prove

```math
G=D-5W+6+2k\ge0,\qquad W=Q+S\le k+1. \tag{3}
```

## 3. A polygon with at most four vertices

Put $H=(1-q)Q+qS$. When $`Q(S-L)<Sh`$, decrease $L$ until equality.
This is possible since $h\le Q$, and can only decrease $D$. For $`QS>0`$
we can therefore minimize over the polygon

```math
h,L\ge0,\qquad h+L\le H,\qquad Sh+QL\le QS .
```

On it $D$ is concave in $(h,L)$, so its minimum occurs at a vertex.
The two sloping lines meet at $((1-q)Q,qS)$ when $Q\ne S$. If $Q=S$
the lines coincide. For $QS=0$ retain $h\le Q$, $L\le S$ and use the
same endpoint cases.

* **The axis $h=0$.** The expression is affine in $`L\in[0,S]`$. At its
  endpoints, completing squares gives, respectively,
  $`\displaystyle G\ge 6+2k-\frac{25}{4t}-\frac1{4(1-t)},\qquad G\ge 6+2k-\frac{25}{4t}-\frac{(3+2t)^2}{4}.`$
  Both are positive since $25/(4t)=175k/96$ and $t\le3/7$.
* **The endpoint $(Q,0)$ for $Q\le S$.** Here
  $`G=S^2-6S-3Q+6+2k\ge6+2k-81/4>0`$.
* **The intersection and the endpoint $(H,0)$ for $Q\ge S$.**
  The following computation handles the intersection for either ordering
  of $Q,S$. Substitution gives the two expressions for $D$, in order,
  $`\displaystyle \begin{aligned} D_0&=S^2-qS+2(1-q)Q+tq(2-q)Q^2,\\ D_1&=S^2-S+2H+t(Q^2-H^2)+2tqS(Q-S). \end{aligned}`$
  With $Q=W-S$, minimize each quadratic in $S$ over the real line.
  The coefficients of $S^2$ are $M_i/d^2$ with
  $M_0=16-9t$ and $M_1=4(1-t)(4-t)$. The resulting lower bounds
  for $G$ are $`R_i(W)/M_i`$, where
  $`\displaystyle \begin{aligned} R_0(W)&=t(7-4t)W^2-(56-15t-8t^2-t/d)W\\ &\quad +M_0(6+2k)-(7-4t)^2/4,\\ R_1(W)&=t(7-8t)W^2-(56-54t)W+M_1(6+2k)-(4-3t)^2 . \end{aligned}`$
  Both quadratics decrease on $W\le k+1$. Their derivatives at $k+1$
  are $-8+11t/7+t/d$ and $-8+92t/7-16t^2$, respectively. Finally
  $`\displaystyle \begin{aligned} R_0(k+1)&=\frac{3615}{196}-18t+\frac{24/7+t}{d}>0,\\ R_1(k+1)&=\frac{1272}{49}-\frac{437}{7}t+7t^2 \ge\frac{24}{49}>0 . \end{aligned}`$

This proves (3), excluding (2). The argument uses $`u<1`$ only through
$`Z<W`$, so the bound is simultaneous in $u$.
