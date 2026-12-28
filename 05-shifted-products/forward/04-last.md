# IV. The exact stabilization index for every positive shift

Use the normalization of [Part I](01-stable.md). A **row** means the whole interval $`[k,k+1)`$. Call the row exceptional if the stable prediction $C(k)+P_c(u)$ fails at least once. Write $k_0(c)$ for the least nonnegative starting integer above which the prediction always holds, including the starting row.

## The last row theorem

Put $r=\sqrt{(2-c)/(1-c)}$ and
```math
T(n,l)=nr+l/r,\qquad B(n,l)=n(n+l-1).
```
These are the prices and scores of $n$ copies of $r$ and $l$ copies of its reciprocal. Define $`h_i=\min(1,\tau_i)`$ for $i=1,2$, and $h_j=1$ for $j\ge3$. Take nonnegative integers $n,l$ and put
```math
J(c)=\max\big(\{4\}\cup\{k\ge5:
     j=B(n,l)-C(k)\gt 0,\ T(n,l)\lt k+h_j
     \text{ for some }n,l\}\big).
```

**Theorem.** For all $`0<c<1`$,
```math
\boxed{\ k_0(c)=J(c)+1.\ }
```
The function $k_0$ is nonincreasing and right-continuous. In fact if $K=k_0(c)-1\ge5$, then for every $`0\le u<1`$,
```math
\boxed{\ \widehat F_c(K+u)=
\max\big(\{C(K)+P_c(u)\}\cup\{B(n,l):T(n,l)\le K+u\}\big).\ }
```
If $K=4$ the exact value is $`6+\mathbf1_{\{4+u\ge2\sqrt6\}}`$. This is the binary construction with two copies of $\sqrt{3/2}$ and three reciprocal entries. The result concerns the last failing row. We make no assumption that all preceding rows fail.

[Part V](05-inversion.md) computes the integer $J(c)$ independently using only the two values above. For $`0<c\le0.01`$ it suffices to test at most 68 integers. For $`c>0.01`$ there are 38 quadratic endpoints plus four small rows. An equivalent global description takes the last hit gaining at least three points and adds just sixteen possible corrections, all necessary. Input comparisons in the [evaluator](two_value.py) use integers.

For $K\ge13$ put
```math
m=\lceil\sqrt{2K(K-1)+4}\rceil,\qquad p=m+1,\qquad
\beta=c/(2-c).
```
To evaluate the entire last row, use only the least **positive** integer $l\equiv p\pmod2$ satisfying
```math
l\ \ge\ [p-2(K+u)/r]/\beta .
```
Omit the option if $`l>p`$. Otherwise its score is $(m^2-(l-1)^2)/4$. The single-numerator lemma of Part V applies since $`Kc>2`$ on every such last row. For $`K<13`$ the direct formulas are in [the finite appendix](04-windows.md).

**Two examples.**

* At $c=1/65$, $K=202$ and $k_0=203$. The last gain of three comes from $141$ copies of $\sqrt{129}/8$ and four reciprocals. Its mass is $18445/(8\sqrt{129})=202.9989620897\ldots$ and its score is $20304=C(202)+3$. The eventual correction at that budget is two.
* At $c=81/1000$, $K=30$ and $k_0=31$. Put $r=\sqrt{1919/919}$. The last row jumps by one, one and three, with cumulative gains $0,1,2,5$ and successive cutoffs
```math
2r-2,\qquad 19r+5/r-30,\qquad 20r+3/r-30 .
```
They are approximately $0.890079,0.915864,0.976859$. From the next integer onwards only the first jump remains.

### How the proof is organized

The quantitative lemma below treats late rows $k\ge35$ by hand. It needs only Part I. The [finite appendix](04-windows.md) treats small rows and three boundary intervals using integer certificates. Section 4 combines both with the *two-value* results of Part V, which require neither of these structural arguments. Section 5 gives optimal uniform bounds. The entire argument is independent of the ordinary-floor local theorems.

## The quantitative lemma

**Lemma.** Suppose
```math
k\ge35,\qquad 0\lt c\le1/10,\qquad ck\ge2.59 .
```
If $`\widehat F_c(k+u)>C(k)+P_c(u)`$, every minimum-mass maximizing
list consists of copies of $r=\sqrt{a_2(c)}$ and $1/r$, up to order
and zeros.

## 1. An aggregate bound

Put $`\lambda=2.59,\ t=\lambda/k\le .074`$, and
$a_j(v)=1+(j-1)/(1-v)$. Denote the maximum by $C(k)+J$ and the
minimum mass by $T=k+v$. Then $`0<v<1`$ by the elementary diagonal
bound in Part I. If $J=1$ then $`v\le u<2r-2<.91`$.
Take the tight-edge multipliers of the minimum-mass realization of
the score graph in logarithmic coordinates. Indeed we minimize $\sum e^{v_i}$ subject to the linear inequalities $`v_i+v_j\ge\log a_{m_{ij}}(c)`$ for positive integer demands. Taking all $v_i$ sufficiently large gives strict feasibility. The multiplier equations supply nonnegative weights supported on the tight edges and summing at each vertex to its coordinate. This argument also works for a target score with isolated entries removed.

Strip the $n$ ones. Let $m=k-n$, $W=T-n=m+v$, and denote the score
and the sum of the labels $f_c(y)$ on the remainder by $B,L$.
We have $L\le m-1$ by the tail formula in Part I. In particular
$`n<T/2`$. Indeed the diagonal and the losses incident to the ones give
```math
T-1/4+2n(1+v)\le T^2-2(C(k)+J)\le T+2vT-v-v^2-2 .
```
Thus $m\ge17$. The score identity gives
```math
W^2-2B=W^2-m(m-1)-2n-2J-2n(m-L-1). \tag{1}
```

On the remainder let $Q,S$ be total masses above and below one,
respectively, and call the former entries high. Let $h$ count highs.
All the low weight ends at highs. Thus $X=Q-S=W-2S\ge0$.
Partition the remaining high endpoint mass as follows (each high-high
edge contributes twice its weight).
* $E$ comes from high-high edges of product $a_2(c)$ with equal endpoints.
* $A$ comes from such edges with unequal endpoints.
* $D$ comes from other high-high edges and high endpoints tight with a one.

Put $H=E+A$, so $X=H+D$. Define
```math
\rho(p)=(1-t)p+t-f_c(p)\quad (p\ge1),\qquad
R=\sum_{i\ne j,\ y_i,y_j\gt 1}\rho(y_i y_j)+2n(m-L-1).
```
We claim
```math
\boxed{\qquad 0\le R\le d H-N,\qquad d=.806,\quad N=.438k-1 .\qquad} \tag{2}
```
In particular $`H>k/2`$.

### Endpoint averages

Sum the two quantities $1/x$ and $(1-t)x+t/x$ over high endpoints
with their weights, giving respectively $h$ and
$(1-t)\sum_{\rm high}x^2+th$.
On the mass $H$ we can use an upper bound $z_H$ for the first
average and a lower bound $2z_H$ for the second. On $D$ we can use
$z_D$ and $3z_D$, where
```math
.68\le z_H\le .75-t/8,\qquad .55\le z_D\le2/3 .
```
In fact for a pair of product $p$ the averages are
$z=(1/x+1/x')/2$ and $`[(1-t)p+t]z`$, with
$1/\sqrt p\le z\le(1+1/p)/2$. For $p=a_2(c)$ take this $z$
since $1/r\ge3/\sqrt{19}$ and $(1+1/a_2(t))/2\le.75-t/8$.
For $p\ge a_3(c)$ take $\max(z,.55)$, using also
$`(1-t)\sqrt{a_3(c)}+t/\sqrt{a_3(c)}\ge3/\sqrt{a_3(c)}>1.65`$
by $c\le1/10$. An endpoint tight with a one allows $.55$ since
$x\ge a_2(c)$. Average with the corresponding weights.

Write $`zX=z_H H+z_DD`$ and $sS=\sum_{\rm low} y^2$
(with arbitrary admissible averages for zero masses). High endpoints
matched to lows contribute at most $sS$ and at least $S$ to the two
sums respectively, since $xy\ge1$. Hence $h\le zX+sS$.
The mixed-pair loss is at least
$`t[QsS-Sh]_+\ge tXS[s-z]_+`$ by $xy-f_c(xy)\ge ty(xy-1)$.
Consequently
```math
t(Q^2-h^2)+2tXS[s-z]_+\ge t(1-z^2)XW
```
by $`1-zs+[s-z]_+\ge1-z^2`$.
Using (1), the small block including its diagonal, and the endpoint
estimates yields
```math
W^2-m(m-1)-2n-2J\ \ge\
S^2+S+2zX+z_DD+t(1-z^2)XW+R.
```
Define $f_j(w)$ to be the minimum of $jz+tw(1-z^2)$ on the
displayed interval for $z_H$ if $j=2$ and $z_D$ if $j=3$.
By concavity, the right side is at least
```math
S^2+S+f_3(W)(W-2S)-(f_3(W)-f_2(W))H+R .
```

### Completing squares

The difference $`f_3(w)-f_2(w)`$ increases with $w$ since the two
intervals are disjoint and ordered. At $w=k+1$ both minima use the
larger endpoint by concavity and direct comparison. Thus
```math
f_3(W)-f_2(W)\le
2+\tfrac59(\lambda+t)-2(.75-t/8)
-(\lambda+t)[1-(.75-t/8)^2]\lt d .
```
The expression decreases for $0\le t\le.074$.

Put $V=m+1$. The function $f_3(w)(w-2S)$ has one-sided derivatives
below 6 for $W\le w\le V$. Replacing $W$ by $V$ in this term costs
at most $6(1-v)$, covered by
```math
(3k-3-5n)-[W^2-m(m-1)-2n-2J]
=(2m+1+v)(1-v)+2J-4\ge6(1-v)
```
using $m\ge17$ and the restriction on $v$ when $J=1$.
Minimizing over $S$ now gives
```math
dH-R\ \ge\ f_3(V)V+2k+8-5V-[f_3(V)-1/2]^2 . \tag{3}
```
There are two possibilities.

* For $z_D=2/3$, the minimizing endpoint in the definition of $f_3$
  gives $f_3(V)=2+a V/k$, $a=5\lambda/9$. The right side decreases
  with $V\le k+1$ since $`2a(1+1/k)<3`$. At $V=k+1$ it equals
  $`\displaystyle (a-1)k+5+2a+a/k-(1.5+a+a/k)^2 \ge (a-1)k+5+2a+a/35-(1.5+a+a/35)^2>N .`$
* For the other endpoint, $f_3(V)=1.65+b V/k$, $b=.6975\lambda$.
  Completing the square in $V$ and using $`1.15+b V/k<3.01`$
  gives at least $`(2-3.35^2/(4b))k+8-3.01^2>N`$.

This proves (2).

## 2. An equal pair of endpoints

Write $\mu=.27$. On any high pair with $`r<p<a_2(c)`$,
```math
\rho(p)/p=(1-t)(1-1/p)\gt \mu .
```
In particular an endpoint $`x<r`$ of an unequal two-point edge paired
with $r$ has this property. The total masses of these lower endpoints
and of the exact copies of $r$ are at least $A/2$ and $E$, so
```math
R\ge\mu AE .
```

Suppose $E\ge A$. Then $`E>k/4`$ by (2), so $`\mu E>d`$ and
$\mu E A$ covers the term $dA$ in (2). It follows first that
$`E\ge N/d>k/2`$. Write $b$ for the number of exact copies of $r$,
so $br\ge E$. If $n\ge1$, then $m-L\ge b(r-1)-v$ and hence
```math
dE-N\ge2n(m-L-1)\gt 2(1-1/r)E-4 .
```
This is impossible since $`N>(d-.58)(k+1)+4`$.
If any high is in $(1,r)$, we have $R\ge2\mu E$ from this single
entry with all copies of $r$. Thus
```math
N\le dE+dA-\mu E\max(2,A)\le(d-2\mu)E+2d,
```
again impossible since $E\le k+1$. Therefore $n=0$ and every high
is at least $r$.

For every entry $y$ put
```math
b_y=f_c(ry),\qquad u_y=\begin{cases}ry,&b_y\le1,\\2y/r,&b_y\ge2.\end{cases}
\qquad E'=\sum_y(u_y-b_y),\qquad \Delta=Q-rh.
```
We have $`u_y\ge b_y`$ by the thresholds. We next prove $`E'<1/2`$.
Each copy of $r$ contributes the following excess over the linear
high-pair bound on its pair with another high $y$:
```math
(1-c)ry+c-f_c(ry)=u_y-b_y-c(y/r-1).
```
The right side vanishes at $y=r$. On a mixed pair with $r$ the
ordinary loss is exactly $`u_y-b_y`$. Thus
```math
\begin{aligned}
T^2-2(C(k)+J)
&\ge S^2+(1-c)\sum_{\rm high}y^2+c(Q^2-h^2+h)+2bE'-2bc\Delta/r\\
&\ge S^2+2Q/r+c(1-1/r^2)Q^2+2bE'.
\end{aligned}
```
Indeed $Q^2/r^2-h^2\ge2b\Delta/r$ and
$(1-c)y^2+c\ge 2y/r$ on $y\ge r$.
Use $`2/r>1.376`$ and $c(1-1/r^2)\ge1.295/k$.
Increasing $T$ to $k+1$ in the resulting upper bound on $2bE'$
and allowing $J=1$ gives
```math
\begin{aligned}
2bE'&\lt 3k-1-S^2-1.376(k+1-S)-1.295(k+1-S)^2/k\\
&\le .329k-1-1.376-2.59+(1.376+2.59\cdot36/35)^2/4
\lt .33k\lt b .
\end{aligned}
```
This proves the error estimate. The following local comparison now shows that the least-mass optimizer uses only $r$ and $1/r$.
Its pair-score comparison applies since
$`f_c(yy')\le\lfloor u_y u_{y'}/2\rfloor`$.
Indeed the right-side product before flooring is at least $yy'$
if at least one entry is low. Otherwise
$(1-c)yy'+c\le2yy'/r^2$ by $yy'\ge r^2$.

### The local comparison

Here $n$ denotes the number of principal copies of $r$, $B$ is the full score, and $`b_i=b_{y_i}`$, $`e'_i=u_{y_i}-b_i`$ on the tail outside these copies. We use only $`E'<1/2`$ and the tail product comparison above.

Write $`P=2n+\sum_{\rm tail}b_i`$ and let $l$ count labels one in the
tail. We prove
```math
B\le\frac{(P-1)^2-(l-1)^2}{4}. \tag{L}
```
For this paragraph write $`e_i=e'_i`$ and use the score upper bounds
$`\lfloor(b_i+e_i)(b_j+e_j)/2\rfloor`$ on the tail. The increment is this
bound minus $`b_i b_j/2`$. The full score minus $(P^2-2P)/4$ is bounded
above by the sum of increments plus $`\sum_i b_i(2-b_i)/4`$ on the tail.
Among labels $0,1,2$ no increment is positive, and each pair of ones
contributes $-1/2$. Thus these labels alone give $l(2-l)/4$.

Let $L,X$ be the error totals on labels at most two and labels $b_i\ge3$,
respectively. For a high label $b_i$ let $q_i$ be the sum of positive
increments against low labels. Each such increment $p$ satisfies
$b_j\le2p$ for its low partner. Hence
```math
2q_i(1-e_i)\le(b_i+e_i)L,\qquad
q_i\le b_i E'/2,
```
the latter by $L\le E'-e_i$ and $`(b_i+1)E'\le b_i`$.
Summing product increments over high pairs and using the first inequality
on low-high pairs, all increments involving highs together contribute at most
```math
\sum_{b_i\ge3}\left\{\frac{b_i E'}2+
        e_i\left(q_i-\frac{b_i}2+\frac L2+\frac X4\right)\right\}
\le\sum_{b_i\ge3}\frac{b_i(b_i-2)}4.
```
The parenthesis is nonpositive since $`E'<1/2`$. This proves (L).

Now
```math
T\ge Pr/2-\frac{\delta}{2r}\left(l-\sum_{b_i\ge3}(b_i-2)\right).
```
If $l\equiv P\pmod2$, take $l$ copies of $1/r$ and $(P-l)/2$ copies
of $r$. Their cost is at most $T$ and their score is the right side
of (L). Equality of cost requires all entries to have these two values.
For mismatched parity there is an odd label at least three, so take
$l-1$ small copies if $l\ge1$, or one small copy if $l=0$, and fill
the same numerator with copies of $r$. This is affordable and scores
at least $B$, using integrality when $l=1$. If $l=0$ there is a strict
saving. If $l\ge2$ the score strictly increases. If $l=1$, equality of
cost requires a single high label three and all entries at their prices.
But $1/r,a_3/r$ cost $2r$ and score just one together, while two copies
of $r$ score two, with unchanged interaction with the other principal
entries. This finishes the equal-endpoint case.

## 3. An unequal pair of endpoints

Suppose instead that $A\ge E$. Partition $`A=\sum_i A_i`$ by distinct
endpoint pairs $`x_i<r<y_i=a_2(c)/x_i`$, with $x_i$ increasing.
Let $`M=\max_i A_i`$ and write $(x,y)$ for one such pair, with full
multiplicities $i,j$, so $ix,jy\ge M/2$. Let $`R_*`$ denote the
ordered losses $\rho$ within the copies of $x$ and within the copies
of $y$.

For two different endpoint pairs in the indicated order, the smaller
lower endpoint times the smaller upper endpoint lies in $(r,a_2(c))$.
Thus, using disjoint sets of ordered pairs,
```math
\begin{aligned}
R-R_*&\ge\mu AE+(\mu/2)\sum_{i\lt j} A_i A_j\\
&\ge\mu[A(H-A)+A(A-M)/4]\ge\mu H(H-M)/4 .
\end{aligned}
```
The last inequality follows by concavity on $H/2\le A\le H$.
Since $`\mu H/4>d`$ by (2), we obtain
```math
R_*\le d M-N,\qquad M\ge N/d\gt k/2 . \tag{4}
```

We have $`1<x^2<a_2(c)`$ and $`y^2<a_5(c)`$. Take $l=4$, or
$l=3$ if $`y<\sqrt{a_4(c)}`$. Put $`G=a_2(t)^2/a_l(t)>1`$.
Since $x^2 y^2=a_2(c)^2$,
```math
\rho(x^2)/x^2+\rho(y^2)/y^2
\ge(1-t)(1-1/x^2+[1-x^2/G]_+)\ge(1-t)(1-1/G),
```
by concavity for $1\le x^2\le G$ and monotonicity thereafter.
Both $x,y$ are at most $19/9$ so $i(i-1)x^2$ and $j(j-1)y^2$
are at least $M(M-4.23)/4$. Using the weaker $l=4$ estimate for both choices, since $`a_3(t)<a_4(t)`$, we obtain
```math
R_*\ge\frac{t(1-t)}{4(2-t)^2}M(M-4.23)
\ge\frac{.16}{k}M(M-4.23).
```
Substituting in (4) gives
```math
M\gt .555k,\qquad M\gt .57k\quad(k\ge46). \tag{5}
```
Indeed for $s=M/k$ we require
$k(.438-.806s+.16s^2)\le1+.16\cdot4.23s$.
This fails at $s=.555$ for $k\ge35$, and at $s=.57$ for $k\ge46$,
hence also at smaller $s$.
With $l=3$ the bound is $`R_*\ge.0575 M(M-4.23)`$ since
$`(1-t)(1-1/G)=(1-t)/(2-t)^2>.23`$. This contradicts (4) and (5).
Thus
```math
z_4=\sqrt{a_4(c)}\le y\le a_2(c),\quad
1\lt x\le a_2(c)/z_4\lt 1.02 .
```
In particular the scores on $x,x$ and $y,y$ are 1 and 4,
respectively, and the cross score is 2.

### Replacing the cluster

Put $p=i+2j$, $\sigma=i(x-1)+j(y-2)$.
We have $`i>.49M,\ j\ge9M/38`$ and
```math
\sigma\ge M(1-1/(2x)-1/y)
\ge M(1/2-1/a_2(c))\ge\lambda M/(4k).
```
Indeed $`1/(2x)+x/a_2(c)\le1/2+1/a_2(c)`$ by $2x\le a_2(c)$.
Also $y-2\ge5(x-1)$, since this holds at $y=z_4$ by
$3\sqrt{4+3\delta}\ge6+2\delta$.

Let the rest of the original list, including stripped ones, have
mass $V_0=T-p-\sigma$ and score $B_0$. In particular
$`V_0<k+1-M<i+5j`$ by (5), so $`(x-1)V_0<\sigma`$.
We also have $`S<2j`$ since $`S^2-S<2k`$ by the diagonal bound,
so $`S<1/2+\sqrt{2k+1/4}<.26 k`$.

Give every remaining term $s$ the label $f_c(xs)$, with sum $L_0$.
Since $`L_0\le xV_0<V_0+\sigma`$, the integer $w=k-p-L_0$ is
nonnegative. Against the remaining list a copy of $y$ scores at most
$2V_0+(y-2)S$. Indeed $f_c(ys)\le2s$ for $s\ge1$ since
$(1-c)y\le 2-c$, and $f_c(ys)\le ys$ otherwise.
Subtracting $2L_0$ leaves strictly less than
$`2(V_0+\sigma-L_0)<2(w+1)`$, hence at most $2w+1$.
The cluster has score $C(p)-j$. Consequently
```math
C(k)+J\le B_0+C(p)+p(L_0+w)-iw,\qquad
J\le B_0-C(k-p)-iw . \tag{6}
```

If $w=0$, replace the cluster by $p$ ones. Raise each remaining
coordinate to at least the threshold of its assigned label,
at cost at most $`(x-1)V_0<\sigma`$. The score does not decrease
by (6), contradicting minimum mass.

If $w\ge1$, write $q=k-p\ge1$. Then $`B_0\le C(V_0)+1/8`$
by Part I. Necessarily $`V_0>q`$, since on $`[0,q]`$ the maximum of
$C$ is $C(q)$. Thus $`0<V_0-q=v-\sigma<1-\sigma`$ and $`M<k+1`$.
We have
```math
\begin{aligned}
C(V_0)-C(q)
&\le (1-\sigma)(q-\sigma/2)\\
&\le (1-\sigma)(k-M)+1/8,
\end{aligned}
```
by $q\le k-M+\sigma$ and $\sigma(1-\sigma)\le1/4$.
If $M\ge k$ this already contradicts (6). Otherwise with $s=M/k$
we obtain
```math
J\lt  k[(1-.6475s)(1-s)-.49s]+1/4\lt 1 .
```
For the last inequality use (5). The bracket is decreasing on
$0\le s\le1$, is below $.014$ at $.555$, and is negative at
$.57$. This final contradiction proves the lemma.

## 4. Assembly of the last row theorem

**Propagation.** Suppose $k\ge14$ and the whole row is stable at some $`0.08\le c_0<1/5`$. Then it stays stable at every larger shift. Up to $c=1/5$ the only stable price below or at 1 is $2z-2$, where $z=\sqrt{a_2(c)}$. To prove stability we must exclude scores $C(k)+G$ or higher at total mass strictly below
```math
T_G=\begin{cases} k-2+2z,&G=1,\\ k+1,&G=2.\end{cases}
```
The second exclusion persists by monotonicity. For the first, fix a positive edge-demand graph of score above $C(k)$ and denote its minimum mass by $M(z)$. This is continuous, since a slight uniform expansion covers a slight increase of shift, and nondecreasing. At a minimum, the multiplier equations in log coordinates supply nonnegative weights on tight edges with incident sums equal to the vertex coordinates. Strict feasibility follows by taking all coordinates large.

Whenever $`M(z)=k+x<T_1`$, the sum of the labels $`f_c(y_i)`$ is at most $k-1$ by Part I. The same holds with $T_2$ in place of $T_1$ for a score of at least $C(k)+2$. Write $m$ for the number of ones, $Q$ for the sum above one and $S$ for the sum below one. The diagonal and the losses incident to ones give
```math
S^2-S+2m(1+x)\le 2kx+x^2-x-2.
```
Indeed the diagonal on entries at least one is at least their sum, the small block costs $S^2$, and incident losses count $2m$ times the difference of total mass and label sum. Also $`0<x<1`$ by the bound $`M^2-2\,\mathrm{score}\ge M-1/4`$. Thus $`m<k/2`$. It follows that
```math
Q-S\ge k+x-m-1-2\sqrt{2(k-m)x+x^2-x-2m-7/4}
\ge k/2-57/16\gt 3.
```
The middle expression decreases with $x\le1$ wherever defined, since $k-m\ge7$. Set $x=1$ and minimize over real $m$ to obtain the last bound.

Tight edges of demand at least two have total weight at least $(Q-S)/2\ge z$ for $z\le3/2$. Indeed all weight at small entries goes to highs and any tight edge joining two entries at least one, with one strictly above one, has demand at least two. For $`z'>z`$ use the weights at $z$ and AM–GM on the ratios of new to old vertex coordinates. A tight edge of demand $j$ contributes at least $`2\lambda_e\sqrt{a_j(z')/a_j(z)}`$ to the new mass, writing $a_j(z)=(j-1)z^2-(j-2)$. The square root is at least $z'/z$ for $j\ge2$. Hence $M(z')\ge M(z)+2(z'-z)$. On an open interval of violations $M(z)-2z$ is nondecreasing. Continuity forbids such an interval from starting at or after a verified left endpoint. This covers $z\le3/2$, and monotonicity covers larger shifts.

**Which rows need the structural lemma?** Use the two-value result of Part V independently of the present theorem. Write $J=J(c)$ again for the last two-value win, with default 4. For $`0<c\le.01`$ its Section 6 gives $J\ge300$, $cJ\ge2.93$. Thus for every $k\ge J$ the quantitative lemma applies, proving the maximum formula in the theorem. It gives stability for $`k>J`$ and a genuine exception at $J$.

For $`.01<c<.2`$, $13\le J\le301$. The lower bound follows from $(8,3)$ at $k=13$, and the upper bound from the threshold table of Part V. Let $\gamma_i$ be the entry of that table for the integer $14\le i\le301$. Thus
```math
J\lt i\quad\Longleftrightarrow\quad c\ge\gamma_i.
```
The accompanying [integer checks](two_value.py) take each lower grid bound $a/10^6$ of that table in turn. They show the following.

* If $35\le k\le301$ and $`k>J`$, then $kc\ge2.59$. In fact the least grid product using $k\ge35$ in each range is $36\cdot.072127=2.596572$.
* If $k=J\ge35$, use the **next** threshold $\gamma_{k+1}$ instead. For $k=301$ use $`c>.01`$. The same $2.59$ bound works except at $35,47,59$. These are covered by the [finite appendix](04-windows.md), which includes the entire closed intervals between consecutive threshold bounds at those rows.

Larger $k$ have $`kc>3.02`$ if $`k>301`$. This proves the claim for $k\ge\max(35,J)$ up to shift $.1$. At $.1$ we have $J=28$, so propagation proves stability at every $k\ge35$ for every $`c>.1`$. The appendix covers all $13\le k\le34$ with $k\ge J$ up to $c=.2$, since this condition is precisely $c\ge\gamma_{k+1}$ in the present range. We have proved the claim for the remaining shifts below $.2$.

For $c\ge.2$ the appendix and propagation give stability for $k\ge13$. The small-row proof in the appendix gives the four possibilities $11,8,6,4$ for the last exception and its exact profile in each case. These are precisely the three two-value records at such shifts and the default in Part V. This completes the proof for arbitrary lists.

**Endpoints.** For $k\ge13$ a two-value list with positive gain at mass below $k+1$ must have $`l<2n`$, since otherwise
```math
n(n+l-1)\lt 3nl/2\le3(k+1)^2/8\lt C(k).
```
Consequently every three-point price used for $J_3$ in this range increases strictly with $c$. All sixteen simplified tests in Part V are strict increasing-price tests too. The small shifts have $J\ge13$, and the four small-row intervals are left-closed. The size bound of Part V makes the tests locally finite at every positive shift. Thus $k_0$ is nonincreasing and right-continuous. For $K=J\ge13$ the smallest certified $Kc$ in $`.01<c<.2`$ is bounded below by $`13\cdot.161002>2`$. Section 5 of Part V now proves the asserted single-numerator formula.

## 5. Optimal bounds with a constant offset

Write $\Lambda=6-2\sqrt2$. For each nonnegative integer $b$ let $A_b$ be the **largest** real number such that
```math
k\ge b,\qquad c(k+A_b)\ge\Lambda
\quad\Longrightarrow\quad
\widehat F_c(k+u)=C(k)+P_c(u)\quad(0\le u\lt 1).
```
Let $`c_{11},c_{74}`$ be the shifts solving $7r+2/r=12$ and $51r+3/r=75$, respectively. Then
```math
\boxed{\quad A_b=
 \begin{cases}
 \Lambda-4 & b\le4,\\
 \Lambda/c_{11}-11 & 5\le b\le11,\\
 \Lambda/c_{74}-74 & 12\le b\le74,\\
 (113-44\sqrt2)/14 & b\ge75 .
 \end{cases}\quad}
```
The four values are approximately $-.828427$, $1.714537$, $2.436250$ and $3.626757$. In particular $ck\ge\Lambda$ suffices for $k\ge5$, with sharp multiplicative constant even after any finite number of rows is omitted. Without omitting any rows the sharp multiplicative constant is 4.

**Proof.** It suffices to take the infimum of $N-K$, $N=\Lambda/c$, over last exceptions $K\ge b$, and to check that the infimum is never attained. If $c\le.01$, Part V, (5) gives $`N-K>(113-44\sqrt2)/14`$. By Part III, Section 4 this bound is approached along arbitrarily large last exceptions.

For the other shifts use the open upper endpoints of the records. The rows $K=6,8,13$ give $`N-K>3.06,3.68,2.85`$, respectively. At $K=4,11,74$ the corresponding infima are the first three displayed answers, approached as $c$ increases to $`1,c_{11},c_{74}`$. For clarity the remaining grid comparisons are
```math
\frac{3171570}{a+1}-K\gt
\begin{cases}
 2.60 &16\le K\lt 74,\\
 3.67 &75\le K\le301 .
\end{cases}
```
Here $a$ is the lower grid numerator at row $K$ and we used $`\Lambda>3.17157`$. These integer comparisons are included in the verifier. The strict bounds and the approaching sequences prove both optimality and validity at equality. For the multiplicative statement use $cK\to\Lambda$ as $c\downarrow0$ and the row $K=4$ as $c\uparrow1$.
