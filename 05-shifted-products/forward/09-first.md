# IX. The first gain over all integer rows

Use [Part I](01-stable.md) and set
```math
\alpha=\sqrt2,\quad \beta=(\alpha-1)/2,\quad
r=\sqrt{(2-c)/(1-c)},\qquad
U(c)=\inf\{u\in[0,1):\widehat F_c(k+u)\gt C(k)\text{ for some integer }k\ge0\}.
```
Here the integer part may be chosen freely. The first jump in Part I instead requires the same gain in **every sufficiently late row**.

**Global theorem.** For every positive shift below one, this infimum is a minimum, given by
```math
\boxed{\ U(c)=\min\{2\sqrt2-2,\ u_*(c)\},\qquad
u_*(c)=\min_{\substack{n(n+\ell-1)\gt C(k)\\ nr+\ell/r\lt k+1}}(nr+\ell/r-k).\ }
```
In the minimum use nonnegative integers and take $+\infty$ for no option. Each minimizing row gains exactly one point at this price, with a unique realization up to permutation and zeros. The first option is the list $(\alpha,1/\alpha,1/\alpha)$ in row 2. The second uses $n$ copies of $r$ and $\ell$ of $1/r$. Section 1 gives the complete selection rule, including ties. The binary option starts to minimize at $c_b=0.36176323134\ldots$ and is the sole minimizer for $`c>c_b`$.

Two Pell norms control all the other rows. The second norm wins in infinitely many windows of width asymptotic to $`2\sqrt2\,c^{3/2}`$. Even at the lowest possible gain there is therefore a difference between a leading-order envelope and the exact answer. For example, at $c=2/1683$ the winning row is 62, saving $1/2378$ against both neighboring candidates. In particular
```math
\liminf_{c\downarrow0}\frac{U(c)-\beta}{\sqrt c}=\frac{\sqrt{14}}4,\qquad
\limsup_{c\downarrow0}\frac{U(c)-\beta}{\sqrt c}=\frac{3\sqrt2}4.
```

**First-quarter theorem.** For every $k\ge0$, $0\le u\le1/4$ and even allowing $c=0$, the exact answer is the larger of $C(k)$ and the two-value scores at this budget. For $u\le\beta$ there is no gain in any row. Section 2 gives a short proof and a single rounding test. It requires no finite verification. For $c=0$ the infimum $\beta$ follows by taking growing norm $-7$ rows, and it is not attained.

The global theorem uses the first-quarter method with the shift loss retained in Section 3 and two short exact checks for $k\le29$ in [the finite appendix](04-windows.md). No ordinary-floor classification is used. [Part X](10-fraction.md) describes the transition through $u=\beta+O(\sqrt c)$ and the later stabilization for a fixed fractional budget.

## 1. The earliest gain in the two-value family

Write $q=\sqrt2$, $r=\sqrt{a_2(c)}$, so $c=(r^2-2)/(r^2-1)$ and $`r>q`$. Let $`u_*(c)`$ be the smallest $`0\le u<1`$ at which **some** $k$ admits a gain over $C(k)$ using $n$ copies of $r$ and $\ell$ copies of $1/r$. Use $+\infty$ for an empty set. The score and price are
```math
n(n+\ell-1),\qquad u=nr+\ell/r-k .
```
There is a gain exactly for $`0<c<2/3`$. Two Pell norms, $-7$ and $-9$, give the entire minimum, including all ties. The second wins infinitely many narrow intervals accumulating at zero.

### Exact rule

Let $V=3+2q$ and, for $j\ge0$, put
```math
A_j=(1+2q)V^j,\qquad B_j=(5+4q)V^j,\qquad
E_j=(3+3q)V^j=(A_j+B_j)/2 .
```
For an entry $x+qm$ take $k=(x+1)/2$. For $`A_j,B_j`$ take $(n,\ell)=(m/2,1)$, and for $E_j$ take $((m-1)/2,2)$. Every listed score is $C(k)+1$.

Write
```math
a_j+qb_j=V^{j+1},\qquad P_j+qQ_j=(2+q)V^j,\qquad
\sigma_j=a_j/b_j,\qquad \sigma_{-1}=+\infty .
```
Here $a_j$ in the ratio denotes an integer coefficient, separate from the function $a_j(c)$. Define
```math
L_j=\frac{P_j+\sqrt{P_j^2+8(Q_j+1)}}{2(Q_j+1)},\qquad
R_j=\frac{P_j+\sqrt{P_j^2-8(Q_j-1)}}{2(Q_j-1)}\quad(j\ge1),
```
with the same formula for $L_0=(1+\sqrt5)/2$ and $R_0=+\infty$.

For $`q<r<2`$, select the sector $`\sigma_j<r<\sigma_{j-1}`$. Read the minimizing entry in increasing order of $r$.

| Range inside the sector | Minimizer |
|---|---|
| $`r<L_j`$ | $B_j$ |
| $`L_j<r<R_j`$ | $E_j$ |
| $`R_j<r`$ | $A_j$ |

At $L_j$ take both $`B_j,E_j`$, at finite $R_j$ take both $`E_j,A_j`$, and at $\sigma_j$ take both $`A_{j+1},B_j`$. There are no other ties. For $r\ge2$ the minimum is $+\infty$. In particular $A_0$, corresponding to $k=1$, is never selected.

### Why no other norms occur

The cases $k=0,1$ are impossible because even one positive pair costs at least 2. For $k=2$, the two-value patterns of score at least two below mass 3 can only be $(n,\ell)=(2,0),(1,2)$. Indeed three highs already cost more than 3, two highs with a low cost at least $`2r+1/r>3`$, and one high with three lows costs at least $2\sqrt3$. The second pattern costs less than the first by $`r-2/r>0`$ and is feasible exactly for $`r<2`$. This gives an available upper bound below 1 throughout the claimed range. More generally no strictly positive gain can have a negative price, by $`T^2-2\,\mathrm{score}\ge T-1/4`$ for total mass $T$.

Suppose first that $`q<r\le8/5`$. Set
```math
b=\ell-1,\qquad m=2n+b,\qquad x=2k-1,\qquad D=2m^2-x^2.
```
The gain is $(D+1-2b^2)/8$. Hence $D\ge7+2b^2$ and $D\equiv7+2b^2\pmod8$. With
```math
Y=x+qm,\qquad t=\sqrt{\frac{r-q}{r+q}},\qquad K=\frac{2q\sqrt{r^2-2}}r
```
the exact price is
```math
u=\frac1r-\frac12+\frac{\sqrt{r^2-2}}{4q}
\left(tY+\frac D{tY}-Kb\right). \tag{P}
```
Here $`K\le\sqrt7/2<4/3`$.

For $D=7$ we need $b=0$, and all positive solutions $Y$ are $`A_j,B_j`$. For $D=9$ we need $b=\pm1$, and the cheaper sign is $+1$. All positive solutions are $E_j$. To see the lists directly, divide $Y$ by $V$, sending $(x,m)$ to $(3x-4m,3m-2x)$. Both entries remain positive and $m$ decreases for $`D=7,\ m\ge6`$ or $`D=9,\ m\ge7`$, by squaring. Below these bounds the only solutions are $(1,2),(5,4)$ and $(3,3)$ respectively.

The minimum of the parentheses in (P) over $D=7$ is at most 6. Indeed $\sqrt7/t\ge A_0$, and the consecutive ratios of the interlaced $`A_j,B_j`$ are
```math
\frac{11+6q}{7},\qquad \frac{9+4q}{7}.
```
Choose the nearest entry on the logarithmic scale. With $R=(11+6q)/7$, the resulting bound is $\sqrt7(\sqrt R+1/\sqrt R)=6$. We may include the formal $A_0$ in this comparison because $B_0$ is cheaper for $`r<2`$.

For $`D>9`$ the parentheses are strictly greater than 6. When $`|b|\le1`$, use $D\ge15$ and $2\sqrt D-Kb$. When $b=2$, the first candidate $D=15$ is impossible, since reduction modulo 3 would force $3\mid x,m$ and then $9\mid D$. Hence $D\ge23$. For $b\ge3$, use
```math
2\sqrt D-Kb\gt 2\sqrt{7+2b^2}-4b/3\ge6,
```
the last expression increasing from $b=3$. This proves the reduction.

### The crossings

The entries of norm $-7$ have prices with common $1/r$ term. Adjacent lines $`A_j,B_j`$ cross at $`\rho_j=P_j/Q_j`$, and $`B_j,A_{j+1}`$ at $\sigma_j$, by subtraction. These crossings are in strict order
```math
\sigma_j\lt \rho_j\lt \sigma_{j-1}.
```
Indeed multiplication by $V$ preserves determinants, so
```math
P_j-Q_j\sigma_j=1/b_j,\qquad
P_j-Q_j\sigma_{j-1}=-1/b_{j-1}\quad(j\ge1\text{ for the second}).
```
Also $\sigma_j\downarrow q$. By comparison of successive lines this is the lower envelope for norm $-7$.

The price of $E_j$ is the average of those of $`A_j,B_j`$ minus $(r-2/r)/2$. Thus it beats both exactly when
```math
|P_j-Q_jr|\lt r-2/r.
```
For $j\ge1$ the left and right equalities on the two sides of $\rho_j$ have the respective roots $`L_j,R_j`$ displayed above. They lie strictly inside the sector because $`\sigma_i-2/\sigma_i=1/(a_i b_i)<1/b_i`$. On $`r>q`$ the two relevant functions are strictly monotone on their respective sides, using $Q_j\ge7$. For $j=0$ the condition on $`q<r<2`$ is just $`r>L_0`$. Hence the intervals are disjoint and each $E_j$ that wins against its two neighbors wins globally. This proves all crossing and tie assertions up to $8/5$.

### Larger shifts

For $r\ge8/5$, a feasible gain requires $`r<k+1`$ and
```math
C(k)+1\le n(n+\ell-1)
\lt  n(r(k+1)-1)-(r^2-1)n^2
\le\frac{(r(k+1)-1)^2}{4(r^2-1)}
\le\frac{(8k+3)^2}{156}.
```
The last quotient before substitution is decreasing for $`r<k+1`$. This excludes $k\ge8$. For $3\le k\le7$ take $`1\le n<5(k+1)/8`$. In increasing order of $n$, the least required low counts $\lceil(C(k)+1)/n\rceil-n+1$ are
```math
(4,1),\quad(7,3,1),\quad(11,5,2),\quad
(16,7,4,1),\quad(22,10,6,3).
```
Evaluating $nr+\ell/r$ at $\max(8/5,\sqrt{\ell/n})$ excludes all except $(k,n,\ell)=(3,2,1)$, namely $B_0$. Adding even one low there costs at least $`2r+2/r>4`$. Comparing with $E_0$ from $k=2$ gives the single crossing $L_0$, and no price is below 1 at or beyond $r=2$. This completes the proof.

### Consequences

For example $r=58/41$ gives $c=2/1683$. At the crossing of $(x,m)=(65,46),(181,128)$, the norm $-9$ solution $(123,87)$ takes $(k,n,\ell)=(62,43,2)$ and saves exactly $1/2378$ against both.

More generally $`P_j^2-2Q_j^2=2`$ gives $`c_j=2/(Q_j^2+2)`$ at $\rho_j$. At this point $E_j$ saves $`1/(P_jQ_j)`$. Since the derivative of $r-2/r$ stays bounded near $q$, each distance from $\rho_j$ to the adjacent switch is asymptotic to $\sqrt2/Q_j^3$. Thus the width of the winning interval in $c$ is asymptotic to $`8/Q_j^3\sim2\sqrt2\,c_j^{3/2}`$. Formula (P) also yields
```math
\liminf_{c\downarrow0}\frac{u_*(c)-(q-1)/2}{\sqrt c}=\frac{\sqrt{14}}4,
\qquad
\limsup_{c\downarrow0}\frac{u_*(c)-(q-1)/2}{\sqrt c}=\frac{3q}4 .
```
The lower extreme occurs in the limit along $tA_j=\sqrt7$, and the upper along $r=\rho_j$, where the norm $-7$ envelope in parentheses equals 6 and the saving in parentheses is $K=o(1)$.

**Comparison with the unrestricted binary witness.** The list $(q,1/q,1/q)$ always earns two at $k=2$ and costs fractional budget $2q-2$. This meets the two-value envelope on the $B_0$ branch at
```math
r_b=\frac{1+2q+\sqrt{1+4q}}4,\qquad
c_b=\frac{r_b^2-2}{r_b^2-1}=0.36176323134\ldots .
```
Indeed $`8/5<r_b<L_0`$, and every selected two-value price is strictly increasing in $r$ for $`r>q`$. For $`r>r_b`$ the binary witness is strictly cheaper.

## 2. The first quarter of every row

Use the normalized notation of Part I. This note also permits $c=0$.
Put $`\alpha=\sqrt2,\ q_0=(\alpha-1)/2,\ r=\sqrt{a_2}`$.

**Theorem.** For every $k\ge0$ and $0\le u\le1/4$,
```math
\widehat F_c(k+u)
=\max\bigl(\{C(k)\}\cup
\{n(n+l-1): n,l\in\mathbb Z_{\ge0},\ nr+l/r\le k+u\}\bigr). \tag{Q1}
```
At a strict gain over $C(k)$ every maximizing list of least mass
consists of copies of $r$ and $1/r$, up to order and zeros.

In particular $\widehat F_c(k+u)=C(k)$ for every $u\le q_0$.
A strict gain in the first quarter requires $k\ge21$, $`c<1/5`$ and
```math
k+u\ \ge\
\frac{\sqrt{1-c}+2\sqrt{C(k)+1}}{\sqrt{2-c}}
\ \ge\ \sqrt{k(k-1)+2}+\frac1{\sqrt2}. \tag{Q2}
```

**One integer test.** For $k\ge21$ let
```math
m=\left\lceil\alpha(k-1/2)\right\rceil,\qquad p=m+1 .
```
Take the least positive integer $l\equiv p\bmod 2$ with
```math
l\le p,\qquad \frac{pr}{2}-\frac{\delta l}{2r}\le k+u .
```
If no such integer exists, use just $C(k)$. Otherwise take the
larger of $C(k)$ and $(m^2-(l-1)^2)/4$. The test uses a single
rounding to the required parity when $`\delta>0`$. At $\delta=0$
the cost is independent of $l$.

### Replacing a list of small total error

For $d=1,2$ let $z=\sqrt{a_d}$ and assign a label $`b_i=f_c(zy_i)`$
and error $`e_i=zy_i-b_i`$ to each term of a finite list. Put
$E=\sum e_i$. If
```math
E\le1/4\quad(d=1),\qquad E\le.065\quad(d=2),
```
we can replace each term by $\lfloor b_i/d\rfloor$ copies of $z$
and $(b_i\bmod d)$ copies of $1/z$ with no increase in cost or
decrease in score. If some $`b_i>d`$ the score strictly increases.
If all $b_i\le d$ then equality of cost requires each term to be
its own replacement, allowing zeros.

Indeed the cost claim follows from
$`a_b\ge\lfloor b/d\rfloor a_d+(b\bmod d)`$ for $b\ge1$.
The score between two replacement groups is exactly
$`\lfloor b_i b_j/d\rfloor`$. If the original score exceeds this by
a positive integer $g$, then
```math
g\le dg-(d-1)\le b_i e_j+b_j e_i+e_i e_j
```
by $z^2\ge d$. The terms containing a label at most $d$, together
with the error product, sum to at most $`dE+E^2/4<1/2`$. Hence
```math
g\lt 2\bigl(b_i{\bf1}_{b_i\gt d} e_j+b_j{\bf1}_{b_j\gt d}e_i\bigr).
```
The total possible loss is zero or strictly below $`2E\sum_{b_i>d}b_i`$.
For $`b>d`$ the internal replacement score is $C(b)\ge b/2$ when
$d=1$ and $\lfloor(b-1)^2/4\rfloor\ge b/3$ when $d=2$.
This proves the claims.

### The diagonal and the copies of $r$

Suppose the optimum is $C(k)+J$, $J\ge1$. Choose a maximizing
list of least mass $T=k+v$, omitting zeros. As in Part I, the
diagonal and the zero score below one give
$T^2-2(C(k)+J)\ge T-1/4$, so $`0<v\le u`$.
Prescribing the positive edge scores as demands, the multiplier
rule in logarithmic coordinates gives nonnegative weights on
tight edges summing at each vertex to its coordinate.

Strip the $h$ exact ones. On the remaining list let
$K=k-h$, $W=T-h$, $`A=\sum f_c(y_i)`$, and let $B$ be its score.
If $A=K$ the replacement above at $d=1$ contradicts $J\ge1$,
so $A\le K-1$. Consequently
```math
D:=W^2-2B=(1+2v)W-v-v^2-2J-2h(K-A). \tag{Q3}
```
Let $S$ be the mass below one. Call the entries above one high.
The lows contribute $S^2$ to $D$, including their diagonals, and
all low weight is matched to highs. Sum the high endpoint values
$x$ with their incident weights, giving the sum of the high squares.
The portion matched to lows contributes at least $S$. The remaining
high endpoint mass is $X=W-2S$. Its average contribution per unit
is at least $r$: a tight high pair has product at least $a_2$, and
a high tight with a stripped one is at least $a_2$.
In particular for $a=\min(r,3/2)$,
```math
D\ge S^2+S+a(W-2S)\ge aW-(a-1/2)^2 .
```
This contradicts (Q3) if $r\ge3/2$, or if $v\le q_0$.

Let $b$ count the exact copies of $r$. We next charge $3/2$ per
unit of $X$, with two explicit deductions. Set $\eta=3/2-\sqrt2$.

* A tight edge with equal endpoints $r$ needs a deduction of at
  most $\eta$ per unit. The total deduction is at most $\eta br$.
  Edges of product at least $a_3$ need none.
* For a tight pair $`x<r<y`$ of product $a_2$, the mean endpoint
  value is at least $3/2-(x-1)/2$ by $x+2/x\ge4-x$.
  If at least two entries lie in $(1,r)$, their mutual ordered
  losses cover the whole deduction. Indeed every such pair scores
  one, so its loss is at least the sum of the endpoint excesses
  over one. The ordered losses total at least $2\sum(x-1)$,
  while the required deduction is at most $\sum x(x-1)$, summing
  over these entries. If there is only one such entry, the endpoint
  mass on unequal tight pairs of product $a_2$ is at most $`2r<3`$.
  Use the mean lower bound $\sqrt2$ for these pairs at a total
  deduction at most $3\eta$.

All losses between the copies of $r$ and other entries of the stripped
list are still available. Let $`E_2=\sum_{y_i\ne r}(ry_i-f_c(ry_i))`$
on this list. We have
```math
D\ge S^2+S+\tfrac32(W-2S)-\eta br-3\eta+2b E_2 .
```
Completing the square in $S$ and comparing with (Q3) yields
```math
\eta br\ge
(1/2-2v)W+1-3\eta+v+v^2+2h(K-A)+2bE_2 . \tag{Q4}
```
Thus $`b>0`$ and $`E_2<\eta r/2<.065`$. Also
$K-A\ge b(r-1)-v$, so $h\ge1$ would make the right side
greater than $\eta br$ by $`1-3\eta-2v>0`$ and $`2(r-1)>\eta r`$.
We have $h=0$.

Apply the replacement at $d=2$ to the list outside the $b$ exact
copies. The cross scores with those copies are unchanged. Maximality
and minimum mass now force all entries to be their own replacements.
This proves (Q1).

### From two values to one test

In a winning list let $n$ count the copies of $r$ and $l$ those of
$1/r$. Put $`B_*=n(n+l-1)\ge C(k)+1`$. By AM-GM,
```math
T=\frac{1+(r^2-1)n+B_*/n}{r}
\ge\frac{\sqrt{1-c}+2\sqrt{B_*}}{\sqrt{2-c}} .
```
The last expression increases with $c$ on $`[0,1/5]`$ since
$`2\sqrt{(1-c)B_*}>1`$. This proves (Q2). The rightmost bound
minus $k$ decreases for $k\ge1$ and exceeds $1/4$ at $k=20$.
Thus $k\ge21$.

Now $`S^2\le T^2-2B_*<1.5k`$ gives $`S<T/3`$, so
$`l/n=r^2 S/(T-S)<2`$. Writing $p'=2n+l$, we obtain
```math
T-p'/\sqrt2=(r-\sqrt2)(n-l/(\sqrt2 r))\ge0.
```
As $`4B_*=(p'-1)^2-(l-1)^2`$,
```math
\sqrt2(k-1/2)\lt p'-1\le\sqrt2(k+1/4)-1
\lt \sqrt2(k-1/2)+1 .
```
This forces $p'=p$. Replacing one $r$ by two reciprocals if
$l=0$ preserves the score and cannot increase cost. Among positive
$l$ of the required parity the score decreases with $l$. This
proves the stated test.

## 3. A first-gain comparison for every row from 30 on

Use the normalized notation of Part I. Write $r=\sqrt{a_2(c)}$,
where $a_j(c)=1+(j-1)/(1-c)$. All finite decimals are exact.

Set
```math
U_*(c)=\min\{2\sqrt2-2,\ 4r+1/r-6,\ 11r+1/r-16,\ 23r+1/r-33\}.
```
The first entry comes from one $\sqrt2$ and two reciprocals, scoring
two at $k=2$. The other entries use $n=4,11,23$ copies of $r$ and
one $1/r$, scoring $n^2=C(k)+1$ at $k=6,16,33$ respectively.

**Theorem.** For every integer $k\ge30$ and $`0\le u\le U_*(c)`$:
* If $c\ge.02$, then $\widehat F_c(k+u)=C(k)$.
* If $`0<c\le.02`$, every maximizing vector of least mass at a strict
  gain over $C(k)$ uses only $r$ and $1/r$, ignoring zeros.

In particular the infimum of the fractional cost of beating a
triangular score cannot be lowered by any further type of vector
in any row $k\ge30$.

### A reference bound and a weighted diagonal

The following estimates suffice:
```math
\begin{array}{ll}
U_*(c)\le\min(.345,\ .25+6.4c),&0\lt c\le.02,\\
U_*(c)\le\min(.829,\ .26+4c),&c\ge.02 .
\end{array} \tag{1}
```
For either affine bound it is enough to check the endpoints of the
indicated intervals, since $r$ is convex and $nr+1/r$ is convex
and increasing in $r$. Use $n=23,11$ on $`[0,.008],[.008,.02]`$
for the first line, and $n=11,4$ on $`[.02,.05],[.05,.15]`$ for the
second. For $c\ge.15$ use the binary bound. The constant $.345$
already follows from $n=11$ at $.02$.

Suppose the optimum is $C(k)+J$, $J\ge1$. Choose a maximizing
list of least mass $T=k+v$ without zeros. Then $`0<v\le u`$ by the
elementary diagonal estimate $T^2-2(C(k)+J)\ge T-1/4$.
Take the tight-edge weights as in the first-quarter proof.
Strip the $n$ ones and write $m=k-n$, $W=T-n=m+v$, $B$ for the
score of the remainder and $A$ for its sum of labels $f_c(y)$.
By Part I, $A\le m-1$: if $A=m$, the tail error is $v$, whereas
$`U_*(c)<\tau_1(c)`$. Indeed $`\tau_1(0)>.81`$ and
$`\tau_1(.02)>.84`$, and the price is increasing. Thus
```math
D:=W^2-2B=(1+2v)W-v-v^2-2J-2n(m-A). \tag{2}
```
Also $`n<T/2`$, by comparing the losses incident to ones:
```math
T-1/4+2n(1+v)\le T^2-2(C(k)+J)\le T+2vT-v-v^2-2 .
```
Hence $m\ge15$.

Let $Q,S$ be the remaining masses above and below one, respectively.
Write $h$ for the number of highs (entries $`x>1`$) and
$sS=\sum_{\rm low} y^2$, setting $s=0$ for $S=0$.
All low weight is matched to highs. The remaining high endpoint
weight is $X=Q-S=W-2S$.
Summing $1/x$ at high endpoints gives
```math
h\le(3/4)X+sS ,
```
since on tight high pairs $1/x+1/x'\le1+1/(xx')\le3/2$,
and a high endpoint tight with a one is at least 2.
A high matched to a low $y$ has $1/x\le y$.

Choose $`0<t\le \min(c,.114)`$ and put
```math
\phi_t(x)=(1-t)x+t/x,\quad \rho_t(p)=(1-t)p+t-f_c(p)\ (p\ge1),
\quad \beta=7t/16 .
```
On expanding the high-pair contribution to $D$, the weighted
endpoint sum of $\phi_t$ is the diagonal term
$(1-t)\sum_{\rm high}x^2+th$. The remaining terms are
$t(Q^2-h^2)$ and the sum of $\rho_t(xx')\ge0$ over ordered pairs
of distinct highs. Each mixed-pair loss is at least
$t(xy-1)_+\ge ty(xy-1)$. Hence the mixed losses, counted twice,
together with $t(Q^2-h^2)$ contribute at least
```math
t(Q^2-h^2)+2tXS[s-3/4]_+\ge \beta XW .
```
For the last step use $`1-3s/4+[s-3/4]_+\ge7/16`$.
A high endpoint matched to a low gives $\phi_t(x)\ge1$.
Thus if the remaining high endpoint sum on $X$ is at least $aX$,
we have
```math
D\ge S^2+S+(a+\beta W)(W-2S)
\ge F(W),\quad F(w)=(a+\beta w)w-(a-1/2+\beta w)^2. \tag{3}
```
The ordered residual losses $\rho_t$ have not yet been used.

### Exclusion for $c\ge.02$

Take $\lambda=\min(ck,3.4)$ and $t=\lambda/k$. The average
of $\phi_t$ on a tight high pair is at least
```math
a=2/\sqrt{a_2(t)},\qquad 1.414-.45t\le a\le1.415 ,
```
by convexity and monotonicity of $\phi_t$ and $xx'\ge a_2(t)$.
A high endpoint tight with a one also satisfies this bound.
The rational lower estimate follows by squaring on $0\le t\le.114$.

Put $K=\min(k,31)$, and take $U=.26+4\lambda/K$ when $`ck<3.4`$,
$U=.829$ otherwise. This upper bound for $u$ also allows us to
absorb the contribution of the stripped ones.
Since $w^2-F(w)$ increases on $m\le w\le m+U$ and $F$ increases
on $w\ge m$, (2) requires
```math
F(m)\le(1+2U)m+U^2-2-2n . \tag{4}
```
On $m\le w\le k$, we have
$F'(w)\le a+2\beta k\le1.415+7\lambda/8$.
This is below $3+2U$, by substitution of $K\le31$ and
$\lambda\le3.4$. Thus (4) implies
```math
0\ge F(k)-(1+2U)k-U^2+2
\ge (.414+7\lambda/16-2U)k-.45\lambda
      +2-U^2-(.915+7\lambda/16)^2. \tag{5}
```
The lower bound is positive. In the capped case $\lambda=3.4$,
$U=.829$ it already exceeds 1 at $k=30$ and increases with $k$.
In the uncapped case we may replace $k$ by $K$:
either $k=30$ or $K=31$ and
$.414+7\lambda/16-2U\ge.00525$ since $\lambda\ge.62$.
The resulting expression is concave in $\lambda$ on
$`[.02 K,3.4]`$. At the two endpoints it exceeds $.12$ and $8$,
respectively, for both $K=30,31$. This contradicts (5).

### Two values for $`0<c\le.02`$

Set $t=\min(c,.6/k)$, $`a_*=a_2(t)`$, $`a=1+1/a_*=1.5-t/(4-2t)`$.
Then $`r<1.43`$ and
```math
a+\beta k\ge1+2u . \tag{6}
```
Indeed when $t=c$, $`7k/16-1/(4-2t)>12.8`$ by $k\ge30$,
so (1) applies. If $tk=.6$ the left side exceeds $1.75$.

Let $b$ count the exact copies of $r$. We charge $a$ on the
endpoint mass $X$ in (3), as follows.

* A high endpoint tight with a one contributes at least $a$, as
  does the average on a high pair of product at least $a_3(c)$
  by $`\phi_t(\sqrt{a_3(t)})=3/\sqrt{a_3(t)}>1.5`$.
  Equal pairs of product $a_2(c)$ cost a deduction at most
  $`a-2/\sqrt{a_*}=(1-1/\sqrt{a_*})^2<.09`$ per unit, at most
  $.09br$ in total.
* On an unequal tight pair $`x<r<y`$ of product $a_2(c)$,
  use $`y\ge a_*/x>1`$. Its average is at least
  $`1/x+x/a_*`$, a deduction at most $`(x-1)(1-1/a_*)`$.
  If at least two entries lie in $(1,r)$, their mutual ordered
  losses $\rho_t$ total at least $2(1-t)\sum(x-1)$ over these
  entries. This covers the deduction since its total is at most
  $`2(1-1/a_*)\sum x(x-1)`$ and $`(1-1/a_*)r<1-t`$.
  For only one such entry, the mass on unequal tight pairs is
  at most $2r$ and the deduction is at most $`.09\cdot2r<.26`$.

On the stripped list put
```math
E_0=\sum_{\substack{y\gt 1\\y\ne r}}\rho_t(ry)
    +(1-t)\sum_{y\lt 1}\bigl(ry-f_c(ry)\bigr).
```
The first sum is available from the unused ordered high losses
against the $b$ copies of $r$. The second is also available in
addition to the mixed estimate above, because $`ry-f_c(ry)\ge(ry-1)_+`$ for $`y<1`$. Thus
```math
D\ge F(W)-.26-.09br+2b E_0 .
```
We have $`tW\le tT<.607`$ and $`(a-1/2+\beta W)^2<1.605`$.
Comparing with (2) and using (6) and $k-W\le n$ yields
```math
.09br\gt .13+n[2(m-A)-.266]+2bE_0 . \tag{7}
```
In particular $`b>0`$ and $`E_0<.065`$. Since
$m-A\ge b(r-1)-v$, a single stripped one is impossible:
the right side of (7) would exceed
$`.13+b(r-1)-.345>.09br`$ since $b\ge1$. Likewise any $`1<x<r`$ would give
$`\rho_t(rx)=(1-t)(rx-1)>.4`$. Thus $n=0$ and all highs are
at least $r$.

For every remaining entry outside the $b$ copies of $r$ set
```math
b_y=f_c(ry),\qquad u_y=\begin{cases}
ry,&y\lt 1,\\ 2y/r,&y\ge r,
\end{cases}
\qquad E'=\sum_y(u_y-b_y),\quad \Delta=Q-rh .
```
The errors are nonnegative by the thresholds. On a high,
$`\rho_t(ry)\ge u_y-b_y-t(y/r-1)`$ since $(1-t)r^2\ge2-t$.
Using $D\ge S^2+rQ+r\Delta$ and (2) gives
```math
r\Delta\le (1.69-r)T-2+r^2/4\lt .276 T.
```
It follows that
```math
E'\le E_0/(1-t)+t\Delta/r
    \lt .065/.98+.276\cdot.607/2\lt 1/6.
```

Now $`f_c(yy')\le\lfloor u_yu_{y'}/2\rfloor`$:
if either entry is low this follows from $`u_yu_{y'}/2\ge yy'`$,
otherwise from $(1-c)yy'+c\le2yy'/r^2$.
Apply the first-quarter replacement at $d=2$ with $u_y$ in
place of $ry$ in the error comparison. Its proof still works
because $`2E'+E'^2/4<1/2`$ and $`2E'<1/3`$.
The actual cost comparison uses the same labels $f_c(ry)$
and hence holds unchanged. Interactions with the $b$ copies
are preserved. Maximality and minimum cost prove the assertion.

## 4. Proof of the global theorem

Call the proposed answer $`U^\circ=\min(2\sqrt2-2,u_*)`$. Both options are attained whenever finite, and one of them is always available. Every reference price below one in the following bounds is a candidate for $U^\circ$. Any reference price at least one is already above the binary price. It remains to exclude an earlier gain or a different optimizer at equality.

For $0\le k\le16$ use Section C of the finite appendix. Its bound $V$ is at least $U^\circ$. Its only possible gains up to $V$ are the binary row and four specified two-value rows, at the exact minimum with equality cases as stated there. For $17\le k\le29$ use Section D of the same appendix. Here $U^\circ\le M(c)$ for $c\le1/5$ and $U^\circ\le2\sqrt2-2$ for larger shifts. All least-mass maximizers giving a gain at any such budget have the two values in the first range, and no gain is possible in the second. For $k\ge30$ use Section 3, since $`U^\circ\le U_*`$. Thus every possible gain up to $U^\circ$ has been accounted for in Section 1 or in the binary case.

Section 1 shows that every selected row has gain one. An attaining list cannot use less than the minimum mass at its score, since this would give a smaller fractional price. Therefore the uniqueness statements for least-mass realizations apply to every attaining list. The only ties are the reported ties of distinct rows. This proves the theorem.
