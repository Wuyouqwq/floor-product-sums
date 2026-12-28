# XIII A. An upper bound for every omitted score in a middle row

Use the normalized notation of [Part I](01-stable.md),
allowing $c=0$. Put $\Lambda=6-2\sqrt2$. Assume
```math
k\ge9,\quad T=k+u,\quad 0\le u\lt 1,\quad
0\le c\le1/8,\quad ck\le\Lambda .
```
The stable theorem of Part IV covers $ck\ge\Lambda$.
Write $r=\sqrt{a_2(c)}$, $q=1/r$, $a=1+q^2$ and
```math
\beta=c/2,\quad a_*=a-\beta,\quad A=a_*-1/2,\qquad
G(w)=(a_*+\beta w)w-(A+\beta w)^2.
```
Let $L$ denote the larger of the stable score $C(k)+P_c(u)$
and the best score $n(n+l-1)$ for $nr+l/r\le T$ with nonnegative
integer $n,l$.

**Theorem.** The exact maximum satisfies
```math
\boxed{\qquad
L\le \widehat F_c(T)\le
\max\left\{L,\left\lfloor
\frac{T^2-G(T)+3/10}{2}\right\rfloor\right\}.
\qquad} \tag{1}
```
If the maximum exceeds both the stable score and the displayed
integer bound, every maximizing list of least mass consists
of copies of $r,1/r$, up to order and zeros. In particular *any*
attained lower bound at least the displayed floor proves exactness
for the maximum over that candidate and $L$. This condition can
hold far above the first quarter. At bounded $ck$ the floor minus
$C(k)$ is $(u-1/4-ck/4)k+O(1)$.

The ordinary and extra levels of $d=2$ in Part II already suffice
for the two-value part of $L$. Indeed put $p=\lfloor 2T/r\rfloor$. If $2n+l\le p$ the
score is at most $\lfloor(p-1)^2/4\rfloor$, attained by zero or
one reciprocal. At a strict gain the low mass satisfies
$`(l/r)^2\le T^2-2C(k)<3T`$. Hence $`cl<2-c`$ by $`cT<3.3`$ and
$c\le1/8$. The cost gives $2n+l\le2T/r+cl/(2-c)$, so only $p+1$
remains. Use the least positive affordable $l$ of that parity,
since the score is $((2n+l-1)^2-(l-1)^2)/4$.

## 1. A replacement with the shifted rounding errors

For a list of mass at most $T$ label each term $y_i$ by
$`b_i=f_c(ry_i)`$ and write
```math
e_i=(1-c)ry_i+c\,\mathbf1_{\{b_i\gt 0\}}-b_i\ge0 .
```
If $`E_0=\sum e_i<3/40`$, replace each term by
$\lfloor b_i/2\rfloor$ copies of $r$ and $(b_i\bmod 2)$ copies
of $1/r$. This does not increase cost or decrease score. If any
label exceeds two, the score strictly increases.

Indeed for $b\ge1$, $`a_b\ge\lfloor b/2\rfloor a_2+(b\bmod2)`$.
The internal replacement score is $I_b=\lfloor(b-1)^2/4\rfloor$
and two groups have cross score $`\lfloor b_i b_j/2\rfloor`$.
Put $`p_i=(b_i-2)_+`$ and $`B_i=b_i\mathbf1_{\{b_i>2\}}`$.
The possible loss $`g_{ij}=[f_c(y_i y_j)-\lfloor b_i b_j/2\rfloor]_+`$
obeys
```math
g_{ij}\le\tfrac43(B_i e_j+B_j e_i)+\tfrac{5c}9 p_i p_j . \tag{2}
```
To see this, suppose first that both labels are positive. Then
```math
(2-c)\left((1-c)y_i y_j+c-\tfrac12 b_i b_j\right)
= (b_i-c)e_j+(b_j-c)e_i+e_i e_j+
                  \tfrac c2(b_i-2)(b_j-2).
```
For $g_{ij}\ge1$ the left side is at least $(2-c)g_{ij}/2$.
Two labels 1 give no loss since $`ry_i,ry_j\le1+E_0/(1-c)<r`$.
If either label is at most two, the last term is now nonpositive,
and the terms involving a small label together with $`e_i e_j`$
sum to at most $`2E_0+E_0^2/4`$. Subtract this from
$(2-c)/2$ to leave more than $3/4$. If both labels exceed two,
subtract only $E_0^2/4$, leaving more than $9/10$. This gives (2).
When $b_i=0$, use
$`f_c(y_i y_j)\le y_i y_j\le e_i(b_j+e_j)/((1-c)(2-c))`$.
The same conclusion follows since $`(1-c)(2-c)>1.6`$.

Write $`I=\sum I_{b_i}`$, $`B_*=\sum B_i\le rT`$. For $`b>2`$,
$I_b\ge b/3$ and $I_b\ge b(b-2)/4$. By Cauchy's inequality
and $(b-2)/b^2\le1/8$,
```math
\left(\sum p_i\right)^2
\le B_*\sum_{b_i\gt 2}p_i^2/b_i\le B_* I/2.
```
Thus the total loss is at most $`(4E_0+5cB_*/36)I<I`$ for $`I>0`$,
since $`cB_*\le crT<5`$. This proves the claim.

## 2. The weighted diagonal

Suppose that the optimum $B$ exceeds the stable score. Choose
a maximizing list of least mass $V=k+v\le T$ and remove zeros.
The elementary bound $V^2-2B\ge V-1/4$ gives $`v>0`$.
Write $`E=V-\sum_i f_c(y_i)`$. By Part I, $E\ge1+v$ because
$E=v$ would give a stable tail. Strip $n$ exact ones, and put
$W=V-n$, $D=W^2-2B'$ with $B'$ the remaining score. Then
```math
V^2-2B=D+n(1+2E).
```
Let $Q,S$ be the masses above and below one on the stripped list,
$h$ the number of highs $`x>1`$, $`sS=\sum_{y<1} y^2`$ with $s=0$
if $S=0$, and $X=Q-S=W-2S$. Write $b$ for the number of exact
copies of $r$, and apply the notation $E_0$ of Section 1 to the
stripped list.

We will prove, with $\eta=(1-q)^2$,
```math
D\ge G(W)-3/10-\eta br+q^2\mathbf1_{\{n=1\}}+2bE_* . \tag{3}
```
Here $`E_*=E_0`$ unless some high lies strictly below $r$, in which
case we use $`E_*=E_0/2>3/40`$. Indeed the shifted error of such a
high is at least $`(1-c)(r-1)>3/10`$.

Use the nonnegative multipliers $\lambda_e$ on tight edges as in
[Part IV](04-last.md), keeping weights at the stripped
ones. The incident weights sum to the coordinate at every vertex.
All low weight goes to highs. Thus $X$ is the remaining high endpoint
mass, counting both endpoints of a high pair. For $x\ge1$ put
```math
\phi(x)=(1-c)x+c/x,\qquad \rho(x)=(1-c)x+c-f_c(x).
```
The contribution to $D$ from the highs is the sum of $\phi$ on
the weighted high endpoints, plus $c(Q^2-h^2)$ and the sum of
$\rho(xx')$ over ordered distinct high pairs.

A high endpoint matched to a low contributes at least 1. Charge
$a$ per unit on $X$. The average on a high pair of product at least
$a_3$ exceeds $a$ by convexity and monotonicity of $\phi$ and
$`\phi(\sqrt{a_3})=3/\sqrt{a_3}>3/2`$. A high tight with a one contributes
at least $\phi(a_2)=a+q^2$. If $n=1$ this accounts for one unit
of endpoint weight. An equal tight pair $r,r$ requires deduction
$a-2/r=\eta$ per unit, at most $\eta br$ in total.

On a tight unequal pair $`1<x<r<x'`$ of product $r^2$, the average is
$1/x+x/r^2$, with shortfall $(x-1)(1/x-1/r^2)$. Let $M$ count all
highs in $(1,r)$. If $M\le1$ the endpoint mass on these pairs is
at most $2r$, costing at most $`2r\eta<3/10`$. If $M\ge2$, reserve
the fraction
```math
\zeta=\frac{1}{(1-c)(2-c)(M-1)}
```
of the ordered losses $\rho(xx'')$ between the $M$ entries. They
each score one against one another, so the reserved amount is at
least $2(1-q^2)\sum(x-1)$ over those entries. The shortfalls total
at most $2\sum(x-1)(1-x/r^2)$ and are covered. Use $\zeta=0$ when
$M\le1$.

We reserve all ordered high-pair residual losses against copies of $r$ if $M=0$, and
half of them otherwise. For mixed pairs against $r$ reserve
$`(1-c)(ry-f_c(ry))=e_y`$ per ordered pair. These reservations are
disjoint and cover $`2bE_*`$. It remains to show that
$c(Q^2-h^2)$ and the unreserved ordered losses contribute at least
```math
\tfrac c2 X(W-1). \tag{4}
```
Together with the block $S^2$ below one, this gives (3) by
$`S^2+S+(a_*+\beta W)(W-2S)\ge G(W)`$.

## 3. The unreserved losses

Split $X$ into fractions $\alpha$ on tight unequal pairs of product
$r^2$, $\epsilon$ on equal pairs $r,r$, and the remainder on other
edges. Let $z$ be the weighted average reciprocal on $X$. For $X=0$
take all three parameters zero. With $g=q^2(1-q^2)/4$ we have
```math
h\le zX+sS,\qquad
z^2\le\tfrac12+g\alpha(\alpha+2\epsilon). \tag{5}
```
A high matched to a low $y$ has reciprocal at most $y$. On each
high pair of product $w$ the average reciprocal is at most
$(1+1/w)/2$, so
```math
z\le \alpha(1+q^2)/2+\epsilon q+(1-\alpha-\epsilon)/(2-q^2).
```
Square this bound and subtract $g\alpha(\alpha+2\epsilon)$. By
convexity in $\epsilon$ take $\epsilon=0,1-\alpha$. In the latter
case the expression is convex in $\alpha$ and both endpoints are
at most $1/2$. In the former, completing the square in $\alpha$
bounds it by $1/(4-5q^2+2q^4)\le1/2$.

**Mixed pairs.** For each low $y$ and each edge contributing to $X$,
write $z_e$ for the average reciprocal of its high endpoints.
The average of the remaining mixed losses divided by the respective high
coordinate is at least
```math
c y(z_e y-1/2).
```
In fact each high $x$ allows $cy(xy-1)_+$ before division, even
after the reservation at $x=r$, since $f_c(ry)\le1$. Thus the
average after division is at least $`cy(y-z_e)_+`$, sufficient if
$z_e\le1/\sqrt2$. Only unequal pairs $`x<r<x'`$ of product $r^2$
remain. If $`xy<1`$ the average is at least $y/2$. Otherwise both
mixed scores are one and the average is $y-z_e$. Use
$z_e\le(y+q)/2$, $y-z_e\ge(y-q)/2$ and
$z_e y-1/2\le(y-q)(y+2q)/2$. This proves the claimed bound.
Summing with the weights and using (5) gives at least
```math
c(Q^2-h^2)+2c XS(zs-1/2)
\ge c\big((1-z^2)X^2+XS\big). \tag{6}
```

**High pairs.** As in Part IV, take two vertex-disjoint tight high
edges of product $r^2$, at least one unequal. The product $w$ of
the two smaller endpoints satisfies $`1<w<r^2`$. The larger endpoints
have product $`r^4/w<a_5`$, so with $R=r^4/a_4$,
```math
\frac{\rho(w)}w+\frac{\rho(r^4/w)}{r^4/w}
\ge (1-c)(1-1/w+[1-w/R]_+)\ge4cg .
```
Use concavity up to $R$ and monotonicity afterwards. If one edge
is equal, half of the first term alone suffices, since
$`(1-c)(1-1/r)/2>4cg`$. For two unequal edges at least the fraction
$1-\zeta$ remains.

Expand the ordered high losses by splitting each coordinate into
its incident weights, using the normalized losses $\rho(w)/w$.
Each ordered pair of disjoint edges just considered contributes
at least $cg$ times the product of their doubled weights, with
factor $1-\zeta$ for two unequal edges. An unequal edge $x,x'$
meets only unequal edges among the edges of product $r^2$, of
total doubled weight at most $2(x+x')\le d_0=2(1+r^2)$. Hence the
remaining ordered losses contribute at least
```math
cg\alpha X\big(2\epsilon X+(1-\zeta)(\alpha X-d_0)_+\big)
\ \ge\ cg\alpha X\big((\alpha+2\epsilon)X-8\big).
```
Here $`d_0+\zeta(\alpha X-d_0)_+\le8`$ follows from
$\alpha X\le2rM$. For $c\le1/10$ use
$`d_0+2r/((1-c)(2-c))<8`$. Otherwise $`X\le T<33`$,
$d_0\le44/7$, $`r<1.464`$ and $\zeta\le.61/(M-1)$ for $M\ge2$.
For $2\le M\le16$ use $`(2rM-d_0)/(M-1)<2.73`$ and for $M\ge17$
use $`(33-d_0)/(M-1)<1.69`$.
Adding to (6), use (5) and $g\le1/16$ to prove (4).

## 4. The exact ones

Suppose now $`2B>T^2-G(T)+3/10`$. Since $w^2-G(w)$ is increasing
on $`[k,T]`$, we have $`V^2-2B<G(V)-3/10`$.

If $n\ge1$, let $d=1+11(1+v)/6$. In (3) use
$`\eta br=(1-q)b(r-1)\le(1-q)E<E/3`$. For $n\ge2$ this is at most
$nE/6$, and for $n=1$ we retain the extra $`q^2>1/3`$.
Using $E\ge1+v$ in either case yields
```math
V^2-2B\ge G(W)+d(V-W)-3/10.
```
Minimize the right side for $0\le W\le V$. Since $G$ is convex
and $`G'(0)<d`$, only the endpoint $V$ or $G'(W)=d$ is possible.
The endpoint has already been excluded. At a critical point
$`W>10`$ since $G'(W)\le1.5+W/8$. Put $`p=\beta W<1.65`$.
The derivative equality gives
```math
\begin{aligned}
G(W)-3/10-\big((1+2v)W-v-v^2-2\big)
&=\tfrac12(a_*-1+11/6-13v/6)W\\
&\quad+v+v^2+1.7-A(A+p)\gt 0 .
\end{aligned}
```
Indeed $`a_*>1.4`$, so the first coefficient is positive, and
exceeds $.46$ if $v\le.6$. The second line is greater than
$v+v^2-.95$. Since $`d>1+2v`$, we obtain
$`V^2-2B>(1+2v)V-v-v^2-2`$, contradicting $B\ge C(k)+1$.

Therefore $n=0$. Now (3) gives $`b>0`$ and $`E_*<\eta r/2<3/40`$,
so $`E_*=E_0`$. Section 1 forces all labels to be at most two.
Equality of mass in the replacement forces each entry to equal
$r$ or $1/r$. This proves (1).
