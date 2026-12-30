# The least error with a fixed number of families

What can be done with a formula of prescribed size? In the
[family problem](../additive.md), let $\Delta_{j,K}(c)$ be the
smallest integer $a$ such that $R_j(c,a)\le K$. Thus we can choose
$K$ families once for the given shift. A family has fixed entries
and $j$ values of freely varying multiplicity. We then maximize
over these families under **any** sum bound and measure the
worst loss in score. Here $K\ge1$ and $j=1,2$.

**Theorem.** Both limits
```math
D_{j,K}=\lim_{c\downarrow0}c\,\Delta_{j,K}(c)
```
exist. The following rules give them for every $K$.

## 1. Two free multiplicities

The first five constants are strictly positive.

| $K$ | $D_{2,K}$ | Leading value |
|---:|:---|---:|
| 1 | $A_2$ | 0.62867966 |
| 2 | $A_3$ | 0.30144284 |
| 3 | $A_5$ | 0.09118627 |
| 4 | $A_6$ | 0.04539054 |
| 5 | $A_7$ | 0.01167966 |
| 6 or more | 0 | 0 |

The first $K$ of the rows $1,2,3,5,6,7$ attain the limit for
$K\le6$. The sixth row removes the last loss of order $1/c$.
In fact for sufficiently small positive shifts the **unscaled**
loss is 3 for $6\le K\le8$, 2 for $9\le K\le14$, 1 for
$15\le K\le35$ and 0 thereafter, by the [sharp counts](../additive.md).

Use the following constants throughout, with $d\in\mathcal D=\{2,3,5,6,7\}$.
```math
\begin{aligned}
b_d&=(\sqrt d-1)/2,\qquad \alpha_d=(1-1/d)/2,\qquad
L_d(\lambda)=b_d+\alpha_d\lambda,\\
G_2(\lambda)&=L_2(\lambda)+1/\sqrt2,\qquad
E(\lambda)=\min(1,G_2(\lambda)),\\
A_d&=\max_{\lambda\ge0}\lambda(E(\lambda)-L_d(\lambda))
    =z_d^2/(2d).
\end{aligned}
```
The $z_d$ and the maximizing arguments are given in the
[exact family count](../plusone/family-count.md).
The saving $A_d$ measures the largest possible advantage of
row $d$ when its competing rows are at their least favorable phases.

## 2. One free multiplicity

Here every $D_{1,K}$ is strictly positive. For a desired leading
loss $x\gt0$ we give the minimum $N(x)$ of the integers $K$
such that $D_{1,K}\le x$. Equivalently $D_{1,K}$ is the smallest
$x$ for which the following count fits within $K$.

1. For each $d$ take $m_d=\lceil A_d/x\rceil-1$.
   Start at $1+\sum_{d\in\mathcal D}d\,m_d$ families.
2. Put $w=A_2-m_2x$. For $d=6,7$ check
   $(m_d+1)x\ge A_d(w)$, where
```math
 A_d(w)=\max_{\lambda\ge0}\min\big\{
  \lambda(1-L_d(\lambda)),\
  \lambda(G_2(\lambda)-L_d(\lambda))+w\big\}.                 \tag{1}
```
3. If either check fails, add **two** families in total.

For instance $N(0.3)=8$, $N(0.1)=22$. At $x=0.04548$ the
first step gives 55 and both checks pass. At $x=0.04543$
the first step still gives 55 but row 6 fails. The optimum
is 57. The most economical response to this failure in row 6
is to improve row **2**, once in each parity.

The test in (1) is finite. Write $s=3/2-\sqrt2$. Evaluate the
minimum at zero, the positive vertices of the two quadratics,
and the nonnegative crossings $2(s\pm\sqrt{s^2-w})$ when real.
The function is continuous and nondecreasing for $w\ge0$.
We have $A_d(0)=A_d$. For rows $2,3,5$ the same definition gives
$A_d(w)=A_d$ for all $w\ge0$ since the first quadratic has its
vertex to the right of $4s$. For rows 6 and 7 a maximizer
always belongs to $(0.20,0.35)$. Indeed both quadratics increase
up to $0.20$ and to the right of $4s$ only the decreasing first
one can be smaller. For $w\ge s^2$ the first quadratic alone
determines the answer.

An equivalent form, useful at equality, is that there must exist
nonnegative integers $m_d$ satisfying
```math
\boxed{\begin{gathered}
 1+\sum d\,m_d\le K,\qquad w=(A_2-m_2x)_+,\\
 (m_d+1)x\ge A_d(w)\qquad(d\in\mathcal D).
\end{gathered}}                                                \tag{2}
```
Indeed Step 1 gives the least individual counts possible.
If adjustment is necessary, increasing $m_2$ once sets $w=0$,
and every increase costs at least two families. This also shows
that the minimum in $x$ exists, by continuity for each vector
in a finite set. In particular
```math
K D_{1,K}\longrightarrow \sum d A_d=2.97172005331\ldots
\qquad(K\to\infty).
```
The [eleven-point rule](family-staircase.md) gives the coefficient
directly and the [distribution theorem](family-statistics.md) gives
the sharp bounded correction to its reciprocal.
The leading term agrees with the [growing number of families](additive-families.md)
computed by taking a joint limit.

For either $j$ these results give the **eventual integer count**
$R_j(c,a)$ whenever $ca\to x\gt0$ and $x$ differs from every
$D_{j,K}$. It is the first $K$ with $D_{j,K}\lt x$.
At a jump the theorem specifies the leading error. Lower order terms
can matter if one asks for the integer count there.

## 3. The scale on which a row can win

Use normalized coordinates $y_i=x_i/\sqrt{1-c}$, sum bound
$T=t/\sqrt{1-c}$ and pair score $f(v)=\lfloor(1-c)v+c\rfloor$ at
product $v$. Write $C(n)=n(n-1)/2$ and
```math
 Q_d=\sqrt{(d-c)/(1-c)},\qquad X_d=dT/Q_d,\qquad
 I_T(B)=\frac{T^2-2B}{2T}-\frac12 .
```
A score loss of $a$ increases $I_T$ by $a/T$. By the
[six-pair formula](../six-pairs.md), maximizing over the following
six rows loses at most three points, negligible on multiplication by $c$.
Row 1 uses ones. Row $d\in\mathcal D$ uses $n$ copies of $Q_d$
and $\nu$ copies of $1/Q_d$. Its index is $p=dn+\nu$. Write
$r=p\bmod d$, $h_d(v)=v(v-d)/(2d)$ and
$H_d(p)=p(p-d)/(2d)-h_d(r)$. The score and cost are
```math
 B=H_d(p)+h_d(r)-h_d(\nu),\qquad
 T_d(p,\nu)=\frac{Q_d}{d}\left(p-\frac{c(d-1)\nu}{d-c}\right). \tag{3}
```
At a fixed $p$, increasing $\nu$ by $d$ saves sum and loses
$\nu$ points. In particular $H_d(\lfloor X_d\rfloor)$ is affordable.

Consider any sequence of sum bounds as $c\downarrow0$.
With $k=\lfloor T\rfloor$ the constant list scores $C(k)$.
The loss is at most $k$ by [sampling](../stability/stability-window.md)
and at most two when $ck$ tends to infinity by the
[stability theorem](../stability/stability-window.md).
It therefore suffices to treat $cT\to\lambda\in(0,\infty)$.

A pair beating $C(k)$ must have $\nu=O(\sqrt T)$, since its
$\binom{\nu}{2}$ small-small products each lose $1/Q_d^2$
and $T^2-2C(k)=O(T)$. Thus $p\le X_d+O(\sqrt c)$.
Pass to a subsequence with $c h_d(\nu)\to\tau\ge0$.
Expansion of (3) gives
```math
\begin{aligned}
 I_T(H_d(\lfloor X_d\rfloor))&=
 L_d(\lambda)+\{X_d\}/\sqrt d+o(1),\\
 I_T(B)&\ge L_d(\lambda)+\tau/\lambda+o(1).
\end{aligned}                                                  \tag{4}
```
The first line also holds for row 1 with $L_1=0$.
For row $d$ the second line is an equality up to $o(1)$
when $p=X_d+o(1)$.

With two free multiplicities the first $K$ rows are affordable
as families. When a missing row wins, comparison with rows 1 and 2
gives a scaled loss at most $\lambda(E-L_d)\le A_d$ for $K\ge2$.
With only row 1 it is at most $\lambda(1-L_2)\le A_2$ because
$L_2$ is the least of the five lines. This proves the first
upper bounds.

## 4. A fixed selection of tails

Suppose (2) holds. Use one family of ones. For each $d$ and
**each residue** $r\bmod d$, choose $m_d$ fixed tails consisting
of $\nu_i$ copies of $1/Q_d$, with free main value $Q_d$.
Choose their lengths in this residue, in increasing order, so that
```math
 c h_d(\nu_i)\longrightarrow
 y_i=\max(0,A_d(w)-(m_d+1-i)x),\qquad 1\le i\le m_d.         \tag{5}
```
For a positive limit, round $\sqrt{2d y_i/c}$ to this residue.
For zero use $r$ and omit duplicates. Successive gaps from zero
are at most $x$. In row 2 the first limit, when present, is $w$.

At a winning index $p$ with tail length $\nu$, choose the first
$\nu_i\ge\nu$ in the residue of $p$. The main count remains
nonnegative because $p$ is of order $1/c$ and these tails are
$O(1/\sqrt c)$. By (3) the cost does not increase and the scaled
loss is at most $x+o(1)$.

If there is no such tail, then $\tau\ge A_d(w)-x$, also true
when $m_d=0$. Fall back on ones or the first row 2 tail at
index $\lfloor X_2\rfloor$. By (4) the limiting upper bound
on the scaled loss is
```math
 \min\{\lambda(1-L_d),\lambda(G_2-L_d)+w\}-\tau\le x .
```
If $m_2=0$ then $x\ge A_2$, and ones alone suffice.
This proves the upper bounds for every sequence of sum bounds.

The [lower bounds for arbitrary families](fixed-size-lower.md)
prove necessity in (2) and show why the row 2 correction is sharp.
