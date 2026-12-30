# How early can the winning formula change?

At a fixed target $M\gt66$, increase $c$ from zero. Record the
switches of the [winning label](all-paths.md) on the successive
open pieces of $S_c(M)$. Count changes of formula *within* label 1
separately, outside this count. Let $\tau_m(M)$ be the shift at
the $m$-th label change, or $+\infty$ if there are fewer than $m$.
Let $T_m(X)=\min_{66\lt M\le X}\tau_m(M)$.

**Theorem.** The earliest possible times satisfy
```math
 \boxed{\displaystyle
 T_m(X)=X^{-(m+1)/(2m)+o(1)}
 \quad(1\le m\le5),\qquad
 T_6(X)\sim\frac{8(4\sqrt5-8-5/6)}{3\sqrt{2X}} .}             \tag{1}
```
The first five changes can occur arbitrarily close to zero even
on the usual $\sqrt{2M}\,c$ scale. A sixth change forces the
exceptional label 4. [The seven-label proof](seven-window.md)
gives the sharp constant and two exact examples.

| Number of changes | 1 | 2 | 3 | 4 | 5 | 6 |
|:---|---:|---:|---:|---:|---:|---:|
| Exponent of $1/X$ | 1 | $3/4$ | $2/3$ | $5/8$ | $3/5$ | $1/2$ |

There is a simple consequence for continuing the ordinary formula.
For each $\epsilon\gt0$, at **every sufficiently large target**
the first piece remains valid throughout $0\lt c\le M^{-1-\epsilon}$.
The exponent 1 cannot be lowered. The cutoff from the Subspace
Theorem is ineffective. Section 3 gives an explicit infinite
sequence with first switch just below $1/(2M)$.

## 1. Counting early changes

Write $t=\sqrt{2M}$, $\alpha_i=(1-1/i)/2$ and
$\mathcal D=\{1,2,3,5,6,7\}$. Choose distinct labels
$d_0\gt d_1\gt\cdots\gt d_m$ in $\mathcal D$, with set $I$.
For fixed $h\gt0,\ 0\lt b\lt1/m$ count targets $M\le X$ starting
with these labels and making the $m$-th change by $c=h/t^{1+b}$.
Further changes are allowed. The count is asymptotic to
```math
 \boxed{\displaystyle
 \frac{(2X)^{1-mb/2}}{2-mb}\frac{h^m}{m!}
 \left(\prod_{i\in I}\sqrt i\right)
 \left(\prod_{j=1}^m(\alpha_{d_{j-1}}-\alpha_{d_j})\right)
 \int_{a}^{z}\prod_{i\notin I}\min(1,[1+i/2-\sqrt i\,x]_+)\,dx ,} \tag{2}
```
where $a=\sqrt{d_0}/2$, $z=\min_{i\in I}(\sqrt i/2+1/\sqrt i)$
and the outside product runs over $\mathcal D$. Every constant
is positive since $a\le\sqrt7/2\lt\sqrt2\le z$ and all six
supports overlap. Conditional on this event the first $m$ switch
positions, multiplied by $t^{1+b}/h$, have the limiting law
of $m$ independent uniform variables sorted into increasing order.

**Proof.** Discard targets within a fixed distance 20 of a
baseline $H_i(p)=\lfloor(2p-i)^2/(8i)\rfloor$ on its increasing
branch. This costs $O(\sqrt X)$ by the [compact rule](../compact.md).
All prices now have integer indices
$p_i=\lceil\sqrt i\,t+i/2\rceil$ and normalized intercepts
$p_i/\sqrt i$, including $p_1=k+1$. On $\lambda=tc\le1$
their normalized derivatives with respect to $\lambda$ are
$\alpha_i+O(t^{-1/2})$ by [the length bound](../roots.md#2-no-lengths-until-the-squared-prices-are-close).
This estimate keeps its accuracy for very small $\lambda$ by
**integrating from the exact intercept**.

Use the first index $p=p_{d_0}$ as the summation variable.
Put $g=p/\sqrt{d_0}$ and $x=g-t$. The selected intercepts
have to lie within $O(g^{-b})$ above $g$. Write $\eta_0=0$ and
```math
 \eta_j=\frac{\lceil g\sqrt{d_j}\rceil}{\sqrt{d_j}}-g
       \qquad(1\le j\le m).
```
These are the only possible differences. The condition for the
ordered switches is, up to errors $O(g^{-1/2})$ in the scaled
coordinates,
```math
 0\lt\frac{g^b(\eta_1-\eta_0)}{\alpha_{d_0}-\alpha_{d_1}}
 \lt\cdots\lt
 \frac{g^b(\eta_m-\eta_{m-1})}{\alpha_{d_{m-1}}-\alpha_{d_m}}\lt h.
```
Indeed each quotient approximates the crossing of that adjacent
pair multiplied by $t^{1+b}$. With distinct increasing crossings,
ordered derivatives give precisely the indicated winners.
The phase volume of this simplex is
$g^{-mb}h^m/m!$ times the product of the $m$ slope gaps
and $\prod_{j=1}^m\sqrt{d_j}$. An outside label whose intercept
also lies within $O(g^{-b})$ of $g$ adds an extra strip of
width $O(g^{-b})$ in a separate coordinate and contributes
lower order. The same simplex calculation on any fixed subregion
proves the conditional distribution.

For the selected indices to be correct we require
$a\le x\le z$ up to errors $O(g^{-b})$. For an outside label $i$
to start above $g$ we need
$x\lt\sqrt i/2+\{g\sqrt i\}/\sqrt i$. This gives the integrand.
A fixed $x$ interval of length $l$ contains $gl+O(1)$ targets
since $M=(g-x)^2/2$ and $x$ is bounded.

To justify the shrinking intervals, take $G\le g\lt(1+\delta)G$
and partition $x$ into intervals of mesh at most $\delta$.
Use upper and lower boxes or polytopes for each test, enlarging
the scaled boundaries by $O(\delta+G^{-1/2}+G^{-b})$.
The five phases $\{p\sqrt{i/d_0}\}$ for $i\ne d_0$ satisfy
[the algebraic polytope estimate](../../forward/24-count.md#2-an-algebraic-polytope-estimate).
The normals are fixed algebraic vectors and translations may
vary. For fixed $\delta$ the counting error per range after
weighting by $g$ is $O_{\delta,\epsilon}(G^{1+\epsilon})$,
smaller than $G^{2-mb}$ for $\epsilon\lt1-mb$. The error from
rounding target counts is $O(G)$. Sum the geometric ranges,
then send $\delta$ to zero. The density of $p$ per unit $g$
is $\sqrt{d_0}$, and integration of $g^{1-mb}$ to $\sqrt{2X}$
gives (2).

## 2. Beyond the critical exponent

For **all** large targets, include the fixed tails, bottom
positions and even a possible label 4. Write the normalized
intercept of a label as
```math
 p_i/\sqrt i+b_i,\qquad p_i=\sqrt i\,t+O(1).
```
The shifts $b_i$ lie in a finite set of algebraic numbers by
[the selection table](../all-targets.md). For label 4 use
$p_4=2k$. Each derivative in $\lambda$ is bounded near zero.
Thus $m$ changes by $h/t^{1+b}$ force $m+1$ such intercepts
within $O(t^{-b})$ of one another. Labels 4 and 1 cannot both
be among them. When 4 occurs the two offsets above $k$ are
$2/3$ versus $13/\sqrt5-5$, or $5/6$ versus $4\sqrt5-8$.

Fix the labels and the offsets along any hypothetical infinite
sequence. In the $m+2$ integer coordinates $(p_{d_0},\ldots,
p_{d_m},q)$ take $q=1$ and the independent algebraic forms
```math
 q,\quad p_{d_0},\quad
 \frac{p_{d_j}}{\sqrt{d_j}}-\frac{p_{d_0}}{\sqrt{d_0}}
       +(b_{d_j}-b_{d_0})q\quad(1\le j\le m).
```
Their product is $O(t^{1-mb})$. If $b\gt1/m$,
[Schmidt's Subspace Theorem, statement 10.1.2](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3)
forces an infinite subsequence in one proper rational subspace.
Divide a defining equation by $t$. The square classes of the
labels are distinct since 1 and 4 cannot both occur. Hence
rational independence forces all coefficients of the $p_i$
to vanish, leaving an impossible equation on $q=1$.

This proves the lower exponents in (1). For the upper bounds
take $b$ arbitrarily close to $1/m$ from below in (2) and use
only $X/2\lt M\le X$. At the critical exponent the same strip
estimate as in Section 1 gives $O_\epsilon(X^{1/2+\epsilon})$
targets, including the $O(\sqrt X)$ discarded ones.

## 3. Exactly at the first critical scale

Fix $H_0\gt0$. The number of targets through $X$ with
$M\tau_1(M)\le H_0$ is $O_{H_0}(\sqrt X)$. If $H_0\lt1/8$
it is $O_{H_0}(\log(2X))$. If $H_0\gt1/2$ it is
$\Theta_{H_0}(\sqrt X)$.

For the upper bounds, in $K\le t\lt2K$ fix two labels $d\gt e$
and their offsets. Their intercept difference must be $O(1/K)$.
There are $O(1)$ pairs of indices. Subtraction of two solutions
gives $|a\sqrt{e/d}-b|\ll1/K$ for their index differences.
For nonzero $a$ rationalizing gives a lower bound $\gg1/|a|$,
since $e/d$ is nonsquare. So successive first indices are
separated by $\gg K$. Each pair covers $O(K)$ targets.
If either offset comes from a fixed correction, or from the
two bottom positions, the pair covers only $O(1)$ targets.

For the remaining lattice pair the positive integer
$\Delta=d p_e^2-e p_d^2$ is bounded. Rationalizing the intercept
difference and using the derivative estimate gives
```math
 M\tau_1(M)=\frac{\Delta}{2(d-e)}+O_{H_0}(M^{-1/4}).            \tag{3}
```
The only pairs with $d-e\gt4$ are $(7,1),(7,2),(6,1)$.
In all three cases $\Delta=1$ is impossible, by reduction
modulo 7, 7 and 3 respectively. Thus the leading term is
at least $1/8$. Summing the dyadic bounds proves both claims.
For $H_0\lt1/2$ the [five remaining equations](critical.md)
determine which digit pairs can contribute. At $1/8$ one of them
gives a run whose length has 703 digits. Infinitely many such
long runs would require infinitely many visits to an explicit
box of four fractional parts. The [interval algorithm](critical-count.md)
counts the targets exactly for any fixed positive rational $H_0$.
The [gap theorem](critical-gaps.md) separates distinct runs for
$H_0\lt1/3$.

**A sharp test for label 2.** In the [odd and even intervals](square-steps.md)
of that theorem, with $k\ge160$,
```math
 \boxed{\quad M\tau_1(M)\le1/2
 \quad\Longleftrightarrow\quad
 2n^2-p^2=1,\quad M=((p-1)/2)^2 .\quad}                        \tag{4}
```
In particular each such interval contributes at most a single
target to this test. For every positive solution with $n\ge161$
the displayed target does occur. The inequality there is strict.

Use the notation of that theorem: $p=2m+e$, $n=k+1$,
$H=m(m-1+e)$, $l=m+e+r$. At the crossing with the pure price,
```math
 0=-\Delta+(3n^2-2pl)c+(l^2-n^2)c^2,\qquad
 \Delta=2n^2-p^2 .
```
Here $l\lt n$ because $H-M\lt n$ and $l\le p/2+2+\sqrt n$.
If $c\le1/(2M)$, then $2M\Delta\le3n^2-p^2=n^2+\Delta$.
Since $M\ge C(n-1)+3$, this forces $\Delta=1$. Hence $p$ is odd,
$n^2=2m^2+2m+1$ and $H=m^2$. The linear coefficient becomes
$2m^2+1-2pr$. For $r\ge1$ it is less than $2M=2m^2-2r^2$.
For $r=0$ the polynomial is positive at $1/(2M)$, with root
```math
 \tau_1(M)=\frac{2}{2m^2+1+\sqrt{4m^4+1}}\lt\frac1{2M}.
```

To verify existence, $H=n^2/2-p/2$. Just below $p/\sqrt2$,
every label $d\ge3$ scores at most
$n^2/2-\sqrt3\,n/2+3/8+3$ by the [ordinary table](../../forward/six-rows.md).
Row 2 at its preceding index scores at most $H-m+3$ and row 1
at most $C(n-1)+2$. All are strictly below $H$ for $n\ge161$.
For $n\ge985$ the entire range $0\le H-M\le n/7$ is available.
By (3) all these targets have $M\tau_1(M)=1/2+O(n^{-1/2})$.

The positive solutions of $p^2-2n^2=-1$ are given by
$p+n\sqrt2=(1+\sqrt2)(3+2\sqrt2)^j$, $j\ge0$.
Indeed multiplication by $3-2\sqrt2$ decreases $n$ and keeps
both coefficients positive until $(1,1)$. Consecutive $n$ have
bounded ratio. The ranges just exhibited therefore prove the
claimed $\sqrt X$ lower bound for $H_0\gt1/2$ and also
$T_1(X)\ll1/X$. Within label 2 of the square-step theorem,
(4) counts exactly
```math
 \frac{\log X}{2\log(3+2\sqrt2)}+O(1)
```
targets through $X$. The pair $(1393,985)$ gives $M=484\,416$.
