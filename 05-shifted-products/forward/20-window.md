# XX E. A linear oscillation in the second-root window

Let $`S(c,N)=\sum_{k\le N}J_c(k)`$ count the strict jumps inside
the open rows, and let $F(\lambda)$ be the integrand of the mean
constant in [the phase calculation](20-mean.md), including
$\sqrt\lambda$. Write
```math
R(c,N)=S(c,N)-c^{-3/2}\int_0^{cN}F(\lambda)\,d\lambda .
```

**Proposition.** The difference
```math
\frac{R(1/(10m),31m)-R(1/(10m),30m)}{m}
```
does not converge to a finite value as $m\to\infty$. In particular
no function $B$, even without a continuity requirement, can supply
a correction $N B(cN)+o(N)$ valid at both $cN=3$ and $cN=3.1$.
The error before a correction is $\Omega(N)$ in absolute value on
at least one of these two fixed rays.

## 1. A window with only the second root

Put $a=\sqrt2$, $r=\sqrt{(2-c)/(1-c)}$, $\alpha=2/r$,
$\delta=c/(1-c)$, and $m_2(\lambda)=(a-1)/2+\lambda/4$.
In a sufficiently small fixed neighborhood of $3\le\lambda\le3.1$,
$`m_2>.95`$ and every other $`m_d>1`$. Thus
```math
F(\lambda)=\sqrt\lambda\,g(\lambda),\qquad
g(\lambda)=\frac{2\sqrt2}{3}(1-m_2(\lambda))^{3/2}.
```
The function $\lambda F(\lambda)$ is strictly decreasing here,
since $\lambda(1-m_2(\lambda))$ is.

Take the Pell sequence $p+qa=(1+a)^{2j+1}$, so $p^2-2q^2=-1$.
Use both choices
```math
m=\left\lfloor q^2/10-bq\right\rfloor,\qquad
b=1/20,\ 1/16,\qquad c=1/(10m).
```
Let $`m_+>m_-`$ be the two integers and $`D=m_+-m_-\sim q/80`$.
For either parameter and uniformly on the union of the two windows,
$`30m_-<k\le31m_+`$, we have
```math
\begin{aligned}
c&=q^{-2}+10bq^{-3}+O(q^{-4}),\\
\alpha&=p/q-(5a b/2)q^{-3}+O(q^{-4}),\\
q\alpha(k+1)&=p(k+1)-\theta,\qquad
\theta=(5a b/2)(k+1)/q^2+O(q^{-1})\in(.52,.70)
\end{aligned}                                                     \tag{1}
```
for all sufficiently large $q$. The limiting extremes are
$3a/8$ and $31a/64$. In particular
$P=\lfloor\alpha(k+1)\rfloor$ is the **same integer** at both
parameters. The next numerator is at least $.52/q$ above
$\alpha(k+1)$, even on the residue $p(k+1)\equiv0\bmod q$.

We check that this gap prevents every truncation at the open right
endpoint. In [the row notation](20-hits.md), at any second-root
numerator $Q$ the available scores and prices are
```math
B_n=\frac{Q^2-2Q+2n-n^2}{4},\qquad
Q/\alpha-\omega n,\qquad
\omega=\delta/(2r),\qquad 0\le n\le Q,\quad n\equiv Q\bmod2 .
```
If $`B_n>C(k)`$ and the price is below $k+1$, then
$Q=ak+O(1)$ and $n=O(\sqrt k)$ by the price and score formulas.
Indeed $\alpha\omega=O(c)$ and $n\le Q$ first give the upper
bound on $Q$. Thus $x=Q/\alpha-k\le1+O(1/q)$, and
```math
B_n=C(k)+k(x-m_2(ck))-n^2/4+n/2+O(1).
```
Consequently
```math
q\alpha\omega n\le
\sqrt{3.1(1-m_2(3))}+o(1)\lt .37 ,
```
using $\alpha\omega=c/(2-c)$ and $q\sqrt c\to1$.
This is strictly smaller than the gap in (1). No numerator above
$P$ can contribute. A numerator below $P$ has $x\le1-1/\alpha$,
too small for a positive score increment. At $P$ all prices are
strictly below $k+1$ by (1). Whenever $`B_n>C(k)`$ their positions
are greater than $.95$ for large $q$.

The two stable jumps precede $.95$ since their limiting prices are
$13/\sqrt5-5$ and $4\sqrt5-8$. The exceptional root-four candidates
cannot improve on their two points here. In fact their costs are
$k+b_j+3ck/8+O(c)$ with $b_j\ge2/3$. By the same neutral-score
expansion, no other root can beat $C(k)$ since its $`m_d>1`$.
The second-root mixed lists have a limiting excess price greater
than $.5$ over their own neutral centers, by substitution in Part II.
Any such center with a positive gain would be above $.95$,
so these lists are unavailable. The candidate theorem therefore gives
the exact identity on this union of windows
```math
J_c(k)=2+
\#\left\{B_n:\ Q=P,\ 0\le n\le P,\ n\equiv P\bmod2,\
                       B_n\gt C(k)+2\right\}.                       \tag{2}
```
The set counts distinct scores, so it automatically handles the
tie at $n=0,2$ when $P$ is even. In particular the two counts are
identical on all common rows.

## 2. Comparing the two windows

Put $W(m)=S(1/(10m),31m)-S(1/(10m),30m)$.
By (2) only the upper $31D$ and lower $30D$ boundary rows enter
$`W(m_+)-W(m_-)`$. On either block $ck$ tends uniformly to the
corresponding endpoint $\lambda=3.1$ or $3$. The fractional parts
$`\{\alpha(k+1)\}`$ are asymptotically uniform even on these blocks.
For each fixed nonzero Fourier index the sum is bounded independently
of the starting point since $\alpha\to\sqrt2$, and the block lengths
tend to infinity. From (2),
```math
J_c(k)=\sqrt k\,
    \sqrt{\big(1-\{\alpha(k+1)\}/\alpha-m_2(ck)\big)_+}+O(1)
```
uniformly, by completing the square in $n$. The average of the
square-root factor tends to $g(\lambda)$ by integration. Hence
```math
W(m_+)-W(m_-)=qD\big(31F(3.1)-30F(3)\big)+o(q^2).
```
The coefficient is strictly negative. In contrast the difference
of the two proposed leading terms is
```math
\big((10m_+)^{3/2}-(10m_-)^{3/2}\big)\int_3^{3.1}F
=15qD\int_3^{3.1}F+o(q^2)\gt 0 .
```
A constant times $m$ in the window would change by only $O(q)$.
This proves the proposition. [Part XX F](20-full.md) treats the full upper limit $6-2\sqrt2$.

The same obstruction holds for the $B$ and $A$ counts. In (2)
the entire list of record scores, including its initial two unit
steps, agrees on common rows. No label except two can intervene
after those steps, including at the endpoint apart from the full
list of ones. In particular the second-root test has one list at
each length, so $A=J$ on these rows. The number of nonunit jumps
differs from $J$ by $O(1)$ per boundary row, which does not change
the two boundary asymptotics.
