# XXVII G. Continuation of exceptional graph counts

Use the notation of [the peak theorem](27-peak.md) and [the sparse ties proof](27-sparse.md). Set $s=1/c$,
$`a_*=\lambda_0+\nu`$ and
```math
R(s)=G(1/s)-a_*s,\qquad
\mathcal C=2+x_0+y_0,\qquad \rho=\nu/\lambda_0.
```
Here $R(s)$ includes the constant $\mathcal C$ that is subtracted in
[Part F](27-pell.md). All the continuations below keep $k$ fixed and allow $s$ to vary
by any fixed bounded amount. In particular
$k=\lambda_0s+O(1)$, $u=t_1+O(1/s)$ remain the relevant scales.

## 1. Which cap can interfere?

A **transition** here means that a squarefree column changes from
not beating $C(k)$ to beating it, as $(s,u)$ varies within a
bounded window. If the window contains a squarefree tie, a transition
is possible only at the same root, and only if that tie is extra.
This strengthens the uniqueness assertion for exact ties in
Part XXVII E, Section 3.

Indeed only roots $d=2,3$ can interfere by Part XXVII A, Section 4.
Write $\beta_d=(\sqrt d-1)/2$, $`\Delta_d=\lambda_0(d-1)/(2d)`$
and $`\rho_d=t_1-\Delta_d-\beta_d>0`$. The ordinary phase
$d(k+u)/z_d$ moves by $O(k^{-1})$ over the window. Away from
integers the ordinary numerator stays fixed. Its possible bonuses
are bounded. If $H_d(P)=C(k)+O(1)$ the phase tends to
$`\sqrt d\,\rho_d`$, strictly below the first positive bonus threshold
of Part II. If the phase is within $O(k^{-1})$ of an integer $P$,
that numerator already beats $C(k)$ throughout the window. Indeed
the extra construction needs at most a bounded number of unit labels
to cover the possible shortfall, while the reference has positive
linear gain $\rho_d k+O(1)$.

Thus a transition must use an extra numerator $P$ with
$k(P-d(k+u)/z_d)\to\infty$ along a subsequence. In the extra test of
Part XXVII E, $W$ varies by $O(1)$, so the least count $n$ changes
by $O(1)$. An offer beating $C(k)$ needs $n=O(\sqrt k)$ since
its score is $(P^2-dP+dn-n^2)/(2d)+O(1)$ with
$`P=\sqrt d\,k+O(1)`$. At the other end of a transition the least
count remains feasible, since its cap is $P\asymp k$. Hence
the change in the best extra score is $O(\sqrt k)$ by the bounded
bonus formula there. A transition therefore has
```math
n=\sqrt{2d\rho_d k}+O(1),\qquad
P=\sqrt d(k+t_1-\Delta_d)+\gamma_d/\sqrt k+O(k^{-1}),
```
with precisely the constant $\gamma_d$ in Part XXVII E, (4).
The first estimate follows by expanding the extra score at
$C(k)+O(\sqrt k)$, and the second by substituting it into
$W=(d-1)n+O(1)$. These estimates require no integral equality of
the competing score with $C(k)$. The same-root subtraction and
the four linear forms of Part XXVII E, Section 3, now exclude every
different competing type or root.

## 2. Ordinary ties fill the interval below them

Suppose $`R(s_j)\to H>\mathcal C`$ along maximizing rows $k_j$
with ordinary ties. Then every point of $`[\mathcal C,H]`$ is a
cluster value of $R$. The same assertion holds when an ordinary
row supplies a count with limiting correction $H$ without necessarily
being the best row at $s_j$.

Over any fixed interval $`s_j\le s\le s_j+T`$ the ordinary tie
persists and the first upper cap in the row remains the stable
price $L$. This follows from Section 1, the fixed positive margins
in the ordinary tie catalogues, and the fourth-root gain-one margin.
For the number just below $L$ use Part XXVII A, (6). Its $D_m$ count is
nondecreasing since $Y=\nu s+y_0+O(s^{-1})$ has derivative
$`\nu+O(s^{-2})>0`$. Each relevant endpoint test
$`k<X+\alpha\ell`$ changes only toward affordability, since
$X'=\lambda_0+O(s^{-2})$ and $\alpha'=O(s^{-2})$ for bounded
$\ell$. The expansions can be differentiated here by analyticity
in $1/s$ after the simple poles have been removed. The three-odd
graph follows the same rule. Hence the full maximizing graph count
on this row is a nondecreasing integer function of $s$.

Subtracting $`a_*s`$ gives a line of slope $`-a_*`$ between upward
jumps, with one-sided endpoint values allowed. After $T$ large
enough the corrected row count is below $\mathcal C$, since the
row count is at most $k_j+Y+O(1)$ and
$`k_j-\lambda_0(s_j+T)=O(1)-\lambda_0 T`$. All intermediate values
are passed in the downward direction, up to arbitrarily small
errors at an endpoint. At every fixed height above $\mathcal C$
this row is globally maximizing for large $j$. Indeed every basic
count has correction at most $\mathcal C+o(1)$ by Part XXVII A, (8),
and Part XXVII E excludes a second tied row throughout the necessary
bounded window. The endpoint $\mathcal C$ already belongs to the
generic support.

## 3. Exact evolution of an extra tie

Fix an extra tie of root $d=2$ or 3 with numerator $P$ and
$n=(Q+d)/2$ as in Part XXVII E, (2). Write
```math
U_j(s)=\frac{P z_d}d-k-\frac{(d-1)j\delta}{d z_d},
\qquad U^+=U_{n-d},\qquad U=\min(L,U^+).
```
The price $U_j$ is the excess cost for $j$ unit labels. The first
strict increase through this root is at $U^+$, since replacing
$n$ by $n-d$ increases the score by $`n-d>0`$. Between $U_n$ and
$U^+$ the highest score from this numerator is exactly $C(k)$.
Indeed $P,n$ are fixed by the row and root, $n\asymp\sqrt k$,
and all the conclusions of Part XXVII E, (2)–(3), apply. The ordinary
numerator below it loses a positive multiple of $k$. Section 1
excludes any new interfering root in the window.

The row count just below $U$ is thus the basic count evaluated at
that strict cap plus
```math
\mathbf1_{L\gt U_n}+
\mathbf1_{\{d=3,\ L\gt U_n+\delta/z_d\}}.                      \tag{1}
```
Here $`U^+-U_n=(d-1)\delta/z_d`$, so the second graph in root 3
opens halfway across the available interval. Both indicators are
nondecreasing in $s$. In fact for $j=n,n-d$ and also for the
second opening price,
```math
U_j'=-\Delta_d/s+O(s^{-3/2}),\qquad L'=O(s^{-2}),
```
since $\delta=(s-1)^{-1}$ and $P/\sqrt d=k+O(1)$ is held fixed.

Write $X_U=(U-1/z)/A$, $Y_U=(U-V)/\delta$ as in Part XXVII A.
The cap can change once from $L$ to $U^+$ as $s$ increases.
On the respective pieces,
```math
\begin{array}{c|cc}
 & U=L & U=U^+ \\ \hline
 X_U'&\lambda_0+o(1)&\lambda_0-\tfrac83\Delta_d+o(1)\\
 Y_U'&\nu+o(1)&\nu-\Delta_d+o(1).
\end{array}                                                    \tag{2}
```
For example use $X_U=X+(U-L)/A$ and
$Y_U=Y+(U-L)/\delta$, with $U-L=O(1/s)$ throughout.
The derivative of $X_U$ stays strictly positive, even for $d=3$
where the limiting slope on the right is $\lambda_0/9$.
Consequently all the endpoint tests $`k<X_U+\alpha\ell`$ and the
three-odd test change only toward affordability. The $D_m$ count
$\lceil Y_U\rceil-1$ has the opposite behavior after the switch,
since $`\Delta_d>\nu`$.

## 4. A bound on the possible gap

Let $\mathcal K$ be the cluster set of $R(s)$ as $s\to\infty$,
and let $H=\limsup R(s)$. The following inclusion is unconditional.
There exist $a,b$ with $\mathcal C\le a\le b\le \min(\mathcal C+2,H)$ and $b-a\le1$ such that
```math
[\mathcal C-16/3,a]\ \cup\ [b,H]\ \subseteq\mathcal K
\ \subseteq\ [\mathcal C-16/3,H].                           \tag{3}
```
If an ordinary sequence attains or approaches $H$, or
$`H>\mathcal C+2`$, then $\mathcal K$ is the full interval.
In the remaining case one can take $a$ at least as large as the
supremum of ordinary limiting corrections, by Section 2.

To prove this use the generic support and the global lower limit
from Part XXVII A. It remains to consider $`H>\mathcal C`$ reached along
extra ties. Put $x=X-k$. The correction of the basic row at the
cap $L$ is
```math
\mathcal C-x-\psi-N_k^+(-x/\alpha)+O(s^{-1}).
```
Even after adding two graphs, a positive limiting excess over
$\mathcal C$ requires $-2-o(1)\le x\le2+o(1)$. Indeed for $x\le-2$
the cut $-x/\alpha$ exceeds 3, and the multiset of Part XXVII A, (5),
gives $N_k^+(-x/\alpha)\ge1-x/\alpha$. For $x\ge2$ the bound
uses only nonnegativity of the losses. In particular $H\le \mathcal C+2$ on an extra sequence.

Continue each row forward until $x=2+\epsilon$ for a fixed small
$`\epsilon>0`$. This takes at most $(4+\epsilon)/\lambda_0+o(1)$
units of $s$. On the decreasing piece of $Y_U$ the total fall
is bounded by
```math
(4+\epsilon)(1/3-\rho)+o(1)\lt 1
```
by (2). Thus the integer count can have **at most one downward
jump**, of size one. The strict caps do not create a larger defect
at a coincidence. More explicitly, remove the single downward
unit by adding $`\mathbf1_{s\ge s_*}`$ on this interval, where
$`s_*`$ is the first downward crossing of an integer by $Y_U$.
If there is no crossing add nothing. The resulting count is
nondecreasing throughout. At an exact tangency from below the
strict count never increases, so that case needs no adjustment.

The original corrected row ends below $\mathcal C$, and away
from the downward crossing it can pass downward through any
intermediate height as in Section 2. Pass to a subsequence on which
the left-limit correction at the possible crossing converges.
The only skipped heights are between that limit and one less,
intersected with $(\mathcal C,H)$. Any limiting correction strictly
above $\mathcal C$ supplied by this row is the global correction
by uniqueness in Part XXVII E. Taking closures proves (3).

## 5. A local formula and the obstruction to a stronger continuation

The obstruction can be stated in two additional scalar parameters.
Let $s_k$ be the solution of $X(s_k)=k$ and let $`s_k^*`$ be the
solution of $`L(s_k^*)=U^+(s_k^*)`$ with the extra data held fixed.
Both lie within bounded distance of the original witness, by the
derivatives in Sections 2 and 3 and the $O(1/s)$ difference of
prices there. Write
```math
r=\{Y(s_k)\},\qquad b=X(s_k^*)-k,\qquad
\omega=\frac{d-1}{2d},\qquad e(x)=\omega(x-b)^+.
```
Throughout any bounded interval in $x$,
```math
\begin{aligned}
 Y_U&=\lfloor Y(s_k)\rfloor+r+\rho x-e(x)+o(1),\\
 X_U-k&=x-\tfrac83 e(x)+o(1).
\end{aligned}                                                   \tag{4}
```
Away from the cuts the number $h(x)$ of extra graphs is
```math
h(x)=
\begin{cases}
 \mathbf1_{x\gt b-2\sqrt2}, &d=2,\\
 \mathbf1_{x\gt b-2\sqrt3}+\mathbf1_{x\gt b-\sqrt3}, &d=3 .
\end{cases}
```
Indeed $`s-s_k^*=(x-b)/\lambda_0+o(1)`$ and
$(L-U^+)/\delta=\omega(x-b)+o(1)$, so these equations follow
from the exact widths in (1). The correction on the row minus
$\mathcal C$ is
```math
h(x)-(1+\rho)x-r
+\lfloor r+\rho x-e(x)\rfloor
-N_k^+\!\left(-\tfrac32[x-\tfrac83 e(x)]\right)+o(1) .       \tag{5}
```
The formula holds uniformly on compact sets separated from all
cuts. At a cut use the exact strict-cap tests. Formula (5) follows
by substituting (4) into Part XXVII A, (6), with $X=k+x$.

For illustration take an even row of type $d=3$ in the local
formula and consider small positive $r,b$. In the range $`x>0`$
the endpoint losses vanish, both extra graphs are present, and
the first downward step occurs at
```math
x_*=\frac{r+b/3}{1/3-\rho}.
```
Thus for $`0<x<x_*`$ the correction above $\mathcal C$ is
$2-r-(1+\rho)x$, whereas immediately after the step it is one
less. For $`x<0`$ even the stable cap permits at most $1/3+o(1)$
above $\mathcal C$, by splitting at $x=-2\alpha$ and using
the losses $3,5,\ldots$ from Part XXVII A. If $r,b$ are both small,
this branch alone can skip most of $(\mathcal C+1,\mathcal C+2)$.
The second graph already opened at $b-\sqrt3$, well before the
step, so the separation between its opening and $U^+$ does not
prevent this behavior.

This is an obstruction in the local price formulas. It does not
assert the existence of infinitely many integral extra ties with
the displayed phases. A full interval would follow, for example,
from an ordinary limiting correction at least $\mathcal C+2$,
or from a proof that all extra corrections lie below the ordinary
supremum. Without an arithmetic exclusion or further sources of
intermediate heights, the continuation above gives (3).
