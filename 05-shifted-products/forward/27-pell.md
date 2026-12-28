# XXVII F. Pell rows and a gap for the upper limit of the graph count

Use [the peak formulas](27-peak.md), in particular (6)–(9) and (13).
All row counts concern maximizing score graphs at one budget, up to
permutation and deletion of isolated vertices. Put
```math
\rho=\frac{\nu}{\lambda_0}=.1359765477\ldots,\qquad
b=\frac23+\frac{2\rho}{1+\rho}=.9060669394\ldots,\qquad
R=\limsup_{c\downarrow0}
  \left[G(c)-\frac{\lambda_0+\nu}{c}-\mathcal C\right].
```

**Theorem.** The exceptional upper limit satisfies
```math
\boxed{R\in[b,3]\ \cup\ [3+b,5].}             \tag{1}
```
Define positive integers $`A_n,B_n`$ by
```math
A_n+B_n\sqrt3=(1+\sqrt3)(2+\sqrt3)^n,\qquad n\ge0,
\qquad \mathcal I=\{n:\{-\sqrt2 A_n/2\}\gt h_2\}.
```
The second interval in (1) applies exactly when $\mathcal I$ is infinite.
In that case the single-row loss $\mathcal L$ of Section 3 gives
```math
R=5-\liminf_{\substack{n\to\infty\\ n\in\mathcal I}}
               \mathcal L((A_n+1)/2).                 \tag{2}
```
There are infinitely many ordinary third-root ties in the peak window.
In fact, counting rows up to $H$ that admit such a tie for some
$`|k-\lambda_0/c|\le D`$, $`|u-t_1|\le Dc`$ and gain zero, the count
divided by $\log\log H$ tends to infinity for every sufficiently large
fixed $D$. The same frequency bound holds for ordinary second-root
ties. An elementary argument already gives $\gg\log\log H$ in each case.
These assertions leave open whether $\mathcal I$ itself is infinite.

## 1. When a Pell row admits the whole window

In this section fix any bounds in $k=\lambda_0/c+O(1)$ and
$u=t_1+O(c)$, and require $`u<L(c)`$ throughout. A row with an ordinary
tie in class $s=2$ or $3$ must satisfy $H_s(P)=C(k)$ by the
[second-root](27-two.md) and [third-root](27-three.md) classifications.
Conversely take a positive solution of this equation, initially without
any optimality assumption. Then
```math
P=\sqrt s(k+\beta_s)+O(1/k),\qquad
\frac{s(k+u)}{z_s}=P+h_s+O(1/k).
```
In particular $P$ is the ordinary numerator throughout the window.
For the other class $`j\in\{2,3\}\setminus\{s\}`$ put
```math
w_j(k)=\{-\sqrt j(k+\beta_j)\}.
```
For all sufficiently large such rows the gain is zero throughout the
window if $`w_j(k)>h_j`$. It is positive throughout if $`w_j(k)\le h_j`$.
In the zero-gain case the ordinary graphs of class $s$ are all present.

Here are the details of the endpoint issue. Along these rows the
distance of $w_j(k)$ to either $0$ or $h_j$ on the circle, multiplied
by $\sqrt k$, tends to infinity. Otherwise, for integers $Q=Q(k)$ and
one fixed $`\xi\in\{\beta_j,t_1-\Delta_j\}`$ on a subsequence,
```math
Q-\sqrt j(k+\xi)=O(k^{-1/2}).
```
Apply the subspace theorem as in [the sparse tie proof](27-sparse.md),
Section 3, to $(k,1,P,Q)$ with the first two coordinate forms and the
two affine residuals homogenized by the second coordinate. The product
is $O(k^{-1/2})$, the coefficients are algebraic and the forms are
independent. A recurrent rational hyperplane is impossible by dividing
by $k$ and using independence of $1,\sqrt2,\sqrt3$, then the nonzero
constant coordinate.

The limiting phase of class $j$ at this row is $`\{h_j-w_j(k)\}`$ up to
$O(1/k)$ on the circle. If $`0<w_j(k)<h_j`$ the ordinary reference
strictly wins by the score expansion in [Part II](02-transition.md),
(7). If $`w_j(k)>h_j`$
the ordinary score falls short by an amount tending to infinity, even
with its bounded corrections. An extra numerator scoring at least
$C(k)$ would require distance $O(k^{-1/2})$ to the next integer.
Indeed, for $N$ small entries in Part II, (2), in any such class
$d$ with extra numerator $P'$, the correction to
$((P')^2-dP')/(2d)$ is at most $`O_d(N)-\Omega_d(N^2)`$ for large
$N$, since a label repeats at least $N/(d-1)$ times and its square
is nonzero modulo $d$. Thus $N=O(\sqrt k)$ and the price
test gives the asserted distance. This argument applies to every
squarefree class in the envelope.

In class $s$ itself, the extra numerator is far away and every positive
ordinary increment is too expensive. For $s=2$ the smallest limiting
price offset among the increment rows of Part II is at least
$`3(\sqrt{10}-3)+4/\sqrt{10}-1>h_2`$. For $s=3$ it is at least
$`1/2>h_3`$. The remaining squarefree classes have $`h_j<0`$, so even
an extra numerator close enough to be competitive loses a positive
multiple of $k$. The fourth-root gain-one price tends to
$`2/3+3\lambda_0/8>t_1`$. This proves the test by the exact envelope.
With fixed positive clearance from both endpoints, the score and
price argument alone suffices.

For $s=3$ the two families of positive solutions, apart from the
irrelevant smallest rows, are

| $k$ | $P$ | number of ordinary graphs at gain zero | test for gain zero |
|---|---|---:|---|
| $(A_n+1)/2$ | $3(B_n+1)/2$ | 5 | $`\{-\sqrt2 A_n/2\}>h_2`$ |
| $(B_n+1)/2$ | $(A_n+3)/2$ | 2 | $`\{-\sqrt2 B_n/2\}>h_2`$ |

Indeed the two residue cases in [the third-root proof](27-three.md)
give $A^2-3B^2=-2$. Both entries are odd, $3\nmid A$, and for $`B>1`$
multiplication by $2-\sqrt3$ preserves positivity and reduces $B$.
This proves the parametrization. For $n\ge1$ one has
$`B_n<A_n<B_{n+1}`$, so the rows are distinct.

## 2. A simultaneous recurrence forces ordinary ties

Write $`h=h_2=.5621293368\ldots<9/16`$. Let $`x_n,y_n`$ be the two
test coordinates in the table, taken modulo one. Call $n$ a hit if
at least one coordinate lies in $(h+\epsilon,1-\epsilon)$ for a
small fixed $`\epsilon>0`$ chosen below. During a string of misses use
the unique representatives in $`[-\epsilon,h+\epsilon]`$. Consecutive
points obey
```math
x'=2x+3y-p,\qquad y'=x+2y-q,\qquad p,q\in\mathbb Z.           \tag{3}
```

First use the closed square $`[0,h]^2`$. The only symbols $(p,q)$ are
$00,10,11,21$. Indeed $q=0,1$ and $2x+3y=2(x+2y)-y$ gives $p=0,1$
for $q=0$ and $p=1,2$ for $q=1$. The identity
$x'-2y'=-y+2q-p$ forces the following transitions whenever another
step is available.

* After $10$ one has $x'\le2h-1$ and $y'\ge1/2$. Thus
  $x'+2y'\ge1$ and $`2x'+3y'\le7h-2<2`$, forcing $11$.
* After $11$ one has $x'\ge1-h$ and $y'\le h-1/2$. Thus
  $`x'+2y'\le3h-1<1`$ and $`2x'+3y'>h`$, forcing $10$.

Until those alternating symbols start, only $`p_i=2q_i`$ occurs,
where the symbol at $i$ takes point $i$ to point $i+1$. In the
interior of such a string,
```math
x_i=2y_i-y_{i-1},\qquad 4y_i=y_{i-1}+y_{i+1}+q_i,\qquad
2x_i=q_i+y_{i+1}-y_{i-1}.                                  \tag{4}
```
The binary sequence $q_i$ cannot contain either of the following
blocks at interior indices, written in increasing time order.

* For $`q_{i-1}q_iq_{i+1}=100`$, the last two equations for $4y$
  with digit zero give $`\max(y_i,y_{i+1})\le h/3`$.
  Since $y_{i-1}\ge1/4$, (4) gives $`x_i<0`$.
* For $`q_{i-1}q_iq_{i+1}=011`$, one has $y_{i+1}\ge1/4$ and
  $y_{i+2}\ge1/16$. Hence
  $`\displaystyle y_{i+1}-y_{i-1} =\frac{1+y_{i+2}-y_{i-2}}4 \ge\frac{1+1/16-h}{4}>2h-1 .`$
  This gives $`x_i>h`$ by (4). The last strict inequality is exactly
  $`h<9/16`$.

All exclusions concern finitely many consecutive points in a closed
square, with finitely many possible integer symbols even in a small
enlargement. Compactness therefore preserves them for some fixed
$`\epsilon>0`$ in $`[-\epsilon,h+\epsilon]^2`$. Discarding a bounded
number of symbols at the ends of the binary string makes all uses of
(4) interior. Once the binary digit changes, the two forbidden words
force it to alternate. Thus a string of misses splits, up to bounded
end pieces, into at most three stretches of period one or two in
the symbols. The first is constant, the second alternates $00,21$
and the last alternates $10,11$. Any stretch may be empty.

Put $\eta=2+\sqrt3$ and write the chosen representatives as
```math
x_n=a_n-\sqrt2 A_n/2,\qquad y_n=b_n-\sqrt2 B_n/2,
\qquad a_n,b_n\in\mathbb Z,\qquad U_n=x_n+\sqrt3 y_n .
```
Then $`U_{n+1}=\eta U_n-p_n-\sqrt3 q_n`$. For a periodic stretch
of $m$ steps starting at $n$, extend its symbols periodically and
let $`U_*`$ be the initial value of the bounded periodic solution of
this scalar recurrence. It belongs to a fixed finite subset of
$\mathbb Q(\sqrt3)$, by summing a geometric progression. Boundedness
at the far end gives
```math
0\lt |U_n-U_*|\ll\eta^{-m}.                  \tag{5}
```
The nonvanishing follows from
$`U_n=a_n+\sqrt3 b_n-\sqrt2(A_n+\sqrt3 B_n)/2`$.
In particular there cannot be a final infinite stretch, so there
are infinitely many hits.

For a quantitative bound, clear a fixed denominator in (5) and take
the norm in $\mathbb Q(\sqrt2,\sqrt3)$. Both conjugates reversing
$\sqrt3$ are bounded since $`A_n-\sqrt3 B_n=O(\eta^{-n})`$ and
$`a_n-\sqrt3 b_n=O(1)`$. The conjugate reversing only $\sqrt2$ is
$O(\eta^n)$. The norm is a nonzero integer, so $m\le n+O(1)$.
Three stretches and bounded end pieces place the end of any string
of misses starting at $n$ before $8n+O(1)$. This gives
$\gg\log N$ hits by index $N$.

In fact $m=o(n)$ uniformly over these stretches. Otherwise fix
$`U_*`$ and $m\ge\kappa n$ along a subsequence, $`\kappa>0`$.
On the integer vectors $`(A_n,B_n,a_n,b_n,1)`$ use the five independent
algebraic linear forms with values
```math
A_n,\quad A_n-\sqrt3 B_n,\quad a_n-\sqrt3 b_n,\quad
U_n-U_*,\quad 1 ,
```
homogenizing the constant by the last coordinate. Their product is
$O(\eta^{-m})$ at height $\asymp\eta^n$. The same subspace theorem
as in Section 1 gives a recurrent rational hyperplane. Dividing by
$B_n$ would give a relation among
$\sqrt3,1,\sqrt6/2,\sqrt2/2$, which are rationally independent.
The last coefficient must then vanish as well. This contradiction
proves the claim. Consecutive hit indices now have ratio tending to
one, so the number of hits by $N$ divided by $\log N$ tends to
infinity. Both rows at index $n$ have size $\asymp\eta^n$.
Section 1 gives the claimed frequency in $k\le H$, since for each
hit one can take $c=\lambda_0/k$ and $u$ arbitrarily close to $L(c)$
from below.

### The analogous recurrence at the second root

For completeness let $`D_n+F_n\sqrt2=(1+\sqrt2)^n`$. The rows
$k=(D_n+1)/2$, $P=F_n+1$ solve the two Pell equations of
[the second-root proof](27-two.md). The other test coordinate
$`w_n=\{-(\sqrt3 D_n+3)/2\}`$ obeys
$`w_{n+2}\equiv2w_{n+1}+w_n\pmod1`$. If it eventually stayed in
$`[-\epsilon,h_3+\epsilon]`$ modulo one, these representatives
would satisfy the recurrence over the reals for small $\epsilon$,
since $`3h_3<1`$. Boundedness would give
$`w_{n+1}=(1-\sqrt2)w_n`$. The two representatives lie in
$\mathbb Q(\sqrt3)$ and are nonzero, which is impossible. This proves
infinitely many ordinary second-root ties without specifying their
parity.

For the frequency bound put $\xi=1+\sqrt2$ and on a string of
misses write $`w_i=e_i-(\sqrt3 D_i+3)/2`$ with integers $e_i$.
Then $`V_i=w_{i+1}-(1-\sqrt2)w_i\ne0`$ and $`V_{i+1}=\xi V_i`$.
A string of length $m$ starting at $n$ gives $`|V_n|\ll\xi^{-m}`$.
Both conjugates reversing $\sqrt2$ are bounded, since
$`D_{n+1}-\xi D_n=O(\xi^{-n})`$ and changing the sign of $\sqrt3$
adds $\sqrt3 D_i$ to $w_i$. The remaining conjugate is $O(\xi^n)$,
so the norm again gives $m\le n+O(1)$. For $m=o(n)$ use
$`(D_n,F_n,e_n,e_{n+1},1)`$ and the five forms with values
```math
D_n,\quad D_n-\sqrt2 F_n,\quad w_n,\quad V_n,\quad 1 ,
```
using $`D_{n+1}=D_n+2F_n`$. Their product is $O(\xi^{-m})$.
The independence argument after division by $D_n$ now uses
$1,1/\sqrt2,\sqrt3/2,\xi\sqrt3/2$. This proves the same growth
of the row count as for the third root.

## 3. The best basic count on one row

Hold the row $k$ fixed and vary $c$ in the peak window. Write
```math
x=X(c)-k,\qquad Z_k(x)=\rho(k-x_0+x)+y_0,\qquad a=4\rho/3 .
```
Here $`X,Y,x_0,y_0`$ are the quantities of [the peak proof](27-peak.md),
Section 3. For bounded $x$ one has $Y=Z_k(x)+O(1/k)$ and
$\alpha=2/3+O(1/k)$. Every bounded prescribed $x$ is attainable for
large $k$ by continuity and the expansion of $X$. At the strict cap
$`u<L(c)`$, the basic count from (6) of that proof, less
$(\lambda_0+\nu)/c+\mathcal C$, is
```math
-x-N_k^+(-x/\alpha)-\psi+O(1/k),\qquad
                  \psi=Y-\lceil Y\rceil+1\in(0,1].           \tag{6}
```
This is an upper bound if another offer has already won. On a row
passing the test of Section 1 it is attained by taking $u$ sufficiently
close to $L(c)$ from below.

For optimization over $c$ the limiting loss is
```math
\mathcal L(k)=\min_{x\in\mathbb R}
\left(x+N_k(-3x/2)+\{Z_k(x)\}\right).                 \tag{7}
```
Both jumps in (7) take their right limits in $x$. More precisely
the loss in (6) is at least $\mathcal L(k)-O(1/k)$ on every fixed
bounded $x$ range. Conversely the minimum in (7) is attainable up
to $O(1/k)$ in (6) on some fixed bounded range. To see this, compare
the exact loss at $x$ with the expression in (7) at $x+M/k$.
For a sufficiently large fixed $M$ the latter index count is no
larger, and the fractional part is at most $\psi+O(1/k)$ since its
argument has increased by $O(1/k)$. In the reverse direction take
the exact loss at $x+M/k$ for a minimizer $x$ of (7). Now the exact
index count is no larger, and $Y$ is strictly above $Z_k(x)$ by
$O(1/k)$, so $`\psi\le\{Z_k(x)\}+O(1/k)`$ even when $Z_k(x)$ is
integral. Only bounded minimizers are needed, as seen below.
This argument includes coincidences of the two jumps.

For even $k$ let $`r=\{Z_k(0)\}`$. Then
```math
\mathcal L(k)=\min(r,(1-r)/\rho).            \tag{8}
```
Indeed $`x<0`$ costs at least $5/3$ before the fractional part.
For $x\ge0$ the minimum occurs at zero or the first wrap of the
fractional part.

For odd $k$ put $`r=\{Z_k(-2/3)\}`$. Then
```math
\mathcal L(k)=
\begin{cases}
\min\big(1/3+r,\ (1-r)/\rho-2/3\big), &0\le r\lt 1-a,\\
\min\big(r-1/3+a,\ 1/3+(1-r)/\rho\big), &1-a\le r\lt 1 .
\end{cases}                                                 \tag{9}
```
Indeed in the exact test $N_k^+(-x/\alpha)$ is $3,1,0$ respectively
on $`(-3\alpha,-\alpha]`$, $`(-\alpha,\alpha]`$, $(\alpha,\infty)$.
In (7) these become $`[-2,-2/3)`$, $`[-2/3,2/3)`$, $`[2/3,\infty)`$.
For $`x<-2`$ the cost is at least $8/3$. On $`[-2,-2/3)`$ the cost
is at least one, which suffices if $`r<a`$. If $r\ge a$ its minimum
is $`1+r-a>1/3+r`$. Thus it remains to compare $x=-2/3$, $x=2/3$
and the first wrap $x=-2/3+(1-r)/\rho$. Subsequent wraps are too
far away. The first wrap occurs at $x=2/3$ exactly when $r=1-a$,
where both formulas give $2/3$. This proves (9).

The two losses are continuous on the phase circle. The even maximum
is $1/(1+\rho)$. The odd maximum is
```math
\frac13+\frac{1-\rho}{1+\rho}=1.0939330605\ldots=2-b .
```
It is the crossing in the first branch of (9), at
$`r=(1-\rho)/(1+\rho)<1-a`$. The second branch is bounded by
$2/3+a$. In particular every row passing the ordinary test with
$t$ additional graphs contributes, after optimizing its shift and
budget in the window, a correction of
$t-\mathcal L(k)+O(1/k)$ above $(\lambda_0+\nu)/c+\mathcal C$.
Here the row count includes no further squarefree class, by
[sparse uniqueness](27-sparse.md).

## 4. Consequences for the upper limit

By Section 2 there are infinitely many passing rows with $t\ge2$.
Section 3 gives $R\ge b$. If $\mathcal I$ is finite, eventually
every row in the bounded peak window has at most three additional
graphs, by the ordinary classifications and the extra count in
[the sparse proof](27-sparse.md). Thus $R\le3$ by (6)–(9).
If $\mathcal I$ is infinite the five-graph rows alone give
$R\ge5-(2-b)=3+b$. Every other row gives at most three in the
limit. Localization in [the peak proof](27-peak.md) and the two
directions of the optimization in Section 3 therefore give (2)
and complete the proof of (1).

In particular $R=5$ is equivalent to the existence of a subsequence
$n\to\infty$ in $\mathcal I$ for which $k=(A_n+1)/2$ is even and
```math
\operatorname{dist}(\rho(k-x_0)+y_0,\mathbb Z)
   \longrightarrow0 .
```
The odd loss is always at least $1/3$, whereas the even loss tends
to zero from either side of its cut point. No equidistribution of
the phases along the Pell sequences is used.
