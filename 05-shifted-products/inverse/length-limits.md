# What can one integer determine without knowing the target?

In the [36-family formula](by-length.md) one fixes the target $M$
and then varies the length $L$. Could one instead draw a fixed
collection of lists indexed only by length, independent of the target,
and still obtain one minimizer for every $M$? Even with no regularity
assumption on those lists, the number of rules needed tends to infinity.

Write $`B_c(x)=\sum_{i\lt j}\lfloor x_ix_j+c\rfloor`$ and minimize the
sum of a finite nonnegative list under $B_c(x)\ge M$. Fix $0\lt c\lt1$,
ignore order and zeros, and require one minimizer for each positive
integer $M$. The following counts refer to this same covering problem.

| Count | What a single rule may return |
|---|---|
| $R_{\rm len}(c)$ | For each positive length $L$, at most one list of length $L$ |
| $R_{\rm mult}(c)$ | Choose one value $`u>0`$ for this rule. For each $n\ge0$, at most one list containing exactly $n$ copies of $u$ |
| $R_{\rm line}(c)$ | Arbitrary lists whose frequency vectors all lie on one real affine line |
| $R_1(c)$ | One fixed list with any number of copies of one fixed value appended |

A frequency vector assigns a count to every positive real and has
finite support. Different rules may use different values, directions
or domains. In the first two rows every dependence on the integer
argument is allowed. In particular these are existence results with
no restriction on the length of a formula implementing a rule.

**Theorem.** As $c\downarrow0$ the four counts satisfy
```math
\begin{aligned}
\sqrt c\,R_{\rm len}(c)&\longrightarrow A_{\rm len}
    =0.70000777708\ldots,\\
\sqrt c\,R_{\rm mult}(c)&\longrightarrow A_{\rm mult}
    =0.79383524105\ldots,\\
\sqrt c\,R_{\rm line}(c),\quad\sqrt c\,R_1(c)&\longrightarrow
A=8.26767653998\ldots .
\end{aligned}
```
Section 3 gives exact integrals. Section 5 proves the decimal bounds.
The result for $R_1$ is the [one-multiplicity theorem](plusone/family-count.md).
The new counts use the same classification, including the finite
computations in its proof.

The first two rules need not contain any fixed part. Allowing either
of the two kinds of rule in a single cover is a different problem.
The [index by actual score](by-length.md#7-an-intrinsic-parameter-for-the-whole-sequence-of-answers)
is also different. That index can have large gaps and is unconstrained
by the length or any individual count.

## 1. Two opposite examples at the same shift

Set $c=10^{-6}$, $u=\sqrt{2-c}$, $v=(1-c)/u$. With $n$ copies of
$u$ and $m$ of $v$ the score is $n(n+m-1)$. Write $p=2n+m$.

**One simple rule within a row.** Let $`N=1\,500\,001`$. For every
integer $`0\le z\le546\,817`$ the unique minimizing list at $M=N^2-z$
has
```math
i=\lfloor\sqrt z\rfloor,\qquad
(n,m)=(N-i,2i+1),\qquad L=N+i+1 .
```
There are 740 different lists across 546,818 consecutive targets.
Their sums decrease by $c/u$ whenever $i$ increases by one.

Indeed $C(k)=k(k-1)/2$ with $`k=2\,121\,322`$ gives
$`N^2-C(k)=546\,820`$. Thus $3\le M-C(k)\le k$ and
$1.91\lt ck\lt6-2\sqrt2$. The first possible index is $p=2N+1$
since $z\lt N$. At this index $m$ is odd and
$4B_c=(p-1)^2-(m-1)^2$. The longest feasible list is the one displayed.
Its normalized sum is largest at $i=0$, where
```math
\frac{(2-c)N+1-c}{\sqrt{(1-c)(2-c)}}\lt k+1 .
```
This follows by squaring. The [moving-boundary theorem](nearcritical/line-ties.md)
now gives uniqueness for the unrestricted problem.

**One length can hide many lists.** Keep $`L=1\,500\,002`$ fixed.
At least 264 different targets force different unique lists of this
same length. For example the first three pairs are
$`(1\,500\,001,1),(1\,499\,998,4),(1\,499\,995,7)`$.
The following short check uses only integer arithmetic. It checks
the hypotheses of the same theorem, with $M=n(L-1)$.
The last inequality makes $p$ the first feasible index. At this
score $m\ge1$ is already the largest feasible secondary count there.

~~~python
from math import isqrt
D, L = 10**6, 1_500_002
den = (2*D-1)*(D-1)
hits = 0
for m in range(1, 3000):
    n = L-m
    p, M = 2*n+m, n*(L-1)
    num = (2*D-1)*n+(D-1)*m
    k = isqrt(num*num//den)
    j = M-k*(k-1)//2
    if 191*D <= 100*k and k < 3*D and 3 <= j <= k and 4*M > (p-2)**2:
        hits += 1
assert hits == 264
~~~

## 2. An elementary reason for the divergence

Here is a short lower bound using only row 2. Let
$Q=\sqrt{(2-c)/(1-c)}$. For small positive $c$ put
```math
\begin{aligned}
A_c&=\{n:2\le\sqrt2cn\le2.1,\quad .90\lt\{nQ\}\lt.93\},\\
D_c&=\{m:1\le m\le1/\sqrt c,\quad 0\lt\{m/Q\}\lt.05\}.
\end{aligned}
```
Every pair in the entire rectangle $`A_c\times D_c`$ is forced at its
own score $M=n(n+m-1)$. Indeed let $T=nQ+m/Q$, $k=\lfloor T\rfloor$,
$\lambda=\sqrt2cn$, and $\rho=(1+\sqrt{1+8M})/2$. Uniform expansion gives
```math
T-\rho=\frac{\sqrt2-1}{2}+\frac{\lambda}{4}
                 +\frac{cm^2}{4\lambda}+O(\sqrt c).
```
For example one obtains the last term by expanding
$4M=(2n+m-1)^2-(m-1)^2$. Thus $.70\lt T-\rho\lt.87$ whereas
$.90\lt T-k\lt.98$. Consequently $C(k)+3\le M\le C(k+1)$,
$ck=\lambda+O(\sqrt c)$ and $`4M>(2n+m-2)^2`$ for small $c$.
The moving-boundary theorem again gives uniqueness.

There are $\asymp1/c$ choices of $n$ and $\asymp1/\sqrt c$ choices
of $m$. To see this directly, the rotations have steps tending to
$\sqrt2$ and $1/\sqrt2$. Every fixed nonconstant Fourier mode has a
bounded geometric sum on either interval, independently of its start.
Thus the proportions tend to the two interval widths.

There are $\asymp c^{-3/2}$ forced lists, but only $O(c^{-1})$
different lengths, or values of any one count. An affine line also
meets this rectangle in at most $O(c^{-1})$ points. This proves the
order $c^{-1/2}$ for all three lower bounds. Their upper bounds follow
from the known result for $R_1$.

## 3. Exact leading constants

Use the notation
```math
\mathcal D=\{1,2,3,5,6,7\},\qquad
(m_2,m_3,m_5,m_6,m_7)=(1,1,2,3,3),\qquad
b_d=\frac{\sqrt d-1}{2},\quad
L_d(\lambda)=b_d+\frac{d-1}{2d}\lambda .
```
Here $L_d(\lambda)$ is a limiting price offset. We write $N$ for
the total length to avoid confusion. Set $`[y]_0^1=\min(1,\max(0,y))`$
and, for $`d>1`$ in $\mathcal D$, define
```math
J_d(\lambda)=\sqrt{2d\lambda}
\int_0^{d^{-1/4}}\prod_{\substack{e\in\mathcal D\\e\ne d}}
\left[1-\sqrt e\big(L_d(\lambda)+t^2-L_e(\lambda)\big)\right]_0^1\,dt .
```
The two constants are
```math
\boxed{\displaystyle
A_{\rm len}=\max_{s\ge0}\sum_{d\gt 1}m_dJ_d(\sqrt d\,s),\qquad
A_{\rm mult}=\sum_{d\gt 1}m_d\max_{\lambda\ge0}J_d(\lambda).}
```
The functions are continuous and vanish for $\lambda\ge4$ because
of the factor with $e=1$. The difference between the two maxima
has a concrete meaning. Lists from different rows compete for the
same length. A specified main value belongs to a single row.

### Counting at one fixed length or one fixed main count

We use [the tail classification](plusone/family-count.md#1-which-tails-must-be-counted)
and [the six-row theorem](plusone/inverse-switches.md#1-the-six-curves).
For clarity, take one representative for each score plateau, chosen
at its right endpoint. This is a minimizing list for its own actual
score. Apart from a bounded number of fixed-tail families, these
representatives can be chosen from the following cells. An entry
$(h,g,I)$ gives height, internal score and the word of intermediate
digits. Choose $24$ in the last row when $33$ ties it.

| $d$ | Cells |
|---|---|
| 2, 3 | $(0,0,\varnothing)$ |
| 5 | $(0,0,\varnothing),(3,1,23)$ |
| 6 | $(0,0,\varnothing),(3,1,23),(4,2,223)$ |
| 7 | $(0,0,\varnothing),(4,1,24),(5,2,224)$ |

With digits $i$ standing for $(i-c)/\sqrt{d-c}$, use $n$ digits $d$,
the word $I$ and enough digits 1 to make the total weight of the
nonprincipal digits $\nu$. The number of 1's is $\nu-\sum I$.
Thus, for small $c$,
```math
p=dn+\nu,\quad N=n+\nu-h,\quad
B=dC(n)+n\nu+g,\quad
T=\frac{p-cN}{\sqrt{(1-c)(d-c)}} .
```
Here $T$ is the normalized sum. The [tail bounds](plusone/family-count.md#2-an-upper-bound-with-bounded-additive-error)
give $c\rho\le4+o(1)$ and $\nu=O(\sqrt\rho)$ on the selected
nonstable lists, where $\rho=(1+\sqrt{1+8B})/2$. Bounded $\nu$
requires only $O(1)$ additional fixed-tail families.

Fix a cell. Either hold $n$ fixed and let $`c\sqrt d\,n\to\lambda>0`$,
or hold $N$ fixed and let $`c\sqrt d\,N\to\lambda>0`$.
These integers may vary with $c$ but stay fixed while counting $\nu$.
The number of necessary lists from the cell, multiplied by $\sqrt c$,
tends to $J_d(\lambda)$. More precisely the same limit holds as
an upper bound for the chosen representatives and a lower bound for
distinct forced targets whose **every** minimizer has the prescribed
$d,n,\nu,h$. We prove both at once.

Write $`x=\sqrt c\,\nu`$ and $w=x^2/(2d\lambda)$. On bounded $x$ intervals,
$c\rho=\lambda+o(1)$ and
```math
\rho=\frac p{\sqrt d}-b_d-w+o(1),\qquad
T-\rho=L_d(\lambda)+w+o(1).
```
These follow from $2dB=p(p-d)-\nu(\nu-d)+2dg$ and the formula for $T$.
If $`w>1/\sqrt d`$ by a fixed margin, the previous index $p-1$
already qualifies and is strictly cheaper. Indeed its ordinary score
is $H_d(p-1)$, with $H_d(p-1)-B=(w-1/\sqrt d)\rho+o(\rho)$,
and the displacement of $T$ from $p\sqrt{(d-c)/(1-c)}/d$
is $O(\sqrt c)$. If $0\lt w\lt1/\sqrt d$ away from both ends,
the ordinary index is $p$, with both score gaps comparable to $\rho$.

For $e\ne d$ put $`\theta_e=\{\sqrt e(\rho+b_e)\}`$.
On any fixed $x$ interval the joint counting measure of
$`(x,(\theta_e)_{e\ne d})`$, with weight $\sqrt c$ per $\nu$, converges
to $dx$ times uniform probability on the five-dimensional unit cube.
In fact $\sqrt e(\rho+b_e)$ is a constant depending on the fixed
integer, plus
```math
\begin{cases}
  \nu\sqrt{e/d} & \text{at fixed } n,\\
  -(d-1)\nu\sqrt{e/d} & \text{at fixed } N
\end{cases}
\quad +\sqrt e(b_e-b_d-w)+o(1).
```
The numbers $1,\sqrt{e/d}$ for $e\ne d$ are rationally independent.
Multiplication by $\sqrt d$ gives distinct squarefree radicals,
independent by sign changes in their multiquadratic field.
Each nonconstant Fourier mode therefore sums to $O(1)$ before the
continuous translation in $x$, uniformly in the starting phase.
Partition the $x$ interval into small pieces to freeze that translation,
then let the mesh tend to zero. This proves the claim even for a
sequence of moving main counts or lengths.

Outside arbitrarily small neighborhoods of phase boundaries, every
row now satisfies the uniform gap condition of the six-row theorem.
Its other normalized sums minus $\rho$ are
$`L_e(\lambda)+(1-\theta_e)/\sqrt e+o(1)`$.
The proposed cell wins if
```math
L_d(\lambda)+w
      \lt L_e(\lambda)+(1-\theta_e)/\sqrt e
      \qquad(e\ne d)
```
with positive margins. If a comparison fails by a positive margin
it loses. In the winning case [the fixed-height argument](plusone/family-count.md#4-why-varying-a-different-multiplicity-cannot-save-families)
forces $n,\nu,h$ for every minimizer at $B$. In brief, the last
unmodified weight reaching $B$ is $\nu$ if $g=0$, and $\nu-d$
if $`g>0`$. In the latter case the least height giving bonus $g$ at
$\nu$ is exactly the tabulated $h\le d-2$, strictly improving on
the unmodified choice. In the former case the next weight loses
$\nu$ points and a bounded word cannot recover them.

All discarded boundaries have product measure zero. First take
$c\downarrow0$ off fixed small neighborhoods, then shrink them.
Integrating the five independent phase inequalities and substituting
$`x=\sqrt{2d\lambda}\,t`$ gives exactly $J_d(\lambda)$. At $\lambda=0$
the upper bound tends to zero from $\nu=O(\sqrt\rho)$, since
$\rho=O(N)=O(n+1)$ for the selected large-weight lists.
This sequential argument is uniform on compact ranges of the
scaled fixed integer. Failure of uniformity would give a subsequence
with a convergent scaled integer and violate the corresponding limit.

## 4. From fixed integers to the three covers

**Length.** Any two forced profiles at the same $N$ but from different
cells or different $\nu$ have disjoint sets of minimizers.
For a fixed row the tail determines $\nu,h$, and different cells
have different heights. For distinct rows the possible positive
values are disjoint at sufficiently small shifts, since their
limits $i/\sqrt d$ are disjoint. Thus for fixed $cN\to s$ the lower
bound is the sum of the cell counts at $`\lambda=\sqrt d\,s`$.
For the upper bound take the selected representatives. At each $N$
put them in an arbitrary order and assign the $j$-th one to rule $j$.
Only the largest count across lengths is needed. A bounded number
of fixed-tail families contributes $O(1)$ at each length.
The relevant nonstable lengths satisfy $cN=O(1)$. Taking a convergent
subsequence at a maximizing length proves the formula for
$A_{\rm len}$.

**One specified multiplicity.** For each cell repeat the assignment
at fixed $n$ instead of $N$. Use $s_d=\sqrt{d-c}$ as the specified
value. This gives the sum of the separate upper bounds, since $n$
may peak in different ranges for different $d$.

For the lower bound take a short fixed interval about a maximizer of
$J_d$, inside $(0,4)$. For every one of the $\asymp c^{-1}$ main
counts there, the number of distinct forced profiles is at least
$`(m_d\max J_d-\epsilon/2)/\sqrt c`$ for small enough $c$.
One rule specifying $s_d$ can supply at most one of them for each $n$.
Any other rule, over the **whole interval**, can supply only
$O(c^{-1/2})$ profiles. Its specified count can range only from zero
to the largest tail size, which is $O(c^{-1/2})$. By the upper bound
there are $O(c^{-1/2})$ rules in a minimum cover. The other rules
therefore supply at most $O(c^{-1})$ profiles in total. With fewer than
$`(m_d\max J_d-\epsilon)/\sqrt c`$ rules specifying $s_d$, at least
$\epsilon/(2\sqrt c)$ profiles per main count would remain. That
would require order $c^{-3/2}$ profiles to be supplied by the other
rules. This is impossible. Sum over $d$ and let
$\epsilon$ decrease to zero.

**Arbitrary affine lines.** It suffices to revisit
[the forcing argument](plusone/family-count.md#3-forcing-every-interior-label-sum-at-the-same-shift).
For each of its interior triples $(d,\nu,g)$ there are
$\gg_\epsilon c^{-1}$ different forced main counts. For a fixed triple
the possible vectors all lie on a bounded number of lines parallel
to the main-count axis, one for each allowed fixed tail. These lines
are distinct across triples because the tail determines $\nu,h$
and hence the cell. A covering line distinct from all these lines
meets each in at most one point. Even $O(c^{-1/2})$ such lines
cannot cover one triple. Thus each triple needs a line coinciding
with one of its own. Their number gives the original lower constant
$A$ as $\epsilon$ decreases to zero. The matching upper bound is
$R_1(c)$.

The same argument works for arbitrary rational parametrizations of
the frequency vector with each numerator and denominator of degree
at most $D(c)$, where $1\le D(c)=o(c^{-1/2})$. If the image does not lie on a given
fixed-tail line, at least one nonprincipal coordinate differs from
its required constant by a nonzero rational function. There are at
most $D(c)$ parameter values at which this difference vanishes.
The product of that degree bound with the available number of rules
is still $o(c^{-1})$. In particular a fixed collection of polynomial
curves cannot replace the dependence on $M$ in (1) of the length formula.

## 5. Why the two decimals are reliable

The [short enclosure program](length_constants.py) proves
```math
\begin{aligned}
0.7000077770898 &\lt A_{\rm len}\lt 0.7000077770900,\\
0.793835241052 &\lt A_{\rm mult}\lt 0.793835241054.
\end{aligned}
```
It uses integers and rational arithmetic. Decimal printouts describe
sample values. The inequalities are checked before conversion to floats.
The first constant in particular is strictly greater than $7/10$.

**Log concavity of each summand.** The integrand is jointly log
concave in $\lambda,t$ on its positive set. Each factor there is
the minimum of 1 and a concave quadratic. The positive set is convex
and we extend the product by zero outside it.
For completeness let $f_i(t)$ be two nonzero sections with integrals
$G_i$. Use their increasing quantiles $q_i(u)$ for $0\lt u\lt1$.
Then $`f_i(q_i)q_i'=G_i`$. At an interpolated argument of weight
$\theta$ integrate using $`q=(1-\theta)q_0+\theta q_1`$. The image
of this increasing map is inside the new support. Joint log
concavity for the integrand and the weighted arithmetic-geometric
mean inequality for $q'$ give
```math
G_\theta\ge\int_0^1
f_0(q_0)^{1-\theta} f_1(q_1)^\theta
(q_0')^{1-\theta}(q_1')^\theta\,du
=G_0^{1-\theta}G_1^\theta .
```
Multiplication by $\sqrt{2d\lambda}$ preserves log concavity.
The sum over different rows need not be treated as log concave.

**Enclosing a sample.** In $v=t^2$ each clipped factor is
$`[1+w(z-v)]_0^1`$ with $w=\sqrt e$, $`z=L_e-L_d`$.
It increases with $z$ and decreases with $w$. Round the radicals
outwards in the corresponding directions. Up to
$\min(d^{-1/2},\min_e(z+1/w))$ split the integral at the positive
breaks $z$. Each piece is a polynomial in $v$ of degree at most
five. Integrate $v^j$ in $dt$ using $v^j\sqrt v/(2j+1)$ and round
the remaining square roots outwards with integer square roots.

**Enclosing a whole interval.** For one summand let $x$ be an upper
bound at $a$ and $`y>0`$ a lower bound at $a-h$. For $0\le u\le1$
log concavity bounds its value at $a+uh$ by $x^{1+u}y^{-u}$.
If $x=0$ the summand has already vanished, since it is positive
near zero and its support is an interval. The sum of the nonzero
exponential bounds is convex in $u$. It suffices to check its two
endpoints, using $x$ and $x^2/y$ for each summand. Bisect any interval
whose bound is not yet close enough to the best lower bound.
For $0\lt s\le 2^{-40}$ the entire sum is bounded by $10\sqrt{14s}$.
For $s\ge4$ every term vanishes. These observations cover the two
unbounded ends.
