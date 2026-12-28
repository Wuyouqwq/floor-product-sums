# III A. Stabilization of every maximizing score graph

Use the normalization of [Part I](01-stable.md), and delete
isolated vertices. Let $k_{\rm gr}(c)$ be the first integer from which,
for every $`0\le u<1`$, **every** maximizing edge-score graph has a
realization with label sum $k$ and error at most $u$.
Equivalently, one can generate the graphs by the stable tail rule in
Part I, Section 2. Minimum mass is taken separately for each graph.
Write
```math
\alpha=\sqrt2,\qquad \Lambda=6-2\alpha,\qquad N=\Lambda/c,\qquad
r=\sqrt{2+\delta},\qquad \delta=c/(1-c).
```

**Theorem.** For $j=2,3$ put
```math
\begin{aligned}
m_{j,k}&=\left\lceil\sqrt{2k(k-1)+4j}\right\rceil,\qquad
D_{j,k}=2m_{j,k}^2-(2k-1)^2,\\
l_{j,k}&=1+\max\{a\ge0:\ a\in\mathbb Z,\ a\equiv m_{j,k}\pmod2,\
                     2a^2\le D_{j,k}+1-8j\},\\
T_{j,k}&=(m_{j,k}+1)r/2-\delta l_{j,k}/(2r).
\end{aligned}
```
For any sufficiently large fixed $K$ and all sufficiently small $`c>0`$,
```math
\boxed{\quad
k_{\rm gr}(c)=1+\max\{k\ge K:T_{2,k}\lt k+1\},\qquad
k_0(c)=1+\max\{k\ge K:T_{3,k}\lt k+1\}.\quad}                 \tag{1}
```
In particular $k_{\rm gr}(c)\sim\Lambda/c$. Its sharp fluctuations are
```math
\liminf (N-k_{\rm gr})=\frac{87-48\sqrt2}{14},\qquad
\limsup\sqrt c\,(N-k_{\rm gr})=1+2\sqrt2 .
\tag{2}
```
Its scaled local and averaged laws agree with those of $k_0$ in
[Part III](03-onset.md), Section 5. In those sampling
regimes $`k_{\rm gr}=k_0`$ with probability tending to one. Yet the
full set of subsequential limits is
```math
\boxed{\quad
\operatorname{Lim}_{c\downarrow0}\sqrt c\,(k_{\rm gr}-k_0)
  =\{0\}\ \cup\ [\sqrt2-1,\,2+\sqrt2].\quad}               \tag{3}
```

## 1. A fixed graph at the last transition

Consider any sequence of maximizing graphs without a stable
realization with $c\to0$, $k\to\infty$ and $\liminf ck\ge\Lambda$.
By Part I we can assume $`ck\to\mu\in[\Lambda,16]`$. Fix each graph's
positive edge demands and minimize mass for that graph. The same
edges retain exactly their scores since the original score was
maximal. In particular every mass-decreasing perturbation preserving
all the demands is forbidden. The compactness, shrinking and band
arguments of [Part II](02-transition.md), Section 2,
apply on this basis. We explain the two places where changing a
graph could otherwise be an issue.

If the limiting support is just 1, the argument there gives
$k-o(k)$ exact ones and forces label sum $k$, as desired.
For mixed support use the notation of Part II, (9)–(11). If the least
support value $h$ has $h^2\ge2$, (11) gives a strict score
contradiction. If $h=1$, we still have $w=0$, $M+A=k$. The retained
vertices $G$ have integer band labels $q_i$, coordinates
$`y_i\in[\sqrt{a_{q_i^2}},(1+\delta)q_i]`$ and label sum
$`M=\sum_G q_i`$. Write $`\sigma=\sum_G(y_i-q_i)\gg\delta k`$,
$V=o(k)$ for the discarded mass, $`b_j=f_c((1+\delta)y_j)`$ on the
discarded set $W$, and $`A=\sum_W b_j`$. Put
$`J_i=\sum_W f_c(y_i y_j)-q_i A`$. Then $`J_i<q_i`$ and
```math
B\le C(k)+B_W-C(A)+\sum_G(J_i-C(q_i))\le C(k)+B_W-C(A).
```
Here $B,B_W$ are the full and discarded scores. The last bound is
attainable or exceeded by raising the discarded entries to at least
$`a_{b_j}`$ and appending $M$ ones. This costs at most $O(\delta V)$
beyond $M+V$, less than $\sigma$. By maximality, both inequalities
are equalities. Thus every retained pair scores $`q_iq_j`$,
$`J_i=C(q_i)`$, and the only band labels are 1 and 2. Every retained
1 scores $b_j$ against each $j\in W$, by the componentwise upper bound.

Write $`n_1,n_2`$ for their counts. A retained 2 requires
$2(1+\delta)V\ge2A+1$. Hence
$V-A\ge1/2-o(1)$ and $\sigma\le1/2+o(1)$. It follows that
```math
n_2(\sqrt{4+3\delta}-2)\le \sigma,\qquad
n_2/k\le 2/(3\Lambda)+o(1)\lt 1/4,\qquad n_1\gt  T/2 ,
```
where $T=k+O(1)$ is total mass and $`n_1+2n_2=k-o(k)`$.
Let the smallest coordinate in band 1 be $1+e$. Lower the whole
band to 1 and multiply every other coordinate by $1+e$.
The equalities just proved ensure that every demand persists.
If $`e>0`$ this saves mass since $`n_1>T/2`$. If $e=0$, the edges
at that exact one show that all actual labels sum to $M+A=k$.
Both cases contradict our choice of graph. This resolves the
mixed-support tie.

For a pure support above 1 the inequalities in Part II, (3), force
$\mu=\Lambda$, $u\to1$, and support $`\{\alpha\}`$. Thus there are
$\sim k/\alpha$ exact copies of $r$. The defect bound of Part III,
Section 1, still applies with score at least $C(k)$, giving
$`\sum(ry_i-f_c(ry_i))=o(1)`$ off these copies. The replacement there
strictly improves the score if any remaining label is at least 3.
For labels $0,1,2$ each pair scores at most
$`\lfloor b_i b_j/2\rfloor`$ by the small total error, where now
$`b_i=f_c(ry_i)`$. Thus replacing a label 2 by $r$ and a label 1
by $1/r$ preserves every demand. Zero labels would be isolated.
Minimum mass for this graph gives exactly the two values, with
$l=o(\sqrt k)$ small entries, again by the defect bound.

Conversely such a graph, with $n\sim k/\alpha$ main entries, has
no stable realization. Every edge score is at most two. In a
realization with label sum $k$ there must be at least two positive
labels, since a single label $k$ costs $`k+(k-1)\delta>k+1`$.
Products of positive labels bound the edge scores from below by
Part I. Thus all labels are at most two, with at most one two.
This needs at least $k-1$ nonisolated vertices, more than $n+l$.

## 2. Row tests and fluctuations

Write $m=2n+l-1$ and $D=2m^2-(2k-1)^2$. The gain and price are
```math
\frac{D+1-2(l-1)^2}{8},\qquad
(m+1)r/2-\delta l/(2r).
```
A two-value graph of gain at least $j$ needs $m\ge m_{j,k}$.
At equality its cheapest price is $T_{j,k}$ by parity. The maximum
defining $l_{j,k}$ is nonempty by reduction modulo four of
$m_{j,k}^2-2k(k-1)-4j$, and $l_{j,k}=O(\sqrt k)$.

By Part III there is a strict hit at $ck=\Lambda+o(1)$ for every
small $c$. It gives a graph exception as well, by Section 1 or
simply because the score beats all stable tails. In the last graph
exception Section 1 now applies, so $u\to1$ and the score is at
least $C(k)+2$. As in Part III, the budget implies
$m\le\alpha(k-1/2)+o(1)$, forcing $m=m_{2,k}$.
Conversely a last hit in the first test of (1) forces a graph
exception. Indeed the test implies $ck\le\Lambda+o(1)$ by expanding
its price with $l=O(\sqrt k)$, and the strict hits supply the reverse
bound in the limit. Near $u=1$ the constructed score is at least the
stable one. If the maximum is larger than the stable score there is
already a graph exception. Otherwise the construction is itself a
maximizing graph forbidden by the final paragraph of Section 1.
This proves (1), using Part III for the second formula.

All the open and closed triangle implications of Part III,
Section 3, carry over unchanged. The root threshold has moved by
$O(1/k)$ before rounding, and the same expansion (C) holds for
$T_{2,k}$. Hence the upper fluctuation and laws in (2) follow by
the identical lattice argument. On the bounded scale, writing
$s=N-k$, (C) requires
```math
s\ge \frac{D}{2\Lambda}+\frac{19-5\alpha}4-\alpha l+o(1),
\qquad D\ge15+2(l-1)^2.
```
The quadratic lower bound is minimized over the integers at $l=3$,
$D=23$. This yields (2) after subtracting one. For attainment use
$2k-1+m\alpha=(3+4\alpha)(3+2\alpha)^j$ and choose $s$ just above
the displayed constant, as in Part III, Section 4.

## 3. How far apart can the cutoffs be?

Use the scaled lattice coordinates of Part III,
```math
Y=\frac{2\alpha}{\sqrt c}(m-\alpha(k-1/2)),\qquad
X=\sqrt c\,(N-k)-Y .
```
Bounded sequences of hit points for either test have limits in the
closed positive quadrant. Conversely a point tending into the open
positive quadrant forces both hits. For a hit at bounded scaled
distance from the end, expansion (C) gives
```math
\frac{4(k+1-T_{j,k})}{\sqrt c}=X+o(1),\qquad
\frac{l_{j,k}^2}{k\sqrt c}=Y+o(1).
\tag{4}
```
Here and below we use the corresponding $m_{j,k}$.

Suppose the cutoffs differ, and take $k=k_{\rm gr}-1$, $m=m_{2,k}$,
$l=l_{2,k}$. Its affordable score must be exactly $C(k)+2$, so
```math
D=15+2(l-1)^2 .
```
The case $l=1$ is impossible since norm $-15$ forces both
coefficients divisible by 3. If $l=2$, (4) gives $Y\to0$.
If $l\ge3$, lowering $l$ by two gives gain at least three at the
same numerator. Thus
```math
T_{2,k}\lt k+1\le T_{2,k}+\delta/r ,
```
so $X\to0$. In both cases the first graph hit has a limiting point
on an axis. Under the sampling of Part III, Section 5, this has
probability zero in the limit. Indeed the reduced translations
become uniform and the event of an axial lattice point in a fixed
compact set has measure zero. This proves the equality-in-probability
assertion.

For the possible gaps put $\lambda=1+\alpha$ and take a limiting
phase $t$ with
```math
t^2=\lim \frac{8}{c\lambda^{2i}},\qquad i\ \text{odd},
\qquad 1\le t\le\lambda^2 .
```
The limiting difference lattice in $(X,Y)$ has a basis
$`\mathbf v=(-A,B),\ \mathbf w=(C,-D')`$ with
```math
C=\lambda/t+t/\lambda,\qquad D'=t/\lambda,\qquad
(A,B)=
\begin{cases}
(t-1/t,t),&1\le t\le\lambda,\\
((1-1/\lambda)t-(1+\lambda)/t,(1-1/\lambda)t),
    &\lambda\le t\le\lambda^2 .
\end{cases}
```
At $\lambda$ either basis is valid, and phases $1,\lambda^2$
represent the same lattice. These are the bases of Part III,
Sections 3 and 6. Passing to subsequences preserves all bounded
lattice displacements, which have bounded integral coordinates.

An open-positive displacement from the first graph hit forces a
strict hit. Use $\mathbf v+\mathbf w$, choosing the first basis for
$`1\le t<\lambda`$ and the second for $`\lambda\le t<\lambda^2`$.
Its coordinate sum is respectively $(1+\lambda)/t$ or $\lambda^2/t$,
at most $1+\lambda$. This gives the upper bound in (3).

For the lower bound when the rows differ choose at switch points
the preceding basis, so $`A>0`$. Write $(X,Y)$ now for the limiting
first graph hit. Subtraction of either basis vector cannot give a
point in the open quadrant, since this would be a later graph hit.
Hence $X\le C$, $Y\le B$. The displacement to the last strict hit is
$i'\mathbf v+j'\mathbf w$ with nonnegative coordinate sum. It is
nonzero since the rows differ and the bases converge nonsingularly.
The two basis sums have irrational ratio, so the sum is positive.
Both coefficients are nonnegative. Indeed if $`i'<0`$, then $`j'>0`$
and the new ordinate is at most $`Y-B-D'<0`$. If $`j'<0`$, then $`i'>0`$
and the new abscissa is at most $`X-A-C<0`$. Thus the gap is bounded
below in the limit by the lesser basis sum, at least $1/\lambda$.
This proves the exclusion of all other limits in (3).

## 4. Constructing all the positive gaps

We will place a tie-only row at a prescribed limiting point. Start
from integers satisfying
```math
x=2k-1,\qquad 2m^2-x^2=15+2a^2,\qquad l=a+1\ge3 ,
\qquad a=O(k^{1/4}) .
```
Here $m\equiv a\bmod2$ by the norm, and $m=m_{2,k}$ for all
sufficiently large $k$, since $m-\alpha(k-1/2)=O(k^{-1/2})$.
Set $c$ by the midpoint equation
```math
(m+1)r/2-\delta(l-1)/(2r)=k+1 .
\tag{5}
```
There is a solution with $ck=\Lambda+O(k^{-1/2})$. For bounded $ck$
the left side minus $k$ is $(\alpha-1)/2+ck/4+O(k^{-1/2})$,
so continuity suffices. This makes the graph price strictly
affordable and the price for $l-2$ too high. A strict hit at a
larger numerator is impossible by the budget squeeze in Section 2
(or by applying it to $T_{3,k}$ if feasible). Thus this is a graph
hit and no strict hit. Its limiting point has $X=0$ and ordinate
given by (4).

First take any odd $x_0\ge3$ with
```math
m_0=(x_0^2+23)/8,\qquad a=(x_0^2+7)/8,\qquad
x+\alpha m=(x_0+\alpha m_0)\lambda^{4j}.
```
These satisfy the norm condition and preserve the parity. With the
seed fixed and $j\to\infty$ the tie point tends to $(0,0)$ and the
squared phase equals $`2(x_0+\alpha m_0)/(\Lambda\lambda^2)`$ modulo multiplication
by $\lambda^4$. These phases are dense since the successive seed
ratios tend to one and the seeds tend to infinity.
For $`1<t<\lambda`$ or $`\lambda<t<\lambda^2`$, the basis has
$`0<A<C`$ and $`0<D'<B`$. Every nonzero lattice point in the closed
positive quadrant has both coefficients strictly positive by
inverting the basis matrix. Hence the tie is the last graph hit,
and the next strict hit in order of increasing $X+Y$ is given in the
limit by $\mathbf v+\mathbf w$, which is open-positive.
Here and in the next construction a contrary earlier hit would
subconverge to a disallowed bounded lattice displacement. The
resulting gaps, by closure, fill $`[1,1+\lambda]`$.

It remains to fill $`[1/\lambda,1]`$. Fix $`\lambda<t<\lambda^2`$.
We seek a limiting tie point $(0,Y)$ with
```math
D'\lt Y\lt B .
```
Then the first open hit after it is the displacement $\mathbf w$
of sum $\lambda/t$. Indeed every nonzero displacement
$i'\mathbf v+j'\mathbf w$ ending in the closed quadrant has
$`i'\ge0,\ j'\ge1`$. If $`i'<0`$, the ordinate requires $`j'<0`$ and
the abscissa requires $`|i'|>|j'|`$, impossible since $`Y<B`$ and
$`D'<B`$. If $i'\ge0$ the abscissa gives the claim. Thus again the
tie is the last graph hit.

For the construction use integral seeds
```math
8ab'-x_0^2=15,\qquad m_0=a+b',\qquad l-1=b'-a .
```
In this paragraph the letters $a,b'$ denote the two factors, so
the parameter called $a$ in (5) is now $b'-a$. We require $`b'>a`$.
Write $`Y_0=x_0+\alpha m_0`$. Families of seeds with $Y_0$ growing
quadratically in an integer parameter and with limiting ratio
$(b'-a)/Y_0$ dense in $(0,1/\alpha)$ are elementary. Indeed put
```math
\begin{pmatrix}2a&x_0\\x_0&4b'\end{pmatrix}
  =M^\top\begin{pmatrix}2&1\\1&8\end{pmatrix}M,\qquad
M=\begin{pmatrix}1&4n\\0&1\end{pmatrix}R,
```
where $R\in\mathrm{SL}_2(\mathbb Z)$ is the identity modulo 4
and has bottom row $(p,q)$ with $`0<p/q<1/\alpha`$.
The determinant gives the identity and the congruence gives the
required integrality and odd $x_0$. The leading matrix as $n\to\infty$
is $32n^2(p,q)^\top(p,q)$, so the limiting ratio is
```math
f=\frac{1-\alpha p/q}{\alpha(1+\alpha p/q)} .
```
The slopes are dense. Take $q$ a power of 5, approximate the
desired slope with $p$ divisible by 4 but not 5, then extend to
$R$ by Bézout, adjusting its top right entry modulo 4.

Choose such a family so that
```math
t/\lambda\lt (\Lambda/\alpha) f^2 t^3\lambda
              \lt (1-1/\lambda)t .
```
This is possible since the middle quantity ranges densely from
zero to above the upper endpoint. For odd integers $d\to\infty$
choose the quadratic parameter $n$ so that
$Y_0\sim(\Lambda/2)t^2\lambda^{2d}$. Finally set
```math
x+\alpha m=Y_0\lambda^{2(3d-1)},\qquad l=1+b'-a.
```
Norm and parity persist, $k\sim Y_0\lambda^{2(3d-1)}/4$,
$l\asymp k^{1/4}$, and the odd phase index $i=4d-1$ gives the
chosen $t$. With (5) the ordinate satisfies
```math
Y=\lim\frac{l^2}{k\sqrt c}
  =\frac{\Lambda}{\alpha} f^2 t^3\lambda .
```
This is exactly in the required interval. The gaps $\lambda/t$
now fill the remaining open interval, and closure supplies its
endpoints. This completes (3).

## 5. An exact restriction on the integer gap

Write $`\lambda^i=P_i+\alpha Q_i`$ as in Part III.
For every sufficiently small $c$ the gap $`k_{\rm gr}-k_0`$ is either
zero, a Pell denominator $Q_i$, or a sum $`Q_i+Q_{i+1}`$ of
consecutive Pell denominators.

**Proof.** Otherwise take a sequence of counterexamples and pass to
a limiting basis as in Section 3, with $`A>0`$, choosing the preceding
basis at a switch. The coordinates $i',j'$ of the displacement in
these moving lattice bases are fixed integers after passing to a
subsequence. We already know they are nonnegative.

They are coprime. Otherwise an interior point of the segment joining
the two hit points is a lattice point with a fixed interpolation
fraction in $(0,1)$. The endpoint limiting ordinates differ, since
$B/D'$ is irrational. Both are nonnegative, so the interpolated
ordinate is positive. Thus at the intermediate integer pair $(k,m)$
the largest small count $l$ at gain at least three satisfies
$l/\sqrt{k\sqrt c}\to\sqrt Y$, where $Y$ is the interpolated
limiting ordinate. Indeed $`m^2-2k(k-1)-12=k\sqrt c\,Y+o(k\sqrt c)`$,
and the parity rounding costs at most two. The analogous limit holds
at both endpoints by (4), and all three row indices are asymptotic to
$N$. Strict concavity of the square root gives an intermediate $l$
strictly larger than the interpolation of the two endpoint counts.
Since price is affine in $m,l$ and decreases in $l$, this gives
a strict hit at an intermediate row, impossible.

If either coefficient vanishes the displacement is therefore
$\mathbf v$ or $\mathbf w$. If both are positive and
$\mathbf v+\mathbf w$ reaches the open quadrant from the graph hit,
it is the only possibility by minimality of the gap. These three
displacements give only the asserted integers. In the first basis
their integer row displacements are $`Q_i,Q_{i+1},Q_i+Q_{i+1}`$.
In the second basis they are $`Q_i+Q_{i+1},Q_{i+1},Q_{i+2}`$,
by the exact basis changes of Part III.

The only remaining case is $X=0$, $A=C$ at a switch, with
$j'=i'+s$, $s\ge0$ by the abscissa constraint. If $s=0$ then
$i'=j'=1$ by coprimality. If $s\ge2$, replacing $s$ by 1 gives
an open hit of strictly smaller positive gap, since the new abscissa
is $`C>0`$ and the ordinate increases by $(s-1)D'$. Thus $s=1$.
At $t=\lambda$ the gap limit is $i'\alpha+1\le1+\lambda$, so
$i'=1$ and the row difference is $Q_{i+2}$. At $t=\lambda^2$
it is $i'+1/\lambda\le1+\lambda$, so $1\le i'\le3$.
The row difference is then $`Q_{i+1}+i'Q_{i+2}`$, again of the
claimed form by $`Q_{i+3}=Q_{i+1}+2Q_{i+2}`$.
This contradiction proves the restriction.
