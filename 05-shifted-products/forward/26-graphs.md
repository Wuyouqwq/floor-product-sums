# XXVI A. All maximizing score graphs and all limiting shapes

Use [Part I](01-stable.md). Work at normalized budget $T=k+u$,
$`0<c<1`$, $`0\le u<1`$. Put $B=\widehat F_c(T)$, $j=B-C(k)$,
$a_b=b+(b-1)\delta$ for $b\ge1$, $a_0=0$, $`z_b=\sqrt{a_b}`$,
$\delta=c/(1-c)$. A score graph records all positive edge scores
$`f_c(y_i y_l)`$. Drop isolates and identify isomorphic weighted graphs.
Write $\mathcal N_c(k,u)$ for their number among **all** maximizers.
A graph is counted even if its least possible mass exceeds that of
another maximizing graph.

**Main conclusions.** Each graph gives exactly one connected component
of the sorted optimizer space, for either form of the budget constraint.
There is an explicit generation rule from row $10^{12}$, with at most
five families whose number of members at one budget can be unbounded.
The large cutoff is sufficient. It does not apply to the much earlier
value formula of [Part XIX](19-main.md). A finite, slower rule covers
every smaller budget as well. We also determine all limiting mass
distributions. In particular genuine mixtures survive at optimal score
even though least-mass maximizers have only pure limits.

## 1. Graphs, components and individual minima

Represent each list by a nonincreasing sequence with finite support,
in the $\ell^1$ metric. Sorting the coordinates sorts the weighted
degrees in decreasing order. Indeed two corresponding rows off the
mutual edge are ordered term by term. Equal degrees force equality
there, so swapping the two vertices is an automorphism. Thus an
unlabeled graph fixes the **entire sorted score matrix**, padded by
zeros.

At a maximum it suffices to impose the lower bounds
$`y_i y_l\ge a_{q_{il}}`$ on its positive demands $q_{il}$.
No edge can score higher and no new edge can appear within the
budget. These constraints are convex on nonnegative coordinates by
concavity of the geometric mean. Sortedness, finite support and the
sum condition also persist under ordinary line segments. The fiber
of a fixed graph is consequently convex. With maximum score $B$
there are at most $2B$ nonisolated vertices. Each fiber is relatively
closed by the same finite lower bounds, and there are only finitely
many fibers. Hence they are exactly the connected components. Scaling
up to exhaust a positive budget preserves the graph by maximality.
For the empty graph and score zero the whole feasible space is one
component.

The **canonical list** of a graph is its realization of least total
mass. It exists by compactness after dropping isolates and restricting
to a feasible mass bound. On its vertices use logarithmic coordinates.
All constraints are affine and the sum of exponentials is strictly
convex, proving uniqueness. At a jump price where $B$ is the new
maximum, every maximizer is a minimum-mass list for the target $B$.
If the jump skips a target $M$, minimizers for $M$ can also include
lists of scores strictly below $B$. On a plateau more components can
appear as the budget increases.

These observations give a finite rule at **every** budget. Compute
$B$ by [Part VIII, §8](08-effective.md). Generate graphs of score
$B$ without isolates on at most $2B$ vertices, retaining exactly
those whose canonical mass is at most $T$. The same calculation
works for the bounded tail problems below with extra lower bounds
on individual coordinates. Enumerate all sets of tight constraints.
Along a component of tight edges the variables are positive multiples
of $x$ or $1/x$, with known coefficients. An odd cycle or tight
individual bound fixes $x$. Otherwise minimize $A x+D/x$ at
$\sqrt{D/A}$ since any remaining constraints are strict at the
true active set. A singleton without a tight lower bound cannot occur
at the minimum. Check consistency, positivity, and all inequalities
before accepting. This is finite and exact, for example in real
algebraic arithmetic for rational parameters.

## 2. The large-row rule

For $k\ge10^{12}$ use the following list. In every step check that
the prescribed scores total $B$, that the construction fits, and
that multiplicities are nonnegative integers. Remove isomorphic
duplicates. Feasibility and the score test alone establish sufficiency.

* **Stable realizations.** Take the labeled tails of
  [Part I A](01-zero.md), [Part I B](01-one.md) and
  [Part I, Theorem 2](01-stable.md) at gain $j=P_c(u)$, with
  label sum $A\le k$ and error at most $u$. Respect the stated
  open endpoints. Complete with $k-A$ ones. Inactive lows are
  either isolated or indistinguishable from added ones. If
  $k\ge1+16/c$ stop here.
* **Five families.** Use the five rows of [Part B](26-mixed.md),
  with $m\ge1$, $n=k-2m-b-t\ge0$, and their clipped prices.
  These include all one-odd end cases of [Part C](26-four.md).
* **Fourth root with at least three odd labels.** In the notation
  of Part C, use numerator $2k+1$, at most 17 tail vertices,
  labels at most 11 and tail demands at most 22. Apply the two
  tests in its §4.3.
* **Ordinary nonsquare columns.** For $`d\in\mathcal D=\{2,3,5,6,7\}`$
  put $p=\lfloor dT/z_d\rfloor$. Use numerator $p$ and the tests
  in [Part D](26-ordinary.md), §4. There are at most 37 tail vertices,
  labels at most 33 and tail demands at most 165, with smaller bounds
  in the individual rows.
* **Extra nonsquare columns.** For each $d\in\mathcal D$, use
  numerator $p+1$ with the integer words in [Part E](26-extra.md),
  §2. Impose its cap $n+dq\le p+1$. The number of unit digits can
  grow. After they are removed the search is bounded absolutely.

The two finite tail searches are upper cutoffs. They need no assumption
about a list being globally cheapest. Below we explain carefully which
steps of the earlier value arguments carry over to a particular graph.

## 3. An effective reduction to the integer or nonsquare cases

Take the canonical realization, of mass $S\le T$. We have $S\ge k$.
Indeed for $`B>0`$, sample two coordinates successively without
replacement with probabilities proportional to remaining mass.
An unordered pair of product at least one has probability at least
$`2y_i y_l/(S(S-1))`$, by the harmonic mean bound and $`y_i+y_l\ge2`$.
Summing gives $2B\le S(S-1)$, as in
[the seven-rows argument](../inverse/seven-rows.md). Also
$D=S^2-2B\le3k+1$. Every positive graph demand still holds exactly
in score. There are nonnegative multipliers on tight edges with incident
sum $y_i$ at each vertex, by the optimality conditions in logarithmic
coordinates with strict feasibility. The graph maximizes at its own
mass and at $T$.

Part I covers $k\ge1+16/c$. Otherwise $`ck<16.001`$.
If $ck\ge2.59$, [Part III B, §1](03-graph-onset.md) gives either
a stable realization or $m$ entries $z_2$ and $l$ entries $1/z_2$.
In the latter case $l/z_2\le\sqrt D$ by the losses and diagonals below
one. Thus $P=2m+l$ satisfies $`P-2T/z_2\le cl/(2-c)<1`$.
Its score is at most $H_2(P)$, so $P\ge\lfloor2T/z_2\rfloor$
by the ordinary reference. These are already the two listed columns.

Suppose then $`ck<2.59`$, so $`\delta<4/k`$. Use §§1–3 and the first
part of §4 of [the first-block proof](../inverse/maxgain/first-anchor.md),
ending at its outside mass bound of 22000. They require just the
comparisons with $`C(k),H_d(\lfloor dS/z_d\rfloor)`$, the defect bound
and the tight-edge multipliers just verified. In particular the
estimate of the rows omitted from a block uses their possible tight
neighbors, which applies to a minimum for each graph. The two
outcomes are

1. exact copies of some $z_d$, $d\in\mathcal D$, of mass at least
   $k/10$, or
2. bands $`[1,1+\delta]`$ and $`[z_4,2(1+\delta)]`$ with mass
   $V\le22000$ outside them.

We do not use the exclusion of more expensive graphs at equal score
in a least-mass argument.

### The exact nonsquare block

Remove all $m$ copies of $z=z_d$. Put $`b_i=f_c(zy_i)`$ on the
tail, $A=\sum b_i$, $P=dm+A$, $p=\lfloor dT/z\rfloor$. Use the
mixed scale from [the nonsquare reduction](../inverse/maxgain/mixed-rescaling.md)
```math
t_i=\begin{cases}zy_i&b_i\lt d,\\dy_i/z&b_i\ge d,\end{cases}
\quad e_i=t_i-b_i,\quad E=\sum e_i,\quad U=\sum_{b_i\lt d}t_i,
\quad \gamma=1-d/z^2 .
```
In particular $e_i\ge0$ and $`d q_{il}\le t_i t_l`$ on tail
edges. Sections 1–2 there give
```math
P=p\ \text{or}\ p+1,\quad
E\le dT/z-P+\gamma U\lt 1.001,\quad U\lt 127\sqrt k,\quad
\gamma U\lt .001 .
```
All the upper mass inequalities hold with $T$ as budget because
$S\le T$. The lower comparison at $p$ holds by maximality at
$T$. Those sections use the multipliers only to bound the mass
of label $d$ vertices by their possible tight neighbors.

On the extra branch $`E<.001`$. In §3 of that reduction the split
of labels above $d$ gives a **strict score improvement** if any
occur. In detail, for their label sum $`W'>0`$ the pair losses in
the split are at most $`(10/9)W'E+W'E+E^2<W'/8`$ and the internal
gain at least $W'/(d+1)$. Thus all labels are at most $d$, and
no pair can exceed its integer score. Lowering to the thresholds
$`a_{b_i}/z`$ preserves every demand by the low-label identity of
[Part II](02-transition.md), §3. Zeros are isolated and a $d$ is
already a main copy. This gives precisely the word search of Part E.

On the ordinary branch we need $`E_{\rm raw}=\sum(zy_i-b_i)\le1.001`$
in the **original** scale of Part D. The mixed estimate alone does
not say this. Write $Z=5\sqrt k$, an upper bound for all $t_i$.
Equations (3)–(5) in the same reduction give
```math
\sum b_i(b_i-d-2E)\le E^2,\quad
n_b\lt 6\sqrt k\ (1\le b\le d+2,\ d\nmid b^2),\qquad
n_d\lt 26\sqrt k ,
```
where $n_b$ denotes the number of occurrences of $b$.
The only remaining small label is 4 at $d=2$.
If present, let $e$ be its least error in this mixed scale.
Then $e\ge2\gamma$ by $`zy_i\ge a_4`$. Replacing the vertex by
two main copies gives an internal gain two at no extra cost.
Thus at most two partners must supply at least two units of old
surplus in total. Each surplus is at most $2e_l+eZ/2$.
Consequently $E\ge 1-eZ/2+(n_4-2)e$. Since $`E<1+\gamma U`$
and $U\le n_1+E$, we get
```math
n_4\lt 2+Z/2+U/2\lt 6\sqrt k .
```
The labels through $d+2$ now sum to less than $700\sqrt k$.
Their negative contribution in the square-sum inequality is at
most $10\cdot700\sqrt k$. Each larger label contributes at least
$.998 b_i$. Therefore $`A<10^4\sqrt k`$.
The unscaled budget inequality gives
$`E_{\rm raw}<1+\delta(A+1)<1.001`$. This proves applicability
of Part D including its original scale.

### Two integer bands

Use the actual two bands, and let $\sigma$ be the mass of their
entries above the sum of their labels 1 and 2. When the second band
has mass at most $.01k$, the nonunit part of the first band has no
internal tight edge and no tight edge to a unit. Thus the mass off
the exact ones is at most $`2(.01k+V)<.021k`$. The losses against
the exact ones imply $`\sum(y_i-f_c(y_i))<2`$. Their label sum over
the list is $k$ or $k-1$. The latter can improve on $C(k-1)$
by at most $2(.021k)$ by expanding the products off the exact
ones, an impossibility. This yields a stable realization.

Suppose the second band has mass above $.01k$ and the first has
mass at least $10^{-6}k$. Now
$`\sigma>.002\delta k`$ by $`z_4-2=3\delta/(z_4+2)`$.
Give the outside entries labels $`b_i=f_c((1+\delta)y_i)`$
with sum $A\le(1+\delta)V$. Write $M$ for the band label sum and
$r=k-M-A$. Then
```math
M+A\le S-\sigma+\delta V\lt k+1,\qquad
(1+\delta)V-A\le u+r-\sigma+\delta V\lt r+1.
```
For a band member of label $q$, the outside row score exceeds
$qA$ by at most $qr+C(q)$, using integrality and the last
bound. For $q=1$ the excess is at most zero by the labels
themselves. Band pairs score at most their label products. If
$m_1$ is the number in the first band, the total therefore satisfies
```math
B\le C(k-r)+Mr-m_1r+V^2/2-C(A).
```
For $r\ge1$, the last difference is at most
$(r+2)(V+1)$ since $`V-A<r+1`$ and $A\le(1+\delta)V$.
This cannot offset $m_1r$ since $`m_1>.99\cdot10^{-6}k`$ and
$V\le22000$. Thus $r=0$.

Keep the actual outside score in the preceding inequality. Raising
outside entries to at least $`a_{b_i}`$ and substituting $M$ ones
for the bands costs at most $2\delta V$ against a saving $\sigma$.
It attains the upper score bound, so all row comparisons must be
equalities. This is precisely the starting point in Part B. To
check its strict margins, $`\sigma>c(A+1)`$, and the extra lift
of its exceptional vertex to $`\max(b+1/2,a_{2b+1}/a_2)`$ costs
at most $2\delta(b+1)$ beyond its original value since the
original error is at least $(1-c)/2$. Even with the five added
twos the cost is less than $\sigma$. Part I provides the strict
bounds $.815,.945$ there by substitution at $`\delta<4/k`$.
The arithmetic reduction proves the five-family assertion.

Finally suppose the first band has mass below $10^{-6}k$.
All members of the second band strictly above $z_4$ have no
tight edge inside that band. Hence the mass outside the exact
copies is at most $`2(10^{-6}k+V)<2.1\cdot10^{-6}k`$.
[The integer comparison, §3](../inverse/maxgain/integer-catalogue.md)
through its bound $`E<.829`$ now applies with $B\ge C(k)$ and
with the same $D$. For clarity, write $m$ for the number of exact
copies, $A$ for the remaining label sum against $z_4$ and $E$
for the remaining error in those units. Then $`m>.49999k`$,
$`A<4.3\cdot10^{-6}k`$, $`E<3.01`$. At $P=4m+A$ the score and
mass bounds there give
```math
C(k)\le B\lt P(P-4)/8+10^{-5}k,\qquad
2T\ge2S\gt P+E+.73ck.
```
Thus $P=2k+1$, $`ck<2`$ and $`B-C(k)<10^{-5}k`$.
The root-two comparison there gives
$u\le\sqrt2-1/2+ck/4+20/k+10^{-5}$, hence
$`E<2\sqrt2-2-.23ck+40/k+2\cdot10^{-5}<.829`$.
Apply Part C. With one odd label the two patterns in its table are
already the clipped endpoints $(b,t)=(0,0),(1,0),(1,1)$ in Part B.
With three or more the bounded search applies. This completes the
effective proof.

## 4. All limiting shapes

Let $k\to\infty$, $`c>0`$, $`ck\to\lambda<\infty`$, $u\to u_0$.
We use the probability measure
$`\mu_y=(\sum y_i)^{-1}\sum y_i\,\delta_{y_i}`$. Here $\delta_x$
denotes a point mass. Put
```math
\begin{gathered}
 g_d=(\sqrt d-1)/2+\lambda(d-1)/(2d),\quad
 \Gamma=\sqrt2-1/2+\lambda/4,\quad
 L_j=1/2+j/6+3\lambda/8,\\
 t_1=13/\sqrt5-5,\quad t_2=4\sqrt5-8,\quad
 U_0=\min(t_1,L_1),\quad U_1=\min(t_2,L_2),\quad
 U_2=\min(1,\Gamma),\qquad g(x)=\min(x,1/8+x/2).
\end{gathered}
```
The complete possibilities, allowing the sequence to be chosen, are
as follows. Empty intervals allow no sequence. The term “gain”
here always means $B-C(k)$.

| Limiting measure | Gain or pattern | Condition |
|---|---|---|
| $\delta_1$ | 0 | $`0\le u_0\le U_0`$ |
| $\delta_1$ | 1 | $`t_1\le u_0\le U_1`$ |
| $\delta_1$ | 2 | $`t_2\le u_0\le U_2`$ |
| $\delta_2$ | $j=0,1,2$ | $`L_j\le u_0\le U_j`$ |
| $`(1-2\rho)\delta_1+2\rho\delta_2`$, $`0<\rho<1/2`$ | a row $(b,t)$ of Part B | $`\tau_{bt}+\lambda g(\rho)\le u_0\le U_j`$ |
| $\delta_{\sqrt d}$, $d\in\mathcal D$ | unrestricted | $`g_d\le\min(u_0,\Gamma)`$ |

Here $`U_0,U_1<\Gamma`$ by Part B. For the last row the refined
condition with a prescribed extra-tail size is in Part E. For a
fixed sequence at the lower mixed boundary including $\lambda=0$
use Part B, (5). If $ck\to\infty$, the only limit is $\delta_1$.

To see that these assertions apply to **all** realizations, match a
given optimizer $y$ to its graph minimum $x$, padding by zeros.
The vector of geometric means is feasible for the demands. Thus
```math
\sum(\sqrt{x_i}-\sqrt{y_i})^2
  \le \sum y_i-\sum x_i\le1,\qquad
\sum|x_i-y_i|\le 2\sqrt{k+1}.
```
On bounded coordinates the measures therefore agree asymptotically
on Lipschitz tests of compact support. Both families are tight by
$`\sum y_i^2,\sum x_i^2\le3k+1`$. So the limits coincide, including
in the presence of arbitrarily many isolates.

For canonical lists the band comparisons of
[Part II, §2](02-transition.md) and the equality argument of
[Part III A, §1](03-graphs.md) give exactly the pure supports
$1,\sqrt2,\ldots,\sqrt7$ and the possible mixtures on $`\{1,2\}`$.
Here one stops before invoking global minimum mass or the late-row
hypothesis. In detail, the products of any two support points must
be integers by the defect estimate. In a mixture the strict slack
of (10)–(11) in Part II excludes least support above 1. When the least
support point is 1 the row equalities force $`C(q)<q`$, so only 1 and 2
remain. In a pure limit the shrinking in that section preserves all
demands, giving exact main copies of mass $k-o(k)$.
The score comparisons (3), (8) exclude larger roots, including
$\sqrt8$ by comparing with the halved numerator at the second
root. They imply the last necessary condition. Part E realizes
it even using just the extra column. Parts B and C settle the
mixtures and the point mass at 2, respectively.

For pure support at 1 the $k-o(k)$ exact ones force label sum $k$
as in §3. Therefore $j=P_c(u)$. The next stable and fourth-root
offers preclude exceeding $U_j$ for $j=0,1$, and (8) in Part II
gives $u_0\le\Gamma$ for any bounded gain. Conversely at a strict
interior point take the corresponding fixed stable construction
and use the open phase intervals of Part B to suppress all five
nonsquare columns. The fourth root cannot exceed $j$.
Approximate boundary points by interior ones, varying $\lambda$
slightly upward when necessary. For $ck\to\infty$ one may use
Part I directly since the total mass off the exact ones in a
graph minimum is $O(1+1/c)=o(k)$.

## 5. A uniform formula for the number of components

Set
```math
\mathcal T_0=(1/2,1/2,7/10),\qquad
\mathcal T_1=(5/6,9/10),\qquad \mathcal T_j=()\quad(j\ge2),
\quad h(x)=\min(1/2,\max(0,x,2x-1/4)).
```
For **all** $c,k,u$ with $`0<c<1`$, $k\ge1$, the absolute-error
formula is
```math
\boxed{\displaystyle
\mathcal N_c(k,u)=k\sum_{\tau\in\mathcal T_j}
              h\!\left(\frac{u-\tau}{\delta k}\right)+O(1).}
\tag{1}
```
In particular a gain of two or more permits only boundedly many
components, uniformly even during the approach to zero shift.

It suffices to consider $k\to\infty$ and $c\to0$. Bounded rows
have bounded score, and for shifts bounded below the stable lists
have uniformly bounded size for large rows. For bounded $ck$
the five variable families of Part B account for all but $O(1)$
graphs by §2. In the stable lists those with unbounded multiplicity
are exactly the three stars at gain zero and families A and B at
gain one. Indeed the other three variable families at gain one
have initial prices above $t_2$ in the limit, including the open
exception there. The five coincide with the corresponding rows of
Part B when realized with unit anchors. The one-odd endpoints give
no further families. The extra column has boundedly many words
at a fixed budget by Part E. Distinct values of $m\ge2$ give
distinct graphs, since the endpoints of score-four edges recover
the ordinary twos. At fixed $m$ the edges of score 3 or 5 to this
class, or their absence, distinguish the rows of each gain.
By Part B, (4), the price is
$`\tau+\delta k\,g(m/k)+O(\delta)`$ uniformly. Inverting the two
linear pieces of $g$ costs only $O(1)$ integer choices, and its
clamped inverse is $h$.

For $ck\to\infty$ use the stable lists alone. The multiplicity
cutoff at price $u$ is $(u-\tau)_+/\delta+O(1)$ by their exact
arithmetic progressions. These multiplicities are $o(k)$, so there
are enough unit anchors, and $h$ uses its initial piece. This
finishes the uniform assertion by subsequences. The sharp maximum
of (1), including its bounded fluctuations, is studied in
[Part XXVII](27-peak.md).
