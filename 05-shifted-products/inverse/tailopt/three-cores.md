# Three cores for two extra points and the growth of the optimizer set

The first occurrence of two extra points involves two competing configurations.
Above that first budget there is a third one. It has its own sharp endpoint,
even though it never wins the minimum-cost comparison. We classify **all**
two-point tails, compute their volumes, and locate a further transition when
the two cheapest shapes compete for volume. For fixed $`c>0`$, we then
classify all global maximizers on the two-point plateau at large budgets.
The last section gives a different phenomenon on the two lower plateaus.
Just five families account for the unbounded growth in the number of
connected components as the shift tends to zero.
The [exact component catalogue](stable-components.md) further identifies
the bounded remainder for every positive shift when $`k\ge10,\ ck\ge4`$.
Only that supplement requires a finite interval calculation.

## 1. Exact classification

Use normalized coordinates, with $`0\le c<1,\ \delta=c/(1-c)`$,
$a_j=j+(j-1)\delta$ for $j\ge1$, and $f(v)=\lfloor(1-c)v+c\rfloor$.
For a finite positive list write
```math
b_i=f(y_i),\quad e_i=y_i-b_i,\quad A=\sum b_i,\quad E=\sum e_i,\qquad
K=\sum_{i\lt j}f(y_i y_j)-\binom A2 .
```
In Sections 1–3 we work with $`E<1`$. Thus $`b_i=\lfloor y_i\rfloor`$.
Abbreviate $`a=a_2,\ b=a_3,\ p=a_5,\ q=a_6`$.

**Theorem 1.** Every list with $K\ge2$ has $K=2$. Up to permutation
it consists of exactly one core in the following table and arbitrary extra
entries of the form $`s>0`$ or $1+s$ with $s\ge0$.
The only restriction on these extras is that the sum of their $s$'s
and the core error be less than one. The core is uniquely identifiable.

| Core | Ordered entries | Integer parts | Required products | Minimum error |
|---|---|---|---|---|
| $T$ | $x\le y\le z$ | $1,1,2$ | $`xy\ge a,\ xz\ge b`$ | $U=2\sqrt a+b/\sqrt a-4$ |
| $D$ | $x\le y\le z\le w$ | $2,2,2,2$ | $xy\ge p$ | $V=4\sqrt p-8$ |
| $H$ | $x\le y\le z\le w$ | $2,2,2,2$ | $`xz\ge p,\ zw\ge q`$ | $W=2(p+q)/\sqrt q-8$ |

Each row occurs exactly when its minimum is below one. The first two
endpoints are $c_T=(33-5\sqrt{41})/32$ and $c_D=1/65$.
The third core has the sharp endpoint
```math
\boxed{c_H=\frac{391-\sqrt{152361}}{130}=0.005119446464\ldots .}
```
Its unique least-cost realization is
$(p/\sqrt q,p/\sqrt q,\sqrt q,\sqrt q)$.
The edge scores in $H$ are $4$ on $xy$, $6$ on $zw$
and $5$ on the four cross pairs. Thus a gain of two on one edge
compensates for a missing gain on the opposite edge.
Its excess cost over $D$ is exactly
```math
W-V=2(\sqrt q-\sqrt p)^2/\sqrt q\gt 0.
```

### Reduction and shape

We use one result from [the second-jump proof, Sections 1–4](../sharp/two-points.md).
With $`g_{ij}=f(y_i y_j)-b_i b_j`$,
```math
K=\sum_{i\lt j}g_{ij}-\sum_i\binom{b_i}{2}.
```
Delete entries as long as $K$ does not decrease. Starting from $K\ge2$,
the reduced list has $K=2$ and integer parts $112$ or $2222$.
Thus all deletions preserve $K$. No merging is used.

For $112$ all edges must gain one. For $2222$ each edge gains
at most two. Two gains of two cannot meet at $v$, since
$`2+v+12/v>9`$ for $`2\le v<3`$. A double gain excludes any gain on
the opposite edge, since $`2\sqrt6+2\sqrt5>9`$. Hence reaching six
units before subtracting the four diagonal costs forces exactly $D$
or $H$. Conversely the requirements in each row suffice.
In particular the pair $xy$ in $H$ scores at least four since
$a^2\ge a_4$.

Here are useful bounds on the entries. For $T$,
$`2x+3/x<5`$ gives $`1<x<3/2`$, and
$`y<5-x-3/x<3/2`$. Thus $`x>4/3`$ and $`z<5-2\sqrt2`$.
For $D$, the largest entry is below $9-3\sqrt5$, by summing
the three pair bounds among the remaining entries.
For $H$, $`2z+10/z<9`$ gives $`z<5/2`$.
Then $`w<9-z-10/z<5/2`$, and $`y<7-2\sqrt6`$.

### Exact parametrization and the hidden endpoint

Fix one coordinate $t$, taking $x$ for $T,D$ and $z$ for $H$.
The minimum possible sum at this coordinate is $M_J(t)$ below.
The other entries can increase freely from the displayed lower limits,
with order imposed within each group of equal lower limits.
Only sums strictly below $A_J+1$ are considered, where
$`A_T=4,\ A_D=A_H=8`$.

| $J$ | Lower limits for the other entries | $M_J(t)$ | Minimizing $t$ |
|---|---|---|---|
| $T$ | $`\max(t,a/t),\ b/t`$ | $t+\max(t,a/t)+b/t$ | $\sqrt a$ |
| $D$ | three copies of $\max(t,p/t)$ | $t+3\max(t,p/t)$ | $\sqrt p$ |
| $H$ | $`p/t,\ p/t,\ \max(t,q/t)`$ | $t+2p/t+\max(t,q/t)$ | $\sqrt q$ |

Indeed each function decreases to its indicated minimum and increases
after it, as follows by differentiation. Their minima minus $A_J$
give $U,V,W$. Squaring $`W<1`$ gives $`324\delta^2+387\delta-2<0`$,
equivalently $`65c^2-391c+2>0`$, proving the stated endpoint.
Likewise $`U<1`$ and $`V<1`$ give the other endpoints.

For clarity, these parametrizations need **no additional cutoffs**.
Whenever the corresponding sum constraint can hold, $`\delta<1/31`$.
For $T$ the preceding estimates on $x,y,z$ follow from the lower
limits alone and $`z\ge b/x>a`$. For $D$, $`t+3p/t<9`$
implies $`t>(9-\sqrt{21})/2>a`$.
For $H$, $`t+16/t<9`$ and $`2t+10/t<9`$ imply
$`(9-\sqrt{17})/2<t<5/2`$, so $`p/t>a`$.
If the larger of the two entries starting at $p/t$ reached $t$,
their product would reach $p$ and the sum would exceed nine.
Thus the asserted ordering and integer parts follow automatically.

### Reversing all deletions

Let $R=1-E_{\rm core}$. The minima give
```math
0\lt R\le9-4\sqrt5\lt 0.056.
```
All extras of the specified form have zero gain against the core and
one another. This follows from the bounds $`y<1.5`$ in class one and
$`y_i<2.5`$ in class two, since $`1.056\cdot 1.5<2`$ and
$`1.056\cdot 2.5<3`$. Every class-one core entry exceeds $4/3$,
so the core is recoverable without any choice.

Suppose that we are about to restore the first entry $j+v$ with
$j\ge2$. Then $`v<R`$, and all existing integer parts are at most two.
Preserving $K$ requires $L=\binom j2$ units of positive incident gain.
For $j\ge4$ choose $L$ such units from at most $L$ neighbors.
Summing $`g_i\le(j+v)e_i+v b_i`$ over these neighbors gives
```math
L\le(j+v)(1-v)+2Lv\le j+2LR\lt L,
```
since $j/L\le2/3$.

For $j=2,3$ none of the extras can contribute. We verify that
$j=2$ has no positive gain and $j=3$ has at most two units.

* In $T$, $`(2+R)z<5`$. Also $x+3/x\ge y+3/y$ gives
  $`(2+R)y\le7y-2y^2-3<3`$. For $j=3$,
  $`(3+R)z<7`$ and $`(3+R)y<5`$.
* In $D$, $w\le9-3\sqrt5-R$, so $`(2+R)w<5`$ and
  $`(3+R)w\le3(9-3\sqrt5)<7`$.
* In $H$, $z+10/z\ge w+10/w$ gives
  $`(2+R)w\le11w-2w^2-10<5`$.
  Moreover $`(3+R)y<7`$ and $`(3+R)w<8`$.

None of these gains covers its diagonal cost. This proves Theorem 1.

## 2. Volume with the same dimension and integer sum

Compare lists in nondecreasing order, using ordinary Lebesgue volume in
their $n$ coordinates. Fix $A=k$ and $`E\le u<1`$, so the sum is
at most $k+u$. These volumes concern the specified tail layer.
Section 4 will recover the remaining optimal configurations, including
those with $E\ge1$.
For a core $J$, let $d_J$ be its length, $\ell=k-A_J$ the count
of extra entries in class one and $r=n-d_J-\ell$ the count in class zero.
The volume is zero if either count is negative. Write
```math
(E_T,E_D,E_H)=(U,V,W),\qquad
(\sigma_T,\sigma_D,\sigma_H)=(1,6,2).
```

**Theorem 2.** For nonnegative counts the exact volume contributed by $J$ is
```math
\mathcal V_J=
\frac{\displaystyle\int_0^\infty
         [A_J+u-M_J(t)]_+^{\,n-1}\,dt}
     {(n-1)!\,\sigma_J\,\ell!\,r!}. \tag{1}
```
For $`\varepsilon=u-E_J>0`$ one has, uniformly in $n,c,u$,
```math
\mathcal V_J=\frac{L_J\,\varepsilon^n}{n!\,\ell!\,r!}
      \left(1+O\left(\frac{\varepsilon}{n+1}\right)\right),\qquad
(L_T,L_D,L_H)=
\left(\frac{2a^2}{b},\frac18,\frac{q^2}{4p(q-p)}\right). \tag{2}
```
In particular the volumes of the bare cores open as
$`a^2\varepsilon^3/(3b),\ \varepsilon^4/192`$
and $q^2\varepsilon^4/(96p(q-p))$, respectively.

**Proof.** With $t$ fixed, subtract the lower limits in the table
and the integer parts of the extras. The remaining $n-1$ nonnegative
coordinates form a simplex, subject to ordering within its groups.
Their order factors are $\sigma_J,\ell!,r!$, proving (1).
Set $`v=M_J(t)-M_J(t_{\min})`$. After the two changes of variable
on either side of the minimum, the numerator integral divided by
$\sigma_J$ becomes
```math
\int_0^\varepsilon(\varepsilon-v)^{n-1}G_J(v)\,dv,\qquad
G_J(v)=\frac1{\sigma_J}\sum_{t:\,M_J(t)=M_J(t_{\min})+v}
         \frac1{|M'_J(t)|}.
```
At zero take one-sided limits. The left and right slope magnitudes are
```math
(b/a,1/a),\qquad (2,4),\qquad (2p/q,2(q-p)/q).
```
Thus $`G_J(0)=L_J`$. Each branch is convex with slope bounded away
from zero and bounded second derivative on the relevant compact range.
Consequently $`G_J(v)=L_J+O(v)`$ uniformly. Integrating proves (2).

**The hidden core is always scarce.** Whenever $`\mathcal V_H>0`$,
```math
\frac{\mathcal V_H}{\mathcal V_D}\lt \frac{16}{3^n}\le\frac{16}{81}\lt \frac15.
\tag{3}
```
Indeed $`3W-V>2`$ at $\delta=0$ reduces to $`11\sqrt6>18+4\sqrt5`$,
whose final squared comparison is $`161^2>5\cdot72^2`$.
The difference increases up to $\delta=1/64$ since
$W'=(53+45\delta)/q^{3/2}$ and $V'=8/\sqrt p$ in this variable.
Hence $`(u-W)/(u-V)<1/3`$. Convexity gives $`G_H\le L_H<1.85`$.
For $D$, its left branch has $`t>11/5,\ p\le81/16`$,
so $`|M'_D|<11/5`$ there and $`G_D>(5/11+1/4)/6=31/264`$.
Use $`1.85/(31/264)<16`$ and the identical counts of extra entries
in (1) to obtain (3).

## 3. Two volume transitions

Let $c_0=0.002750303122\ldots$ be the unique crossing $U=V$.
Indeed $V-U$ changes sign from zero shift to $1/65$ and is
strictly increasing there, since $`dU/d\delta<4/\sqrt a<8/\sqrt p`$.
Put $`E_0=U(c_0)=V(c_0)=0.954133394227\ldots`$.
For $`k\ge8,\ n\ge k-1`$, write $h=n-k$ and
```math
R_{k,n}(c)=\frac{b}{16a^2}
\frac{(k-7)(k-6)(k-5)(k-4)}{(h+2)(h+3)(h+4)} .
```

At $c=c_0$, (2) gives
```math
\lim_{u\downarrow E_0}\frac{\mathcal V_D}{\mathcal V_T}
      =R_{k,n}(c_0).
```
For example at $n=k-1$ the triangle has more volume for $k=8,9$,
and the four-entry core has more for $k\ge10$, just above the jump.
At fixed $`E_0<u<1`$ the same ratio is $`R_{k,n}(c_0)(1+O(1/n))`$.
If $h\sim\rho k^{4/3}$ then it tends to
$`b_0/(16a_0^2\rho^3)`$, where subscripts denote evaluation at $c_0$.
Thus increasing the available dimension through this scale reverses
the volume preference even with both costs tied.

There is also a shift of the transition in $c$. Fix $h\ge-1$,
$`E_0<u<1`$, and $s\in\mathbb R$, and set
```math
D_0=\left.\frac{d(V-U)}{dc}\right|_{c_0}\gt 0,\qquad
c=c_0+\frac{u-E_0}{nD_0}\big(4\log k+s\big),\qquad n=k+h .
```
Then
```math
\lim_{k\to\infty}\frac{\mathcal V_D}{\mathcal V_T}
  =\frac{b_0\,e^{-s}}{16a_0^2(h+2)(h+3)(h+4)}. \tag{4}
```
To see this, multiply $R_{k,n}(c)$ by
$((u-V)/(u-U))^n(1+O(1/n))$ according to (2).
The logarithm of the power equals $-4\log k-s+o(1)$
by Taylor expansion, proving (4). Formula (3) makes the contribution
of $H$ exponentially small throughout this comparison.
The least-cost core switches at $c_0$, while the four-entry core
retains its volume advantage farther by order $(\log k)/k$.

**Numerical reproduction.** Run `python -B core_volumes.py` in this
directory. [The program](core_volumes.py) uses only the Python standard
library. It evaluates the crossing by bisection and compares upper and
lower sums for the integral in (1), using the monotonicity of $G_J$.
At $`c=c_0,\ u=E_0+10^{-4},\ n=k-1`$ it gives volume ratios
$`\mathcal V_D/\mathcal V_T`$ of approximately $`0.18734,\ 0.93670,\ 2.81009`$
for $k=8,9,10$. The proofs use the exact formulas above.

## 4. All global maximizers on the two-point plateau

Fixed $`c>0`$ is essential from here on. For this section $k$ is the
integer part of the normalized budget, with no restriction on the
integer sum $A$ of the vector. For every sufficiently large $k$
depending only on $c$, the following theorem holds for all $`0\le u<1`$.

**Theorem 3.** All lists of sum at most $k+u$ and score at least
$\binom k2+2$ are given by the following construction. Each has score
exactly $\binom k2+2$, so whenever one exists these are all maximizers.

1. Choose a row $J$ of Theorem 1 and any permitted core from that row.
2. Add $m=k-A_J$ entries $`v_i>0`$ satisfying just
   $`v_i v_j\ge1`$ for $i\ne j$. Call these the anchors.
3. Include any finite number of further entries $`s_i>0`$.
   Require the total cost condition
   $`\displaystyle E_{\rm core}+\sum_{i=1}^m(v_i-1)+\sum_i s_i\le u. \qquad\text{(5)}`$

Consequently, after sorting in decreasing order and padding with zeros,
the number of connected components in the supremum metric is exactly
```math
\mathbf 1_{U\le u}+\mathbf 1_{V\le u}+\mathbf 1_{W\le u}.
```
Every component is contractible. In particular $c_H$ marks a change
in the topology of the set of optimizers, despite its absence from the
optimal value formula.

### Retaining the entire graph

Start with any such list. Record the integer score on every edge.
Set aside its isolated vertices and minimize the total sum subject to
the remaining positive edge requirements. This is a closed problem in
the compact budget simplex. The following argument applies to the
minimum for **each recorded graph**.

Write $T,B$ for the new total sum and score. Then
$T\ge\sqrt{k(k-1)}$ and
```math
D_* = T^2-2B
=\sum_i y_i^2+2\sum_{i\lt j}\big(y_i y_j-f(y_i y_j)\big)\lt 3k+1.
```
If $S$ is the mass below one and $Q$ the mass of the other $h$
entries, then $`D_*\ge S^2`$ and
$`D_*\ge c(Q^2-h(h-1))`$. The latter follows by using
$v-f(v)\ge c(v-1)$ on the high pairs. Hence $Q=k+O(\sqrt k)$
and $Q-h=O_c(1)$. The largest entry is bounded in terms of $c$,
and so is the reciprocal of the smallest, since every retained vertex
has a positive edge requirement.

Choose $`\eta>0`$ with $`(1+\eta)^2<a_2`$. At a minimum the mass in
$(1,1+\eta)$ is at most the sum of the masses in $(0,1)$ and
$`[1+\eta,\infty)`$. Indeed, scale the open interval group down by $e^{-t}$
and the latter two groups up by $e^t$, fixing all ones. For small
positive $t$ the requirements are preserved, so the one-sided
derivative of the sum is nonnegative. The far upper mass is $O_c(1)$
by the bound on $Q-h$. Thus there are $k-O_c(\sqrt k)$ ones.
The loss on pairs joining these ones to the entries below one is
their count times $S$, so $S=O_c(1)$. Apply the same scaling
argument again. The entire non-unit part has bounded mass and length.

On removing the ones, $K$ stays unchanged, so $K=O_c(1)$.
Since $A\le k$ and $B=\binom A2+K$, necessarily $A=k$ for large
$k$, giving $E\le u$. Theorem 1 now gives $K=2$.
Every initially recorded score must therefore be preserved exactly,
as even one extra unit would exceed $\binom k2+2$.
The entries outside the core must be ones. Indeed class-zero extras
are isolated and any class-one extra strictly above one could be
reduced to one. The graph thus has a core and $m$ unit vertices.

Return to the original coordinates. The $m$ vertices formerly at
one give anchors with pairwise products at least one, hence sum at
least $m$ by summing the pairwise arithmetic-geometric mean bounds.
The core sum is strictly below $A_J+1$. Its recorded edge
requirements therefore place it in the indicated row by the
parametrization of Section 1. For $T$, sort the two vertices of the
edge scoring two. For $H$, sort each of the two distinguished pairs
separately. The bounds in Section 1 recover the ordering between the
groups automatically. The isolated vertices now give the $s_i$ in (5).

### Why there are no missing cross constraints

For a core with $R=1-E_{\rm core}$, each entry of class $j$
satisfies $`y_i\ge a_j(1+R)`$. For class one this follows from
$`y_i>4/3`$. In $T$, $R\le5-z-2b/z$, giving
```math
z-a(1+R)\ge (a+1)z+2ab/z-6a\ge0.
```
In $D,H$ the smallest entry satisfies $R\le9-2x-2p/x$, giving
```math
x-a(1+R)\ge(2a+1)x+2ap/x-10a\ge0.
```
Both right sides are increasing on $`[a,\infty)`$ and nonnegative
at $a$, using $`b=2a-1,\ p=4a-3,\ a\ge2`$.

At most one anchor can lie below one. If the minimum is
$`(1+\tau)^{-1}<1`$, every other anchor is at least $1+\tau$.
Their total excess above $m$ is at least
```math
B_m(\tau)=(m-1)\tau-\frac{\tau}{1+\tau}\ge(m-2)\tau .
```
For $m\ge3$, (5) implies $`\tau<R`$. Thus every anchor is at least
$(1+R)^{-1}$ and strictly below $1+2R$.
All anchor-core products meet the required thresholds, and the upper
bounds $`R<0.056,\ y_i<1.5`$ in class one and $`y_i<2.5`$ in class two
exclude any additional points. Anchor pairs score exactly one, and all
$s_i$ are isolated. This proves the construction in both directions.

### Components and full volume

The sorted core precedes the anchors, which precede the isolated
vertices. The second largest coordinate separates $T$ from $D,H$
by more than $1/2$. The fourth largest separates $D$ from $H$ by
more than
```math
(9-\sqrt{21})/2-(7-2\sqrt6)\gt 1/10 .
```
Within any one row, shrink all the $s_i$ continuously to zero and
then interpolate the remaining coordinates geometrically to the unique
least-cost core with all anchors equal to one. The product constraints
and ordering hold throughout, and convexity in the logarithms preserves
the sum bound. These maps are continuous in the stated metric, even
when the original numbers of isolated vertices vary. This gives the
claimed count and contractions.

For fixed dimension $n$, let $\mathcal V_J^{\rm full}$ denote
the ordered volume in Theorem 3. The part where all anchors are at
least one is precisely (1). For the remaining part condition on
the anchor excess forced by its smallest entry, denoted by $v$.
In the first part the minimum is $1+t$, so $v=mt$.
In the second it is $(1+\tau)^{-1}$, so $v=B_m(\tau)$.
At equal $v$ the other $m-1$ anchors have identical ordered
nonnegative slacks above their lower bounds in the two parametrizations.
The ratio of the second Jacobian to the first is
```math
\frac{m}{(m-1)(1+\tau)^2-1},\qquad
0\le\tau\le\frac{u-E_J}{m-2}.
```
Uniformly in $n$ and positive volumes this proves
```math
\mathcal V_J^{\rm full}
=\left(1+\frac m{m-2}+O\!\left(\frac{u-E_J}{m}\right)\right)
  \mathcal V_J
=\left(2+O(k^{-1})\right)\mathcal V_J .
```
The proof for fixed $`c>0`$ is uniform on compact subintervals of
$(0,1)$, by using their positive left endpoint in the graph bounds.
Consequently both large-$k$ volume transitions in Section 3 carry
over to the complete set of global maximizers.

## 5. Unbounded structural change on the two lower plateaus

The preceding topological question has a different answer on the
zero- and one-point plateaus. Here the number of components diverges
for some fixed fractional budgets, even though the value function
uses finitely many formulas.

**Theorem 4.** For each fixed $`c>0`$, the number of connected components
of the sorted, zero-padded set of all maximizers stabilizes for large
$k$, uniformly in $`0\le u<1`$. Write this number as $N_c(u)$.
Every component is contractible. Write $P=P_c(u)$ for the stabilized
excess over $\binom k2$, and $x_+=\max(x,0)$. Uniformly in
$`0\le u<1`$, as $c\downarrow0$,
```math
N_c(u)=\frac1\delta
\begin{cases}
  2(u-1/2)_++(u-7/10)_+,&P=0,\\
  (u-5/6)_++(u-9/10)_+,&P=1,\\
  0,&P=2
\end{cases}
+O(1).
\tag{6}
```
In particular
```math
\lim_{c\downarrow0}cN_c(4/5)=7/10,\qquad
\lim_{c\downarrow0}cN_c(9/10)=1/15.
```
The two budgets lie respectively on the zero- and one-point plateaus
for small $c$. All parts admit a proof by inequalities.

### Why the component counts stabilize

For a fixed budget and optimal score, each nonempty set with a given
ordered edge score matrix is closed within the optimizer set. Indeed,
imposing just the lower bounds on the positive entries of that matrix
suffices by optimality. There are finitely many matrices. A nonisolated
vertex is at least the reciprocal of the budget, so its position in
decreasing order is bounded by the square of the budget. Isolated
vertices occur last. Each matrix set contracts by shrinking the isolated
vertices to zero and interpolating the other entries geometrically to
their unique minimum-sum realization. Uniqueness follows from strict
convexity in logarithms. This minimum respects the original order even
without order constraints. An earlier vertex has at least the requirements
of a later one against every third vertex, so swapping an inverted pair
would give another minimum. Thus the matrices describe exactly the
connected components.

The graph-minimization argument from Section 4 also works starting from
any optimal score $\ge\binom k2$. It gives $`A=k,\ E\le u`$
and a bounded number of non-unit entries in the minimum for each matrix.
Erase the block of ones and retain all remaining edge requirements,
including each requirement $b_i$ against a one. This is a finite
collection of possible records for fixed $c$, even when $k,u$
vary over the stated range. For each record the non-unit entries must
minimize the tail sum subject to the recorded requirements with a fixed
unit anchor. Otherwise one could improve the minimum for the full matrix.
Write $`T_*`$ for this minimum tail sum.

Conversely the same record, realized with $`m>T_*`$ copies of one
and $m\ge2$, still gives the unique minimum for its full matrix.
If the least anchor is $t\le1$, the tail still meets all the
fixed-anchor requirements, and the anchors cost at least $m$.
If $`t>1`$, multiplying the tail by $t$ meets those requirements,
so the total cost is at least $`mt+T_*/t>m+T_*`$.
Uniqueness of the minimum recovers the record by erasing all ones.
Thus different records give different components for every sufficiently
large $k$. Each record is feasible exactly when its fixed tail error
is at most $u$, and optimal exactly when its $K$ is largest among
the feasible records. This proves stabilization.

### A single unbounded multiplicity

Take $c$ small enough that $`V<0.95`$. By Theorem 3 only the cases
$K=0,1$ need attention. For these, every optimal record has $`E<0.95`$.
The empty record is harmless. In a nonempty record write $M=\max b_i$
and $`d_i=\sum_{j\ne i}g_{ij}`$. Since
```math
a_s a_t-a_{st}=(s-1)(t-1)\delta(1+\delta)\ge0\qquad(s,t\ge1),
```
all gains are nonnegative. Optimality gives $`d_i\ge\binom{b_i}2`$
because one could replace entry $i$ by $b_i$ ones.
Class zero has positive degree by the removal of isolated vertices.
Class one has positive degree too, since otherwise it could be
reduced to one in the graph minimum.

For clarity, the number of positive-degree class-one vertices is at
most $\max(M,2)$. The number of class-two vertices with $d_i\ge2$
is at most $\max(M,4)$. To see both statements, fix $j=1,2$,
choose the smallest error $t$ among the $N$ class-$j$ entries
with $d_i\ge j$, and select $j$ incident gain units from a set
$I$ of at most $j$ neighbors. Let $r$ of them belong to the
chosen group. Then
```math
j\le (j+t)(E-(N-r)t)+t\sum_{i\in I} b_i
\lt  j+t\left(1-j(N-r)+\sum_{i\in I}b_i\right).
```
Hence $`jN<1+j\max(M,2j)`$, giving the bounds.

Two class-two vertices of degree one cannot gain against each other.
Replacing both by four ones would increase $K$ by one. Thus deleting
all degree-one class-two vertices preserves $K$. If $M\ge8$
the largest class remains. Summing
$`g_{ij}\le b_i e_j+b_j e_i+e_i e_j`$ on the remaining record gives
```math
0\le2K\lt 1+\sum_i b_i(3-b_i)\le1+4M+M(3-M)\lt 0,
```
a contradiction. Consequently $M\le7$. Every class-zero entry now
exceeds $1/8$. For $j=b_i\ge3$, select $L=\binom j2\ge j$
positive units and sum over their at most $L$ neighbors. This gives
```math
L\le(j+e_i)(E-e_i)+7Le_i\lt 0.95j+7Le_i,
```
so that $`e_i>0.05/7`$.

Only class-two entries with $`e_i<10^{-3}`$ can therefore have
unbounded multiplicity. Each has a positive gain, whose neighbor must
have error $`>0.495`$ since $`1\le(2+e_i)e_j+7e_i`$.
There is at most one such neighbor since $`E<0.95`$, and the gain
against it is at most one. These small-error class-two entries all
have identical scores to the rest and are consecutive within their
class. Their count is below $1/\delta$, since each costs at least
$\delta$. All other record sizes and edge labels have absolute
bounds. This proves the $O(1/c)$ assertion, even for the number of
different records over the union of all fractional budgets.

### The distinguished vertex and the remaining graph

Assume that there is a class-two entry of error below $10^{-3}$.
Otherwise the entire record has absolutely bounded size and contributes
to the $O(1)$ term. Denote its unique gaining neighbor by $H$ and
write $`J=b_H,\ h=e_H>0.495`$. Call all other entries ordinary.
For small enough $`c>0`$ we have $`E<R`$, where $R=0.815$ if
$P=0$ and $R=0.945$ if $P=1$. This follows from
[the first-jump result](../plusone/first-jump.md) and Theorem 1, since
$`13/\sqrt5-5<0.815`$ and $`4\sqrt5-8<0.945`$. The total ordinary
error is below $0.45$.

Keep $H$ and successively delete any ordinary vertex whose degree
equals its diagonal cost $\binom{b_i}2$. This preserves $K=P$.
After each deletion all remaining degrees are at least their diagonal
costs by optimality, since ones can replace the deleted vertices.
In the reduced record every ordinary degree strictly exceeds its cost.
Let $M$ now be the largest class here.

There are at most $\max(M,4)$ ordinary vertices of classes one
and two together. Apply the smallest-error argument above to the union
of these classes apart from $H$, taking $j$ to be the class of the
chosen vertex. Each selected neighbor in the union contributes at most
$2+j\le4$ to that bound. Summing the unrounded product estimates gives
```math
2P\le E^2+\sum_i b_i(1+2E-b_i)-\sum_i(2b_i e_i+e_i^2)
\lt R^2-0.49^2-0.98J+\sum_i b_i(1+2R-b_i). \tag{7}
```
For $M\ge5$ the last expression is at most
```math
R^2-0.49^2+2R(M+1)+M(1+2R-M),
```
which is below $2P$ at $M=5$ for both choices and is decreasing.
Thus $M\le4$. Moreover $J\le3$, and $J=3$ forces $M=3$.
Indeed for $J=4$, use at most four positive terms in (7), each at
most $2R$, and the class-four term $4(2R-3)$. For $`J=3,\ M=4`$
use the same bounds and the additional term $3(2R-2)$. Both give
strictly less than $2P$.

Join two ordinary vertices when they gain. Each such edge gains exactly
one, since $`4(0.45)+0.45^2/4<2`$. Each costs at least
$`2\sqrt{17}-8>0.24`$ in combined error, by the same product estimate
with the actual error sum. Hence there are no two disjoint edges.
No edge joins two classes at most two, since $`2(0.45)+0.45^2/4<1`$.
A vertex of class at most four and error $t$ cannot have two ordinary
neighbors of classes at most two. Such a triple would cost at least
```math
t+\frac{2(1-2t)}{4+t}
 =(4+t)+\frac{18}{4+t}-8\ge2\sqrt{18}-8\gt 0.45 .
```

**No ordinary vertex has class three or four.**
If $J\le2$, an ordinary vertex of class $j\ge3$ and error $t$
gains at most $j-1$ against $H$, since $`jh+(J+h)t<j`$.
Thus it needs at least two ordinary neighbors for $j=3$, or four
for $j=4$. A vertex with at least three neighbors would have to
be the center of a star, since disjoint edges are impossible. This
excludes class four, as every leaf would have class at most two.
With classes at most three, any edge costs at least $2\sqrt{10}-6$.
A triangle costs at least $`3(\sqrt{10}-3)>0.45`$.
Pairwise intersecting edges without a triangle form a star, again
excluding any vertex requiring two ordinary neighbors.

If $J=3$, the same star argument applies unless some class-three
vertex $x$ gains three against $H$. A gain of four is impossible
since the sum of the two entries is below seven. A gain of three
uses at least $2\sqrt{12}-6$ error, leaving less than $0.017$
for all others. Another class-three vertex could gain at most two
against $H$, since $`3(0.945)+3.945(0.017)<3`$, and at most one
more against $x$. No other ordinary edge would be available to it.
Thus every ordinary vertex except $x$ has class at most two.
But then $x$ cannot gain against any of them, since
$`2(0.45)+3.45(0.017)<1`$. Its degree is too small.

### Enumerating the star about $H$

Only gains against $H$ remain. An ordinary vertex of class $j\le2$
and error $t$ contributes $d=g_{iH}-\binom j2\ge1$ after its
diagonal cost. It requires
```math
(J+h)t\ge d+\binom j2-jh\ge d(1-h).
```
Summing yields $E\ge h+(P+\binom J2)(1-h)/(J+h)$.
This excludes $J=3$. For $P=0$ the bound is
$`1-h(1-h)/(3+h)>0.815`$, and for $P=1$ it exceeds one.

For $J=0$ there is no possible ordinary neighbor. A class-zero
entry cannot score against class zero or one and scores at most one
against class two. For $J=1$ only class-one neighbors can contribute,
each gaining one, so their number is $P$.
For $J=2$ every neighbor contributes exactly one. Indeed the gains
for classes zero, one and two are at most one, one and two, respectively,
by the sum bound on each pair. Thus there are $1+P$ neighbors.
If one has class zero or two, its error is at least $1/(2+h)$
or $2(1-h)/(2+h)$, respectively. With $P=0$ either lower bound
added to $`h>0.495`$ exceeds $0.815$. With $P=1$ add another
$(1-h)/(2+h)$ for the second neighbor and the total exceeds one.
All neighbors therefore have class one.

### Restoring the deleted vertices

Suppose we are about to restore the first ordinary vertex $z=j+t$
of class $j\ge3$. Its gain against $H$ is at most $j-1$
because $J\le2$. Every other current vertex is of class at most two.
For a positive gain $g$ against such a vertex of error $e$,
$(1-2t)g\le(j+t)e$. The total gain against ordinary vertices is
therefore at most
```math
(j+t)\frac{0.45-t}{1-2t}\le0.45(j+t).
```
For $j\ge4$, adding $j-1$ leaves less than $\binom j2$.
For $j=3$ we must gain two against $H$ and one against an ordinary
vertex. The latter pair requires error at least $1/3$, since its
gain is at most $3e+3t$. This is impossible for $P=0$.

For $P=1$ the reduced star already contains a class-one neighbor of
$H$. Together with $H$ it costs at least
$`h+(1-h)/(2+h)>(1+2h)/3>0.66`$. Thus the ordinary vertex gaining against
$z$ must be a member $y$ of the reduced star, as a disjoint pair
would cost too much. Write $v=J+h$.
If $J=1$, we have $`zv\ge5,\ zy\ge4`$, so the sum of these three
vertices is at least $z+9/z\ge6$, already one above their integer sum.
If $J=2$, we have $`zv\ge8,\ zy\ge4`$ and the second neighbor
$y'$ of $H$ satisfies $vy'\ge3$. As $`v\ge8/z>\sqrt3`$,
```math
z+y+v+y'\ge z+4/z+8/z+3z/8\ge\sqrt{66}\gt 8 .
```
Their integer sum is seven. This final contradiction excludes every
restoration of class at least three.

No ordinary pair can now gain. Restoring class zero or one with
zero net contribution would leave it with zero degree in the original
record, which is impossible. Each restored vertex therefore has
class two and gains exactly once against $H$.

### Five families and their first costs

Let $l=P+\binom J2$ be the number of class-one neighbors in the
reduced star and $r$ the number of restored class-two vertices.
There are just five possibilities.

| $P$ | $J$ | $l$ | Value $z_J$ at $H$ | Each of the $l$ other entries | Limiting fixed cost |
|---|---|---|---|---|---|
| 0 | 0 | 0 | $1/a$ | none | $1/2$ |
| 0 | 1 | 0 | $b/a$ | none | $1/2$ |
| 0 | 2 | 1 | $p/a$ | $ab/p$ | $7/10$ |
| 1 | 1 | 1 | $b/a$ | $a^2/b$ | $5/6$ |
| 1 | 2 | 2 | $p/a$ | $ab/p$ | $9/10$ |

Restore $r$ copies of $a=a_2$ and $k-J-l-2r$ ones. For $r\ge2$
the table gives the unique least-cost realization of each record with
the ones fixed. In fact write $z$ for the coordinate at $H$.
The tail sum is bounded below by
```math
z+\frac{l a_{J+1}}z+
    r\max\left\{a,\frac{a_{2J+1}}z\right\}.
```
The two branches meet at $`z_J=a_{2J+1}/a`$. The left derivative
there is negative and the right one is positive, since
```math
l a_{J+1}\lt z_J^2\lt l a_{J+1}+2a_{2J+1}
```
for small $c$, as seen at $c=0$ in all five rows. Both branches
are convex. Equality requires exactly the displayed entries. Conversely
these coordinates meet the specified integer-part and edge requirements
for small positive $c$. The gains at $H$ hold with equality in the
product thresholds, while the other pairs meet their baseline requirements
by $`a_s a_t\ge a_{st}`$. Their products at zero shift are strictly below
the next thresholds. Thus the excess is exactly $P$.

Let
```math
F_{J,l}(c)=z_J-J+l\left(a_{J+1}/z_J-1\right).
```
The exact error is $F_{J,l}(c)+r\delta$.
For fixed $c$, take $k$ large enough to accommodate all these records.
They are distinct even after sorting. The unit anchors occupy the middle
of the list for large $k$, so their scores recover all the $b_i$.
Among class-one entries, precisely the anchors have no positive gains.
In the remaining gain graph, $H$ is the unique vertex of degree at
least two, and its neighbors record $r,l$. Each feasible row with the
correct $P$ is therefore a distinct component. Rows with $`r<2`$
contribute only $O(1)$ components. It follows that
```math
N_c(u)=
\sum_{(J,l)\ {\rm in\ the\ rows\ for}\ P}
\left(\left\lfloor\frac{u-F_{J,l}(c)}{\delta}\right\rfloor-1\right)_+
+O(1)\qquad(P=0,1).
```
The fixed costs satisfy $`F_{J,l}(c)=F_{J,l}(0)+O(\delta)`$.
Taking positive parts is Lipschitz, so the error after retaining only the
leading term is bounded even for $u$ varying with $c$. Theorem 3
handles $P=2$. This proves (6).

**The largest number of components occurs just before the first jump.**
Within any plateau the feasible matrices persist as the budget rises,
so $N_c(u)$ is nondecreasing there. At small $c$, the two jump
budgets are $u_1=13/\sqrt5-5+O(c)$ and $u_2=4\sqrt5-8+O(c)$.
The left limits of the two nonzero coefficients in (6) at their respective
jumps tend to $3(13/\sqrt5-5)-17/10$ and $2(4\sqrt5-8)-26/15$.
The former is larger, giving
```math
\max_{0\le u\lt 1} N_c(u)
= \left(\frac{39}{\sqrt5}-\frac{167}{10}\right)\frac1c+O(1)
= \frac{0.741330224498\ldots}{c}+O(1).
```
At the first jump itself the component count drops to one for small
$c$, by uniqueness in the first-jump theorem and the matrix description.

### Optional independent check of the five rows

Here is a second check that bypasses the star and restoration arguments.
Remove from the original record all class-two vertices whose only gain
is one against $H$. Their deletion preserves $P$.
Any other ordinary class-two vertex still has degree at least two.
It gains against $H$ either by the small-error argument or by being
larger than an entry of error below $10^{-3}$. Its other gains have
not changed. Thus the same bounds $`M\le4,\ n_1+n_2\le4`$ and (7) apply,
where $n_j$ counts ordinary vertices of class $j$. Each ordinary
class-zero entry exceeds $1/5$, giving $n_0\le2$. The smallest-error
argument with $j=3$ gives $n_3\le6$ since their degrees are at least
three. Also $n_4\le2$ by (7).

[The complete verification program](component_patterns.py) uses these
bounds and integer arithmetic. For each remaining integer list, order
the entries within each class apart from $H$, and put
$`q_i=\lfloor128e_i\rfloor`$.
Then $\sum q_i\le\lceil128R\rceil-1$ and
$q_H\ge\lfloor128\cdot0.49\rfloor$. Bisect integer intervals for
the $q_i$. At each node propagate lower bounds forward within each
class and upper bounds backward. Every suffix of a class starting at
$i$ costs at least its length times $q_i$, which gives an upper
bound after subtracting all lower bounds outside that suffix.
With $u_i$ the resulting upper endpoints,
```math
g_{ij}\le
\left\lfloor
\frac{(128b_i+u_i+1)(128b_j+u_j+1)-1}{128^2}
\right\rfloor-b_i b_j .
```
The subtraction of one uses strict upper bounds on the coordinates
and the integral numerator. Reject the node if these gains cannot total
$`P+\sum_i\binom{b_i}{2}`$, or cannot meet the degree lower bounds
$`\max(1,b_i,\binom{b_i}2)`$ away from $H$ and $\binom J2$
at $H$. A surviving singleton box only retains its integer list
for the direct argument above. No rounded vector is taken as a witness.

Run `python -B component_patterns.py` in this directory. The two lines give the
plateau, number of candidates entering the interval test, and surviving
pairs of the form (class at $H$, other classes).

~~~text
0 687 [(0, ()), (1, ()), (2, (1,))]
1 1236 [(1, (1,)), (2, (1, 1))]
~~~
