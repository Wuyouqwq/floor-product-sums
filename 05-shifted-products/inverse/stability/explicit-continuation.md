# A uniform interval for the ordinary optimal demand graphs

For a positive target $M$ use integer edge demands of total exactly
$M$, without isolated vertices. In normalized units a demand $`j>0`$
requires product at least $a_j=(j-c)/(1-c)$. Write $g(M)$ for the
ordinary minimum at zero and $\mathcal G_M$ for the records whose
minimum at zero equals $g(M)$. Equivalently take all ordinary
optimizers for score at least $M$ and reduce their pair scores in
all possible ways to total $M$. No positive vertex can become isolated,
since deleting it would contradict ordinary minimality.

**Theorem.** For every $M\ge1$ and every
```math
0\lt c\le 1/1000,
```
the minimum restricted to $\mathcal G_M$ is attained by the
continuation prescribed in the following results. In each case a
witness belongs to the [36 families](../sharp/two-multiplicities.md).

* For $M\le380$ use the [small-target rules](../nearcritical/infinitesimal-small.md).
* For $M\ge381$ use the [rational costs](infinitesimal-one.md),
  the [positive offsets in the other rows](infinitesimal-tails.md)
  or the [ordinary lattice rule](infinitesimal-integers.md), according
  to the ordinary minimum.

The interval is independent of $M$. To pass to the unrestricted
minimum one must also compare records with ordinary minimum strictly
above $g(M)$. In particular it suffices that each such minimum exceed
$g(M)/\sqrt{1-c}$, since normalized demands are nondecreasing and
scaling an ordinary optimizer by $1/\sqrt{1-c}$ is feasible.

## 1. Fixed tails and small targets

For integral $g(M)$ use that many ones. For the nonintegral rational
case above 380 the proof in [the rational row](infinitesimal-one.md)
minimizes over the ordinary records for every shift. At 213 and 381
the [direct continuation](../tailopt/small-shift-continuation.md)
already gives the stated interval.

For $M\le36$ use the [first seven intervals](../nearcritical/small-budgets.md)
and [rows 7 and 8](../plusone/early-jumps.md), including nine ones
for 32 through 36. The same choices work throughout $`0<c\le1/1000`$.
In row 4 take $`2Q_3+2/Q_3`$ and the asymmetric list for 8, where
$`Q_i=\sqrt{a_i}`$. In row 7 take $`4Q_3+1/Q_3`$ at 22.
All the stated thresholds stay below the next integer, by substitution
at $1/1000$. Each chosen list is continuous down to zero with the
same pair scores for positive shifts throughout this interval.
Its limit is ordinary optimal by the scaling bound above and meets
the same demands by closedness. Hence its record belongs to $\mathcal G_M$.

For the other singleton cases in the small-target rules and the
positive offsets, use the weights in
[the positive-offset proof](infinitesimal-tails.md), including the
possible one-unit deficiency, both redundant high counts and the
combined lows. Here are explicit checks of all continuity margins.
Put $D=1/(1-c)\le1000/999$. Every normalized coordinate in those lists,
including $`a_2/h_d`$ for a combined low, changes by a factor between
$D^{-1}$ and $D^{3/2}$ from its value at zero, since $1\le a_i/i\le D$.
For an ordinary product $v\le6$ the argument of the shifted floor
therefore lies between $D^{-3}v+c$ and $D^2v+c$. Its change is
less than $0.02$.

The nonintegral ordinary products are among
```math
\sqrt{10},\quad\sqrt{8/5},\quad\sqrt2,\quad 3/\sqrt2,\quad
3\sqrt2,\quad 3/2,\quad
\frac{(d-1)^2}{d},\quad\frac d{d-1},\quad
\frac{2d}{d-1},\quad\frac d{(d-1)^2},
```
where $3\le d\le6$ and the combined-low product $2d/(d-1)$
occurs only for $d\ge4$. These are more than $0.1$ from the nearest
integer. Every integral product $j$ becomes exactly $a_j$ by the
displayed deformations. Thus the scores persist.

* For the two cliques $`Q_2,Q_5`$ the optional low has
  $`a_2/Q_5<Q_5`$, so the residual weights are positive. The missing
  edge construction for six $Q_5$ is independent of $c$ up to scaling.
* In the exceptional row 3 write $`x=\sqrt{a_2/a_3}`$,
  $y=1/x$, $`z=\sqrt{a_2a_3}`$. Then
  $`0<z/y-2=a_2-2\le1/999<x/y=a_2/a_3<1`$,
  giving the strict triangle inequalities for $x,2y,z$.
* For $n$ mains, $s$ highs $`h_d=a_{d-1}/Q_d`$ and total low mass $L$,
  we need $`s h_d>L`$ and $`nQ_d>s h_d-L`$. Indeed
  $h_d^2\ge(d-1)^2/d\ge4/3$ by substitution, and $h_d L$ is
  $1,2$ or $`a_2<2.002`$, with $s\ge2$ in the last two cases.
  Also $nd\ge s(d-1)$ by both tables, including equality at 67,
  and $`h_d/Q_d=(d-1-c)/(d-c)<(d-1)/d`$.

The strict cost comparisons between ordinary ties use only $`c>0`$.
This proves the fixed-tail assertions.

## 2. Lattice records and the mass outside the main entries

Consider the remaining targets, with $g(M)=p/\sqrt d$,
$`d\in\{2,3,5,6,7\}`$. Use **original** units in the rest of the proof.
The claimed original minimum is $(p-cN)/\sqrt{d-c}$, where $N$ is
the greatest length of an ordinary feasible partition of $p$ into
labels at most $d$. Such a partition gives entries
$(b_i-c)/\sqrt{d-c}$. Their scores persist since
```math
0\le x_i x_j+c-b_i b_j/d
=\frac{c(d-b_i)(d-b_j)}{d(d-c)}\lt 1/d.
```
This gives an upper bound within $\mathcal G_M$. The choice of a
witness in the nineteen integer families uses only fixed-index
comparisons, as in [Section 5 of the lattice rule](infinitesimal-integers.md)
and the [inverse menu](../cert/inverse-menu.md), valid here.

Take any record in $\mathcal G_M$ and its ordinary minimizer
$`v_i=b_i/\sqrt d`$ of length $n$. First suppose the labels are integers.
Use the notation of the lattice rule. Let $m$ count the main labels
$d$, $A=p-dm$, $B$ be the full ordinary score, $h=B-M$, and
```math
s=\sum_i\left\lfloor\frac{b_i-1}{d}\right\rfloor,\qquad
J=2dB-p(p-d)=\sum_i b_i(d-b_i)-2\sum_{i\lt j}(b_i b_j\bmod d).
```
Splitting oversized labels gives $N\ge n+s$.
Let $G$ consist of retained ordinary tight edges meeting a main label.
As in Section 1 of the lattice rule, if $G$ supports edge weights
with incident sums $b_i-c$, every shifted realization satisfies
```math
\sqrt{d-c}\sum_i x_i\ge p-cn.                 \tag{1}
```
Indeed the comparison entries have product exactly $j-c$ on such
an edge of demand $j$, and weighted AM–GM on the ratios proves (1).

If $`m-h-3A/(2d)>3`$, these weights exist. For every nonempty
independent set $I$ in $G$, its neighbors contain at least $m-h-3$
more main vertices than $I$ does. With no mains in $I$ the lower
bound is $m-h$. With $t\ge1$ mains in $I$ and $z$ mains outside
$I\cup N(I)$, at least $\binom t2+tz$ edges were reduced, giving
$m-2t-z\ge m-h-3$. The surplus main weight exceeds $A$, since
$`3(d-c)/(2d)>1`$. Apply the independent-set criterion of the lattice rule.

Otherwise we have the uniform bound
```math
A\le621+56s,\qquad A\le621\quad(d=6,7).              \tag{2}
```
Indeed the ordinary construction at numerator $p-1$ costs less,
so $2dM\ge(p-1)(p-1-d)+2d$. Thus
```math
5A+J=2p-p(p-d)+2dM-2d(m-h-3A/(2d))\ge1-3d\ge-20 .
```
To bound $6A+J$ let $t$ count the labels not divisible by $d$.
On these labels the sum of the remainders $`b_i b_j\bmod d`$
over ordered pairs including the diagonal is at least $t^2$.
For prime $d$ every term is positive. For $d=6$ the residue classes
$2,4$ with combined count $u$ and class 3 with count $w$ contribute
at least $2u^2+3w^2\ge(u+w)^2$, and all pairs involving 1 or 5
have positive remainder. Removing the diagonal loses at most
$(d-1)t$. Thus these labels contribute at most
```math
\left((d+6)^2/4+d-1\right)t-t^2\le49t-t^2\lt 601,
```
using $`b_i(d+6-b_i)\le(d+6)^2/4`$. A multiple above $d$ contributes
at most $(6-d)b_i$, nonpositive for $d\ge6$. In general their total
mass is at most $2ds$, so they add at most $56s$. Subtraction proves (2).

## 3. Uniform persistence and the cost of oversized labels

For $d=6,7$, or for prime $d$ with $s=0$, the ordinary graph
arguments of [Sections 3–4 of the lattice rule](infinitesimal-integers.md)
give, for every independent set $I$ in $G$,
```math
\Delta=b(N(I))-b(I)\ge0,\qquad
\Delta=0\ \Longrightarrow\ |N(I)|\le|I|.
```
Here the small exceptions at $2,8,11,17,31$ were treated in Section 1.
For the complete-clique cases 38 and 534 the direct distribution of
weights there works for all $`c<1`$, so one can also omit them.
If $`\Delta>0`$ then $\Delta\ge1$ and
```math
|N(I)|-|I|\le \Delta/d+A,
```
since $`\sum_i|b_i-d|\le dA`$ over the nonmain vertices.
By (2) the perturbed slack is at least
$`(1-c/d)\Delta-cA>0`$. Equality at zero presents no obstruction
either. This proves (1) in these cases.

It remains to handle oversized labels for $d=2,3,5$. Use the
ordinary weights $\lambda_{ij}$ with incident sums $b_i$ on all
retained tight edges, and write $`q_{ij}=b_i b_j/d`$ on their support.
These are positive integer demands. Weighted AM–GM gives
```math
\begin{aligned}
\sqrt{d-c}\sum_i x_i
&\ge 2\sum_{i\lt j}\lambda_{ij}
               \sqrt{(1-c/d)(1-c/q_{ij})}\\
&=p-c\left(\frac p{2d}+\sum_{i\lt j}\frac{\lambda_{ij}}{q_{ij}}\right)-E,\\
E&=\sum_{i\lt j}\lambda_{ij}
 \left(\sqrt{1-c/d}-\sqrt{1-c/q_{ij}}\right)^2
\le\frac{c^2 A}{4(1-c)} .
\end{aligned}
```
The error vanishes on every main-main edge. The remaining weights
sum to at most $A$, and the estimate follows by rationalizing.
By (3) of the lattice rule the coefficient in parentheses is at most
$n+s/2$. Indeed a positive correction requires two oversized labels
by primality, and bounding the product of their $1-d/b_i$ factors
by their arithmetic mean gives at most $`\sum_{b_i>d}(b_i-d)/(2d)`$.
Now $s\ge1$ and $A\le677s$ by (2), so $`E<cs/2`$. The lower bound is
strictly greater than $p-c(n+s)\ge p-cN$.

Finally the two fine-lattice possibilities in row 2 have $p\ge20$
and eight labels $a=3/2$ or $5/2$, the rest equal to 4. The same
error estimate works with $A=p$. By the fine-lattice calculation
in Section 2 of the lattice rule the coefficient in parentheses is
$p/4+4+p/16-a$. This is at least $p/16$ below $p/2$, whereas
$`E<cp/16`$. The ordinary all-main partition of length $p/2$ is
feasible, so these records are strictly dearer as well.
All equality cases on the ordinary lattice now follow from equality
in (1), completing the proof.
