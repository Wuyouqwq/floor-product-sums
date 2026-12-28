# I A. The zero plateau by inequalities and the largest high counts

Use [Part I](01-stable.md). Put
```math
d=\delta=c/(1-c),\quad a=2+d,\quad b=3+2d,\quad p=5+4d,\qquad
L=\min(1,\tau_1),\quad R=\min(1,\tau_2).
```
For a tail the labels, errors and gains are
$`b_i=f_c(y_i)`$, $`e_i=y_i-b_i`$ and $`g_{ij}=f_c(y_i y_j)-b_i b_j`$.
Write $E=\sum e_i$, $`K=\sum_{i<j}g_{ij}-\sum_i C(b_i)`$.

The zero-plateau rows below are the ones in
[the component classification](../inverse/tailopt/stable-components.md). Here we give a hand proof
without an interval enumeration, valid even for $c=0$ as a tail
statement. Sections 3 and 4 give the sharp high-count and label-sum
bounds, their interlacing transitions and two permanent gaps.

## 1. All tails at $`E<L`$, $K=0$

Call a vertex active if some incident gain is positive.
After discarding inactive vertices, the following list is exhaustive.
An edge in the table means one unit of gain. Every other gain vanishes.
The integer $r$ is positive, and square brackets denote repetition.

| Graph | Labels and edges | Unique least-error list | Error |
|---|---|---|---|
| Empty | none | empty | $0$ |
| $Z_r$ | center 0 joined to $r$ twos | $`1/a,a^{[r]}`$ | $z_r=1/a+rd$ |
| $O_r$ | center 1 joined to $r$ twos | $`b/a,a^{[r]}`$ | $o_r=1-1/a+rd$ |
| $D_r$ | center 2 joined to one 1 and $r$ twos | $`p/a,ab/p,a^{[r]}`$ | $v_r=p/a+ab/p-3+rd$ |
| Triangle | three twos, all pairs | $`(\sqrt p)^{[3]}`$ | $t=3\sqrt p-6$ |

Each row occurs exactly when its price is below $L$. All realizations
are obtained by taking the stated labels and the lower product bounds
from the indicated edges, with arbitrary further entries of labels 0 or
1, subject only to $`E<L`$. Indeed each sublist has $K\le0$ by Part I,
because its error is at most $E$. Thus the total gains cannot exceed
the diagonal costs, and no accidental gain is possible. In particular
every high label ($b_i\ge2$) is active, and
```math
\sum_{j\ne i}g_{ij}\ge C(b_i)
```
by deleting $i$. There is no gain between two low labels ($b_i\le1$).

### An ordinary error bound for all shifts

If there is just one high and it is a two, the total gain is exactly
one, giving $Z_1$ or $O_1$. The case without highs is immediate.
Otherwise retain the original gains, use auxiliary labels
$`w_i=\max(1,b_i)`$, and use errors $`x_i=e_i`$ on lows.
On highs subtract $d/2$ from $e_i$ to form $x_i$, except that for
a sole high of label at least three subtract $d$. Then
```math
x_i\ge0,\qquad W=\sum_i x_i\lt \theta=2\sqrt2-2,\qquad
g_{ij}\le w_i x_j+w_j x_i+x_i x_j. \tag{1}
```
The total bound follows from $`E<2\sqrt{2+d}-2\le\theta+d/\sqrt2`$.
For a positive gain between highs the product threshold supplies at
least $`d b_i b_j`$ above $`b_i b_j+g_{ij}`$. The subtraction costs at
most $`d(b_i+b_j+1)/2`$. With a label one the threshold supplies
$d b_i$ and the subtraction costs at most $2d$. With a label zero
the formal promotion adds $e_i$ to the old unrounded increment,
and the subtraction costs at most $d$ for multiple highs or $2d$
for the sole high. These are covered by $`e_i\ge(b_i-1)d`$.
This proves (1).

### A gain between a low and a two

Fix such a pair. It gains one by the sublist bound and has combined
auxiliary error $s\ge1/2$, by (1). The outside error $T=W-s$
is below $1/3$.

We first exclude all outside labels $j\ge3$. The sublist consisting
of the fixed pair and every outside label at most two already
has $K\le0$. We will show that the total gains involving larger
labels are strictly below the sum of their diagonal costs if any
occur. Charge each edge between two such labels $i,j$ by assigning
at most $`(w_i+x_i)x_j`$ to endpoint $i$ and at most
$`(w_j+x_j)x_i`$ to endpoint $j$. This is possible by (1).
On the other edges assign the entire gain to the large endpoint.

A three of error $x$ can obtain at most two units against the fixed
pair. Otherwise the sum of its two auxiliary products is at least
$3(1+2)+3=12$, giving $`W\ge2\sqrt{12}-6>\theta`$.
There is no outside gain with a label at most two since
$`3e+2x+xe\le3(e+x)<1`$ for the partner's auxiliary error $e$.
The assigned amount from other large labels is at most
$`(3+x)(T-x)\le3T<1`$, leaving the total below three.

For $j\ge4$ of error $x$, a positive outside gain $g$ with an
auxiliary label at most two satisfies $(1-2x)g\le(j+x)e$ by
integrality. The assigned amount including the fixed pair is thus at most
```math
(j+x)s+3x+\frac{(j+x)(T-x)}{1-2x}
\le(j+x)W+3x\lt  j+4/3\lt C(j),
```
using $T\le1/2$. This excludes all large labels.

There is now no gain among outsiders, by (1) and $`T<1/3`$.
No further low can gain against the fixed two, by the sublist bound.
Every outside two therefore gains once with the fixed pair.
They all gain against the same member of it by monotonicity in their
coordinates. This gives the first two stars if that member is the low.
Otherwise the low cannot be a zero. Indeed, with center $z$ the
three entries would have error at least
```math
z+(1+p)/z-4\ge2\sqrt{6+4d}-4\gt 2\sqrt{2+d}-2.
```
The last inequality follows at zero and by differentiation.
This leaves $D_r$.

### No gain between a low and a two

Delete any two with incident gain exactly one, repeating as long as
possible. Every deletion preserves $K=0$. Retain the auxiliary errors
from (1). On the remaining list every two has at least two incident
units, and every other high has at least its diagonal cost.

Suppose there is still a high. Write $r$ for the number of twos,
$m$ for the largest label, $B$ for the sum of the high labels and
$`D=\sum_{b_i\ge4}b_i(b_i-3)/2`$. Write $F,T,T_2$ for the sums of
auxiliary errors on lows, highs and twos, respectively, so $W=F+T$
on this list. For high $i$ of label $j$ let $q_i$ be its gain
against all lows. Then $q_i=0$ on twos and $q_i\le j-1$ on
the others. Indeed $`(1-x_i)q_i\le(j+x_i)F`$ by (1), so $q_i\ge j$
would give $`W\ge1-x_i(1-x_i)/(j+x_i)\ge11/12`$ for $j\ge3$.

Summing (1) on high pairs and using
$`\sum q_i\le (B-2r+T)F+\sum q_i x_i`$ gives
```math
0=K\le r-D-B(1-W)+W^2/2-2rF-\sum_{\rm high}(b_i-q_i)x_i .
```
If $r=0$, $B\ge3$ gives a contradiction. Otherwise the last two
deductions together are at least $W+T_2+(2r-1)F$.
Use $`W<\theta`$ in the increasing function
$-B(1-W)+W^2/2-W$ to obtain
```math
0\lt .657r-.171\sum_{b_i\ge3} b_i-D-.485-T_2. \tag{2}
```

Take a smallest-error two, of error $x$. Select two units of its
incident gain. Let $s$ count the twos among the distinct partners
selected, whose combined labels are $J$. Then
```math
1\gt W\ge(r-s)x+\frac{2-Jx}{2+x},\qquad 2(r-s)\le J. \tag{3}
```
Indeed $`x>0`$ and $`(r-s)(2+x)<1+J`$. Thus $r\le\max(m,4)$,
and (2) excludes $m\ge4$ since $`.486m-m(m-3)/2-.485<0`$.
No two twos can gain twice, since this requires
$`W\ge2\sqrt6-4>\theta`$.

* If $r=1$, (2) excludes threes and the two has no partner.
  If $r=2$, (2) allows at most one three. Without it two incident
  units are impossible. With it $`T_2<.316`$, so the twos cannot
  gain together. A double against the three gives
  $W\ge2x+(2-3x)/(2+x)\ge1$.
* For $r=4$, (3) forces $s=2$, whence
  $`W\ge2x+(2-4x)/(2+x)\ge4\sqrt5-8>\theta`$.
* Let $r=3$. Two selected units against threes give
  $`W\ge3x+(2-6x)/(2+x)>.95`$.
  With one two and one three the bound is
  $`\displaystyle W\ge2x+\max\{x,(1-2x)/(2+x)\}+(1-3x)/(2+x) \ge22/\sqrt5-9>\theta .`$
  The expression decreases until $x=\sqrt5-2$ and increases
  thereafter. Thus the smallest two gains with both other twos.
  They form a triangle by monotonicity. Its error
  $`T_2\ge3(\sqrt5-2)>.708`$ leaves less than $.121$ elsewhere.
  A three of error $h$ cannot gain with any low or another three,
  and its gain against the triangle is at most
  $`(3+h)(.829-h)+6h<3`$. No three remains.

The triangle admits no restored two, since an edge to it would give
two disjoint gaining pairs of twos, of cost at least $4\sqrt5-8$.
If no high remained, the first restoration would need a low-two
gain, also impossible. This proves the classification.

## 2. Prices and all score graphs

The triangle price follows by summing pairwise AM–GM. The low
centers in the first two stars have partner requirements $1,b$,
respectively. With center $z$ the sum is at least
$z+r\max(a,B/z)$, where $B=1,b$. Its unique minimum is at $z=B/a$
since $`B<a^2`$. For $D_r$ the bound is
```math
z+b/z+r\max(a,p/z).
```
Feasibility forces $`d<1`$ since a two costs at least $d$.
Here $`b<(p/a)^2<b+p`$, by $p-a^2=1-d^2$, $`a^2>b`$ and
$(p+b)a^2-p^2=7+16d+16d^2+6d^3$. Thus the two branches
meet at the unique minimum $z=p/a$.

Conversely a star price below $L$ forces $`d<1`$.
For the third star use $p/a\ge5/2$ and $`ab/p>1`$.
The listed coordinates have the stated labels and meet all
products by substitution. For the triangle the price below one
forces $`d<1/9`$, ensuring $`a\le\sqrt p<3`$. This proves the table.

For $`0<c<1`$, $k\ge1+16/c$ and $`u<L`$, take all rows of price
at most $u$. With $A=\sum b_i$ on the active tail append $k-A$
ones and prescribe all positive edge scores as lower bounds.
Every realization within budget is optimal, allowing further
isolated coordinates. Conversely every optimum arises this way,
by the score-graph reduction of Part I. The stronger reduction
in [the component classification](../inverse/tailopt/stable-components.md), Section 2, also allows
$k\ge10$, $ck\ge4$.

For clarity, in the first range $`2A+2<k`$ because the high count
is below $1/d$ and $A$ is at most twice this count plus one.
Every graph therefore fits, and the designated ones form a
majority of its active score matrix. In the sorted minimum this
block straddles the middle. Scores against one such anchor
recover the labels, then erasing the gain-free ones recovers
the row and multiplicity. Each table price really minimizes
mass even with variable anchors. If their minimum $z$ is below
one, fixing all to one preserves the requirements and reduces
the sum, since the other anchors are at least $1/z$.
For $z\ge1$ fix them to one and multiply the tail by $z$.
The latter costs at most $(A+1)(z-1)$, strictly below the
saving when $`z>1`$. Thus the minima in the table are also the
unique graph minima after padding.

### Which actual labels can change within one graph?

Fix $`c>0`$, $k\ge1+16/c$, $`u<L`$ and one of the allowed score
graphs, including its anchors. Call the labels at the graph
minimum canonical. At its exact opening budget this is the
only realization up to permutations and zeros. At every larger
budget on the plateau, there are two possibilities for the
actual labels $`f_c(y_i)`$.

* One anchor may drop from 1 to 0, with every other label unchanged.
* Alternatively any subset of the $r$ star leaves may drop from
  2 to 1. All other labels are unchanged. The empty subset is allowed
  for every graph.

At most one anchor can be below one. Each vertex has another
anchor at least one, so the edge to that anchor bounds the actual
label above by its canonical value. In particular isolated entries
have label zero. If one anchor is below one then the requirements
against it force the other labels to remain at their canonical values.

Suppose all anchors are at least one. A non-anchor of class one
has an edge of score three to a class-two partner, whose coordinate
is below $b$. Thus the class-one vertex cannot be below one.
Each star leaf is at least one as well, by its demand $1,3,5$
against a center below $1,a,b$ respectively. In the triangle a
coordinate $`z<a`$ would give combined error relative to the three
canonical twos of at least
```math
z+2p/z-6\ge a+2p/a-6=a+2-6/a\ge1.
```
For the center $`z<a`$ of $D_r$, use one leaf and its class-one
neighbor. These three entries would similarly give
```math
z+(p+b)/z-5\ge a+(p+b)/a-5=a+1-4/a\ge1.
```
Every other leaf then exceeds $a$, making either case impossible.

For the first change, start at the minimum, divide one anchor
by $`s>1`$ and multiply every other coordinate by $s$.
For the second, multiply all anchors and the center by $s$
and divide exactly the chosen leaves by $s$. The only decreased
products requiring a check are between leaves and against the
additional class-one neighbor of $D_r$. They have strict slack
at $s=1$ by $`a^2-a_4=d+d^2>0`$ and $`ab/p>1`$. Thus all claimed
patterns occur for $s$ sufficiently close to one, by the budget
slack and global optimality.

## 3. Sharp complexity on the first plateau

Assume $`d>0`$ and $`0\le u<L`$. For a fixed positive number $n$ of
highs the unique least-error tie is $Z_n$ whenever feasible, up
to order, ones and zeros. Indeed
```math
o_n-z_n=d/a,\qquad
v_{n-1}-o_n=\frac{2(a-1)^2(3-a)}{ap}\gt 0\quad(n\ge2)
```
whenever the latter star is feasible. A feasible triangle also
costs more than $O_3$, since $`d<1/9`$ gives
```math
3(\sqrt p-a)=\frac{3(1-d^2)}{\sqrt p+a}\gt \frac23\gt 1-1/a .
```
In particular the first nonempty graph enters at $z_1$.
It can occur somewhere below the first jump exactly for
```math
c\lt (3-\sqrt5)/2 .
```
Indeed $`z_1<1`$ is $`d^2+d<1`$ and for $`d<1/4`$ we have
$`z_1\le1/4+4/9<\tau_1(0)`$. For $d\ge1/4$ the plateau fills the row.

The maximum number of highs and the maximum sum of active labels are
```math
\boxed{\qquad
N=\left[\left\lfloor\frac{u-1/a}{d}\right\rfloor\right]_+,\qquad
A_{\max}=2N+\mathbf1_{\{N\ge1,\ o_N\le u\}} .
\qquad} \tag{4}
```
Indeed the cheapest way to have $n$ highs and an active one is
$O_n$. The largest number of active tail vertices is $N+1$
if $`N>0`$, and zero otherwise. At most one active zero and at
most one active one occur, and they cannot both occur. Thus
all these bounds refer to the gain graph even though arbitrary
inactive low entries can enlarge the list.

The high-count bound still holds for arbitrary realizations in
the stated stable range. Within a single $Z_r$ graph with slack
the actual high count can vary from zero to $r$. In particular
this range can grow without bound at a fixed fractional budget
$`1/2<u<\tau_1(0)`$ as $c\downarrow0$.

The active-label sum in (4) behaves differently. Among arbitrary
realizations with $`u>0`$, the maximum number of vertices of positive
gain degree is exactly $k$, and their maximum actual label sum is
exactly $k-1$. Indeed every listed graph has at most $k$ nonisolated
vertices. The total actual label sum is at most $k$, and at equality
the list is itself a tail with $`E<L`$, giving the much smaller
bound (4). To attain both maxima take the all-ones graph with
coordinates $`1/s,s^{[k-1]}`$ for $`s>1`$ sufficiently close to one.
Every pair scores one and every vertex has positive gain degree.

Fix $`1/2<u\le\tau_1(0)=13/\sqrt5-5`$. The entire positive-shift
axis lies on the first plateau for this budget. For $n\ge1$
let $`\zeta_n,\omega_n`$ solve $`z_n=u,o_n=u`$, respectively,
in the variable $d$. Then
```math
\zeta_n\gt \omega_n\gt \zeta_{n+1},\qquad
\zeta_n=\frac{u-1/2}{n-1/4}+O(n^{-3}),\qquad
\omega_n=\frac{u-1/2}{n+1/4}+O(n^{-3}).
```
Indeed both prices increase strictly and $`z_n<o_n<z_{n+1}`$.
The expansions follow from $1/a=1/2-d/4+O(d^2)$.
As $c$ decreases, $A_{\max}$ jumps from zero to two at $\zeta_1$ and then visits every larger integer, changing by one at each subsequent transition.
The high count changes at the $\zeta_n$ alone, and $cN\to u-1/2$.

## 4. Sharp permanent drops across the two jumps

Assume $`d>0`$. Let $H_i$ be the largest number of high labels on the whole
plateau of gain $i$, when it exists. For $x\in\mathbb R$ write
$`Q(x)=[\lceil x/d\rceil-1]_+`$. By (4) and Part I, with
$J,h,V$ as there,
```math
H_0=Q(L-1/a),\qquad H_1=\max(2\mathbf1_{J\lt R},Q(R-h)),
\qquad H_2=1+3\mathbf1_{V\lt 1}.
```
These high-count maxima also apply to all realizations when
$k\ge1+16/c$. Indeed the minimum of each optimal score graph on
any plateau has at least three anchors by Part I. As above these
bound every actual label by its canonical value.

Whenever the indicated jump exists, the sharp gaps are
```math
\boxed{\qquad H_0-H_1\ge2,\qquad H_1-H_2\ge3.\qquad} \tag{5}
```
In particular these decreases cannot be recovered by moving
farther into the next plateau. Both are sharp.

For the first gap $`d<1/4`$. We have $H_0\ge2$, and $H_0\ge4$
for $d\le1/10$. As in the component-peak comparison, $L-1/a$
is concave in $d$, so compare with $2d$ and $4d$ at zero and
the two respective right endpoints. For $d\ge1/10$, both
$J$ and $h+d$ already exceed one, so $H_1=0$.
This leaves $H_1\ge3$, requiring $`3d<R-h\le1/6`$.
But
```math
(L-1/a)-(R-h)\ge\tau_1(0)-2/3\gt 1/9\gt 2d .
```
This proves the first bound, with equality for example at $d=1/5$.

For the second gap $`d<.032`$. The derivatives in $d$ of
$U=4\sqrt a-1/\sqrt a-4$ and $V=4\sqrt p-8$ exceed $1.54$
on $`[0,.032]`$, directly. Also $h'\le.75$ by Part I. Hence
```math
R-h\ge4\sqrt5-8-5/6+.79d\gt .1109+.79d .
```
This exceeds $4d$ throughout the range and exceeds $7d$
when $`d<1/64`$, precisely the case $`V<1`$. This proves the second
bound. At $d=.03$ we have $H_1=4$ and $H_2=1$.

Finally the two losses diverge as $c\downarrow0$. The formulas give
```math
\lim c(H_0-H_1)=13/\sqrt5-5-1/2-(4\sqrt5-8-5/6),\qquad
\lim c(H_1-H_2)=4\sqrt5-8-5/6.
```
