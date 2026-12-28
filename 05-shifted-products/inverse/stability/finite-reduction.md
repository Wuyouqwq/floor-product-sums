# A finite reduction to integer profiles

Use normalized coordinates, $a_j=(j-c)/(1-c)$ for $j\ge1$,
$`Q_d=\sqrt{a_d}`$, $f(v)=\lfloor(1-c)v+c\rfloor$ and $C(k)=\binom k2$.
Let $g(M)$ be the ordinary minimum at shift zero, with $g(0)=0$.
The arguments below concern the minimum $T_c(M)$ for score **at least**
$M$. They allow a minimizer to overshoot the target.

## 1. A sufficient condition starting at 50

Suppose $`0<c<1/8`$, $k\ge50$ and $C(k)+3\le M\le C(k+1)$.
For $`d\in\mathcal D=\{2,3,5,6,7\}`$ put
```math
H_d(dn+r)=dC(n)+nr\quad(0\le r\lt d),\qquad
p_d=\min\{p\ge0:H_d(p)\ge M\}.
```
Here and below the indices of $H_d$ are integers. Set
```math
Y=\min\left(k+1,\min_{d\in\mathcal D}\frac{p_d Q_d}{d}\right),
\qquad D=Y^2-2M .
```
We may reduce $Y$ using any known feasible normalized mass.
Indeed the initial bound works since $p_d=dn+r$ gives the construction
of $n$ copies of $Q_d$ and $r$ copies of $1/Q_d$, of score $`H_d(p_d)`$.

**Theorem.** Suppose
```math
\begin{gathered}
D+15.1\lt \sqrt8\,Y,\qquad cY\le0.01,\\
M-H_d(p_d-1)\gt 3\quad(d\in\mathcal D). \tag{1}
\end{gathered}
```
Then $T_c(M)$ is the least of $k+1$ and the following integer prices.
Use only rows with $p_d/\sqrt d\le Y$. For each take $p=p_d$ and
maximize the length $n$ over partitions into positive integers
$b_i\le d$ of sum $p$ such that
$`\sum_{i<j}\lfloor b_i b_j/d\rfloor\ge M`$. Its normalized price is
```math
\frac{p-cn}{\sqrt{(1-c)(d-c)}}.                 \tag{2}
```
Use entries $`a_{b_i}/Q_d`$. Apart from $k+1$ ones when that cost
wins, **all minimizers** are exactly the longest qualifying partitions
in the tying rows, up to order and zeros. To obtain just the price
and one witness the [nineteen integer families](../sharp/two-multiplicities.md)
suffice for these rows, by their finite-index result and the
[fixed-index pruning](uniform-catalogue.md). The choice $k+1$
always has the all-ones witness.

Section 4 gives a stronger test in place of $cY\le0.01$, allowing
$cY\le1/4$ and using ordinary prices $g(M-b)$ after deleting groups
of coordinates. No ordinary optimizer classification is needed.

The last line of (1) removes few targets in a long interval.
Among the $k$ integers $`C(k)<M\le C(k+1)`$ it excludes at most
$3\sum_{d\in\mathcal D}(\lceil\sqrt d\rceil+2)$ targets.
Indeed $`\sqrt d(k-1)<p_d\le\lceil\sqrt d(k+1)+d\rceil`$
by the bounds $p(p-d)/(2d)\le H_d(p)\le p^2/(2d)$.
More directly, consecutive $H_d$ values in $`[C(k)-2,C(k+1)]`$
differ by $\lfloor p/d\rfloor\ge (k-2)/\sqrt d-1$.
Each value excludes at most its next three targets.

There is also a direct sufficient margin for the first inequality
of (1). With $p=p_2$ it suffices that
```math
M-H_2(p-1)\gt 6.8+\delta p^2/8,\qquad \delta=c/(1-c).
```
Indeed use $Y\le pQ_2/2$ in $`Y^2-\sqrt8\,Y`$ and expand
$2H_2(p-1)\ge p^2/2-2p+3/2$.
For example if $c(k+1)\le0.01$ then $`\delta p^2/8<0.003k`$
since $p\le1.51k$. At most two row-2 steps have their preceding
value in $`[C(k)-6.8-0.003k,C(k+1)]`$, since successive values there
differ by more than $0.65k$. Thus (1), including the restriction
on $M$, covers at least $0.994k-85$ targets in each such interval.

## 2. A balanced ordinary minimizer for the same demands

Take a shifted minimizer of mass $S\le Y$ other than the $k+1$ ones.
Use its actual pair scores as
demands, even if their total exceeds $M$. Minimize the same demands
at zero shift, obtaining $x$ of mass $t$ and ordinary score $\Phi$.
We have $`k<t\le S`$ by the [sampling inequality](../finite-method.md).
Moreover $`t<k+1`$ even if $S=k+1$. Otherwise the minimizer would
also minimize these same demands at shift zero. On its nonunit
entries multiply the highs by a factor near one and the lows by
its reciprocal. All demands of at least two have strict ordinary
slack and unit demands are preserved locally. Thus the two masses
must agree, contradicting the
[integer endpoint lemma](../plusone/integer-endpoints.md) since
$`M>C(k)`$ and $k+1\ge51$.
The tight-edge weights $\lambda_{ij}$ for this record have incident
sums $x_i$ and are supported on integer products equal to their
positive demands. In particular
```math
\sum_i x_i^2+2\sum_{i\lt j}\{x_i x_j\}=t^2-2\Phi\le D .
```

We use [the ordinary tight-edge bound, Sections 2–3](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md).
It needs only these weights. If $R\le\sqrt8$ and
$2E_j\ge R\sqrt j-j$ for $1\le j\le8$, where
$`E_j=\sum_i\{\sqrt j\,x_i\}`$, it gives $Rt-t^2+2\Phi\le15.1$.
At $R=\sqrt8$ the first condition of (1) contradicts that conclusion.
So for some $j\le7$,
```math
E_j\lt \sqrt{2j}-j/2 .                    \tag{3}
```
The [ordinary row-1 and row-4 bounds](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md)
exclude $j=1$ and the odd numerator at $j=4$ since
$\Phi\ge C(k)+3$. If only $j=4$ with even numerator remains,
$E_4=2(t-k)$ and the tight-edge bound applies with
$`R=2+E_4<\sqrt8`$. But $Rt-t^2+2\Phi\ge t$, a contradiction.

Choose $d\in\mathcal D$ satisfying (3) and write
```math
\sqrt d\,x_i=b_i+e_i,\qquad b_i=\lfloor\sqrt d\,x_i\rfloor,
\qquad p=\sum b_i,\qquad E=\sum e_i .
```
At these cutoffs the [ordinary local results](uniform-catalogue.md#5-from-ordinary-equality-cases-to-the-shifted-tails)
give $\Phi\le H_d(p)+3$. Hence $p\ge p_d$ by (1).
Write $\delta=c/(1-c)$ and
```math
a=(1-1/d)\delta,\qquad s=Q_d/\sqrt d=\sqrt{1+a}.
```
Even under the weaker $cY\le1/4$ we have $`p_d<3k`$ and
$`\delta Y<0.252`$, so
```math
p_d\le p+E=\sqrt d\,t\le\sqrt d\,Y\le s p_d\lt p_d+1 .
```
Thus $p=p_d$.

### Only small labels can pay for a positive error

Put $`U=\sum_{b_i<d}(b_i+e_i)`$. On a weighted edge of demand $h$
the ratios of shifted to ordinary coordinates have product at least
$a_h/h$. Its square root is at least $s$ when $h\ge d$ and always
at least 1. Every weighted edge with $`h<d`$ touches a label below $d$,
so their total weight is at most $U/\sqrt d$. Summing AM-GM gives
```math
S\ge s t-2(s-1)U/\sqrt d,\qquad
E\le 2(1-1/s)U\le aU .                                      \tag{4}
```
The second inequality uses $S\le s p/\sqrt d$. This comparison
charges the displacement of every large entry against its own
tight edges, without requiring an exact shifted block in advance.

## 3. A direct rounding bound

Write $m=\max b_i$, $r_i=i^2\bmod d$ for $`1\le i<d`$ and
```math
K_d^2=\sum_{i=1}^{d-1}i^2/r_i,\qquad
L_d=1+2d(d-1),\qquad
R_m^2=dD-\mathbf1_{m\ge d}m^2 .
```
The remainders are positive by squarefreeness, and $K_d^2\le56.75$.
Let $q_i$ count entries of label $i$ with error at most $1/(2d)$.
Two such entries have ordinary score $\lfloor i^2/d\rfloor$,
since their scaled product is below $i^2+1$. Thus in $d(t^2-2\Phi)$
their class contributes at least
$`i^2 q_i+r_i q_i(q_i-1)\ge r_i q_i^2`$.
Reserve the largest diagonal as well when $m\ge d$.
Consequently
```math
\sum_{i=1}^{d-1}r_i q_i^2\le R_m^2,\qquad
U\le \sum_{i=1}^{d-1}i q_i+L_d E\le K_d R_m+L_d E.              \tag{5}
```
Indeed at most $2d E$ entries have larger errors, and label zero
contributes only its error.

We have $mR_m\le dD/2$. For $m\ge d$ this is AM-GM, and otherwise
$2m\le2(d-1)\le\sqrt{dD}$ by $`D\ge Y>50`$, using sampling at the
feasible bound $Y$. Since $cY\le0.01$ gives $`\delta Y<0.01001`$,
(4)–(5) yield
```math
mE\le\frac{a K_d dD}{2(1-a L_d)}
\le\frac{0.01001\cdot6\sqrt{56.75}\sqrt8}
         {2(1-85\cdot0.01001/50)}\lt 0.66 .
```
As $`E<1`$, every scaled product changes by at most
$`mE+E^2/4<1`$ on rounding all labels down. The rounded products
are integers before division by $d$, so no ordinary score decreases.
Thus $E=0$ by minimality of $x$ for its record. In particular
all $`b_i>0`$. We have forced an integer lattice for this record
even if $p/\sqrt d$ is strictly above $g(M)$.

## 4. Stronger test by deleting a group

Keep (1) except that $cY\le1/4$ is allowed. The following optional
test replaces the numerical argument after (5). Apply it separately
to every row with $`p=p_d\le\sqrt d\,Y`$. Put $`e_*=\sqrt d\,Y-p`$.
For a group of ordinary entries of total label $b$, actual mass $v$
and internal score at most $J$, define
```math
I_b=[b/\sqrt d,\min(Y,(b+e_*)/\sqrt d)],\qquad
B(b,J)=J+\left\lfloor\max_{v\in I_b}v(Y-v)\right\rfloor .
```
The maximum uses the point of $I_b$ nearest $Y/2$. A necessary
condition for this group to occur is
```math
g\big((M-B(b,J))_+\big)\le Y-b/\sqrt d .              \tag{6}
```
Indeed the total fractional mass is at most $`e_*`$. Deletion loses at
most $B(b,J)$ points since the cross score is at most $v(t-v)$.
The remaining vector proves (6). This uses only the old
[ordinary minimum formula](../../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md),
including its exception at 213.

* Try $1\le m\le\lfloor\sqrt{dD}\rfloor$, discarding $m$ if
  $`R_m^2<0`$ or (6) fails with $b=m,J=0$.
* For each $`1\le i<d`$ start with $`Q_i^*=\lfloor R_m/\sqrt{r_i}\rfloor`$.
  For any $`1\le h\le Q_i^*`$ one may reduce $`Q_i^*`$ to $h-1$
  if $`hi>p`$ or if (6) fails at
  $`b=hi,\ J=C(h)\lfloor i^2/d\rfloor`$. Indeed any $h$ entries
  counted by $q_i$ form such a group. Testing just a subset of
  the possible $h$ is valid.
* Set
  $`\displaystyle E_m=\min\left(e_*,\frac{a}{1-a L_d} \min\left(K_d R_m,\sum_{i=1}^{d-1}i Q_i^*\right)\right).`$
  Require $`mE_m+E_m^2/4<1`$ for every surviving $m$.

This suffices for the same conclusion, since $`a L_d<0.43`$,
$`q_i\le Q_i^*`$, and (4)–(5) give $E\le E_m$. One may also
omit the deletion tests entirely when the direct row-specific
bound in (5) suffices.

The [query](query_catalogue.py) uses that last shortcut. Since
$`e_*\le p(\sqrt{1+a}-1)\le ap/2<0.4`$ under $cY\le1/4$,
it suffices to test $`a K_d dD\le1.9(1-aL_d)`$ for each possible
row. Indeed $mR_m\le dD/2$ now gives $mE\le0.95$.
All these comparisons use rational squares only.

## 5. Why the shifted minimizer itself has the stated form

The integer labels just obtained need not yet be bounded by $d$.
We include the weight argument since the ordinary record might be
more expensive than the ordinary optimum. Write $n$ for its length,
$u$ for the count of labels $d$, $A=p-du$, $h=\Phi-M$, and
```math
J=2d\Phi-p(p-d)=
 \sum_i b_i(d-b_i)-2\sum_{i\lt j}(b_i b_j\bmod d).
```
If any label exceeds $d$, splitting it as $d,b_i-d$ preserves all
external scores and earns an internal score $b_i-d$. Repetition
gives a qualifying partition of length
$n+s_0$, $`s_0=\sum_i\lfloor(b_i-1)/d\rfloor`$.
Every partition with labels at most $d$ has the shifted witness
in (2), since
```math
(1-c)\frac{a_i a_j}{a_d}+c=
\frac{ij}d+\frac{c(d-i)(d-j)}{d(d-c)}
```
and the correction is below $1/d$ in our range.

Let $G$ consist of retained ordinary tight edges meeting a label $d$.
At most $h$ ordinary tight edges are missing since the total demands
are at least $M$. We first show that $G$ supports incident weights
$b_i-c$, except possibly for oversized labels in rows 2 and 3.
We use the following elementary bounds.
```math
4A+J\le U_d,\qquad
(U_2,U_3,U_5,U_6,U_7)=(9,30,110,169,240).
```
In rows 2 and 3 assume for now that all labels are at most $d$.
For a prime row, each of the $v$ labels not divisible by $d$
contributes at most $5,10,20,30$ respectively in rows $2,3,5,7$
to the linear sum of $`b_i(d+4-b_i)`$, and the remainders subtract
at least $v(v-1)$. Multiples above $d$ in rows 5 and 7 contribute
negatively. The row-6 estimate is the elementary three-class
quadratic bound in [Section 4 of the lattice rule](infinitesimal-integers.md).

The first inequality in (1) gives
$`2dM>p^2-\sqrt{8d}\,p+15.1d`$, by $Y\ge p/\sqrt d$.
Consequently
```math
\begin{aligned}
2d(u-h-A/d)
 &=2p-p(p-d)+2dM-(4A+J)\\
 &\gt (d+2-\sqrt{8d})p+15.1d-U_d\gt 6d .
\end{aligned}
```
The last comparison holds already at $`p>50\sqrt d-1`$ in every row,
using $`t>k`$ and $`E<1`$. For an independent set in $G$ containing
$v\ge1$ main vertices, if $z$ main vertices are outside the set
and its neighbors then $C(v)+vz\le h$. Thus the neighboring mains
outnumber those in the set by $u-2v-z\ge u-h-3$. For a nonempty
set of nonmain vertices alone the bound is $u-h$. Since
$d(u-h-3)-A$ is a positive integer and $`cu\le cY/\sqrt d<1`$,
the surplus main weight exceeds $A$ even after the perturbation.
The [independent-set criterion](infinitesimal-integers.md)
therefore gives the required weights.

On each edge of $G$ the comparison coordinates
$(b_i-c)/\sqrt{(1-c)(d-c)}$ meet the shifted demand with equality.
Weighted AM-GM on the ratios to these coordinates gives
```math
\sqrt{(1-c)(d-c)}\,S\ge p-cn .
```
Equality forces every coordinate to be its comparison value,
since all incident sums are positive. If $`s_0>0`$ the split witness
would be strictly cheaper.

Finally suppose $d=2,3$ and $`s_0>0`$. Use the original multipliers
scaled to incident sums $b_i$, writing them as $\mu_{ij}$. On their
support $`q_{ij}=b_i b_j/d`$ is a positive integer demand. As in
[the oversized-label argument](explicit-continuation.md), AM-GM gives
```math
\begin{aligned}
\sqrt{(1-c)(d-c)}\,S
&\ge 2\sum_{i\lt j}\mu_{ij}\sqrt{(1-c/d)(1-c/q_{ij})}\\
&\ge p-c\left(\frac{p}{2d}+\sum_{i\lt j}\frac{\mu_{ij}}{q_{ij}}\right)
 -\frac{c^2p}{8(1-c)} .
\end{aligned}
```
The error estimate follows by subtracting the square of the difference
of the two square roots and using $\sum\mu_{ij}=p/2$.
The coefficient of $c$ equals
```math
n+\sum_{i\lt j}\mu_{ij}\frac{(d-b_i)(d-b_j)}{d b_i b_j}\le n+s_0/2 .
```
Indeed only two oversized labels can yield a positive term by
primality. Bound the product of $1-d/b_i$ and $1-d/b_j$ by
their arithmetic mean and sum the incident weights. As
$`cp\le\sqrt d\,cY\le\sqrt3/4`$, the error is below $cs_0/2$.
Again the split witness is strictly cheaper. This proves (2) and
the equality assertion in both versions of the theorem.

## 6. Example inside a plateau

Take $M=4966$, so $k=100$. For every $`0<c\le1/500`$ the unique
minimizer consists of **69 copies of $Q_2$ and four of $1/Q_2$**.
Its score is 4968.

In row order $2,3,5,6,7$ the indices are $142,175,226,248,268$
and the differences $`M-H_d(p_d-1)`$ are $66,7,16,5,7$.
Here $`Y=71Q_2<100.5`$, $`D<161`$, $`cY<1/4`$, and only row 2
has $p_d/\sqrt d\le Y$. In that row $a\le1/998$, $K_d=1$,
$L_d=5$, so (5) gives $`mE\le161/(998-5)<0.17`$ directly.
At $p=142$ the score with $\ell$ ones in label coordinates is
$4970+\ell(2-\ell)/4$. The greatest allowed even $\ell$ is 4,
proving the claim.
