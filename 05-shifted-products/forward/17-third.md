# XVII B. A graph transfer at the third square root

Use the normalized notation of [Part I](01-stable.md). Write
```math
H=\sqrt3,\quad \delta=c/(1-c),\quad
Z=\sqrt{a_3(c)},\quad z=Z/H=\sqrt{1+2\delta/3}.
```

**Theorem.** Let $k\ge200$, $0\le c$, $ck\le6-2\sqrt2$. Fix a graph of
positive integer edge demands of sum $B\ge C(k)+1$, without isolated
vertices. Suppose it has a realization of mass $`M<k+1`$ at shift $c$.
Let $x$ be its minimum-mass realization at zero shift. If
```math
E=\sum_i\{H x_i\}\lt 1/2,
```
then a list of copies of $Z,1/Z$ of mass at most $M$ scores at
least $B$ at shift $c$.

In particular any strict improvement on the $d=3$ candidates of
[Part II](02-transition.md) forces $E\ge1/2$.
The proof needs no assumption about the stable or $d=2$ prices.
It follows the fixed-graph argument in
[Part XIII B](13-transfer.md) and the increment accounting
of the [shifted replacement lemma](15-replacement.md).

## 1. Ordinary score

Write $`Hx_i=b_i+e_i`$ with $b_i$ integral and $`0\le e_i<1`$,
$P=\sum b_i$, $Y=\sum x_i=(P+E)/H\le M$.
The ordinary score $B_x$ can exceed the demand sum.
By the diagonal bound $`Y>k`$. Let $`\ell_1,\ell_2`$ count labels
one and two, $`\ell=\ell_1+\ell_2`$, $`W=2\ell_1+\ell_2`$.
We claim
```math
\boxed{\quad 6B\le6B_x\le P^2-3P+3\ell-\ell^2-2\ell_1\ell_2 .\quad} \tag{1}
```

Call labels at least four large, the rest small.
Put $`t_{ij}=\lfloor x_i x_j\rfloor-b_i b_j/3`$.
Two small labels have no positive increment. For a pair $1,2$
the product $`(b_i+e_i)(b_j+e_j)`$ is strictly below three since
the sum of the two errors is below $1/2$. The other small pairs
follow directly. Thus on pairs of labels in $`\{1,2\}`$ the
increments are $-1/3$ for equal labels and $-2/3$ for unequal ones.

Write $L,X$ for the sums of errors on small and large labels.
For a large $i$, let $q_i$ be the sum of positive increments
against small labels. On each contributing pair $`b_j\le6t_{ij}`$
by integrality. Since
$`3t_{ij}\le (b_i+e_i)e_j+b_j e_i`$, we have
```math
3q_i\le\frac{(b_i+e_i)L}{1-2e_i}
\le\frac{b_i+e_i}{2}-(b_i+e_i)(X-e_i).
```
Here $`L\le1/2-e_i-(X-e_i)`$.
For large pairs the sum of $`3[t_{ij}]_+`$ is at most
$`\sum_{\rm large}(b_i+e_i/2)(X-e_i)`$.
Consequently, writing $P_h$ for the sum of large labels,
```math
3\sum_{i\lt j}[t_{ij}]_+\le P_h/2+X/2\lt P_h/2+1/4 .
```
The left side is integral, hence at most $P_h/2$. Thus the
positive increments are paid for by
$`\sum_{\rm large} b_i(b_i-3)/6`$.
Substitution in
$`6B_x=P^2-\sum b_i^2+6\sum_{i<j}t_{ij}`$ gives (1).

We shall use
```math
\ell\lt 2.1\sqrt k,\qquad W\lt 4.2\sqrt k,\qquad
0\le z-1\le\delta/3\lt 1.075/k . \tag{2}
```
Indeed (1) gives $\ell^2-3\ell\le(9-3H)k-3$ by $`P<H(k+1)`$.
Substitute $2.1\sqrt k$ to get the first claim.
The same count applies to any list made from labels $1,2,3$
whose numerator is $P$ and whose ordinary lattice score is at
least $B$, by the same identity.

## 2. The shift and the range $E\ge4.2(z-1)$

Take nonnegative multipliers $\lambda$ on the ordinary tight
edges, with incident sums $x_i$ as in Part XIII B. For an edge
of demand $m$, AM–GM on the ratios of new to old coordinates
contributes at least
$2\lambda z_m'$ to $M$, where
$z_m'=\sqrt{1+(1-1/m)\delta}$. All edges with demand at least
three supply $z$. At demand two,
$z-z_2'\le(z-1)/4$ by concavity of the square root.
At demand one the shortfall is $z-1$.

Every edge of demand one has an endpoint of label at most one,
and every edge of demand two has one of label at most two.
Charge the entire shortfall at such an endpoint, using one
of them if both qualify. Per unit of weight, in units of $z-1$,
the charge is at most two on labels zero and one, and at most
$1/2$ on label two. Hence
```math
HM\ge z(P+E)-(z-1)(W+2E)
      = zP+(2-z)E-(z-1)W. \tag{3}
```

At numerator $P$, a list of labels $1,2$ completed with main
labels $3$ is realized by $1/Z,a_2/Z,Z$, respectively.
For weight $`W'=2\ell'_1+\ell'_2`$ its cost multiplied by $H$ is
```math
zP-(z-1)\gamma W',\qquad \gamma=(1+1/z)/2. \tag{4}
```
The pair scores are exactly the ordinary lattice scores
$`\lfloor b_i b_j/3\rfloor`$ by substitution, since $`\delta<.0162`$.

Suppose $E\ge4.2(z-1)$, which includes all cases at $c=0$. For $\ell\ge3$ take the largest integer
$l\le\ell$ congruent to $P$ modulo three. Otherwise use
$l=P\bmod3$. Take $l$ labels one and complete the numerator.
The score is
```math
\frac{P^2-3P+3l-l^2}{6}\ge B .
```
Indeed $l\ge\ell-2$ and $3l-l^2\ge3\ell-\ell^2$ except possibly
when $l=0$, $\ell=1,2$. In that case $P^2-3P$ is divisible by
six and the possible difference of two is absorbed by integrality
in (1). Also $`l<P`$ by (2) and $`P>Hk-1/2`$.

The price comparison follows from
```math
W-2\gamma l\le4+(1-1/z)l
\lt 4+1.075\cdot2.1/\sqrt k \lt  4.2(2-z).
```
Thus (3) covers (4).

## 3. Very small error implies an exact lattice

Assume now $`c>0`$ and $`E<4.2(z-1)`$. Every label satisfies $`b_i<3\sqrt k`$,
since $`x_i^2\le Y^2-2B_x<3k`$.
For each edge
```math
0\le (b_i+e_i)(b_j+e_j)-b_i b_j
\le 3\sqrt k E+E^2/4\lt .959
```
by (2). On a tight edge the first product is an integer, so
the difference vanishes. Every vertex lies on a positive tight
edge by the multipliers, giving $E=0$ and $b_i\ge1$ throughout.

If some label is at least four, the right side of (3) can be
increased by $.24(z-1)b_i$ for one such vertex $i$.
Indeed on its incident tight edges the product of the two labels
is $3m$. Demand one is impossible. At demand two the labels must
be $6,1$, so the allowance of two on the label one exceeds the
needed $1/2$ by $1.5$. Demand three would require labels $9,1$,
again leaving the entire allowance on label one. At demand at
least four each unit of edge weight supplies an extra $.24(z-1)$
since
```math
\frac{z_4'-z}{z-1}
=\frac{z+1}{8(z_4'+z)}\gt .12 .
```
Summing at the one selected vertex justifies the increase.

Split every label $b$ into $\lfloor b/3\rfloor$ threes and
one remainder if nonzero. Between two replacement groups the
ordinary score is $`\lfloor b_i b_j/3\rfloor`$, and all internal
scores are nonnegative. The weight satisfies $W'\ge W$.
As $`(1-\gamma)W<1.075\cdot2.1/\sqrt k<.16`$ by (2), the increased
bound in (3) covers (4). This settles all oversized labels.

## 4. Only labels one, two and three

Suppose $E=0$ and all labels are at most three. Write $N$ for
the number of threes, $`r=\ell_1+2\ell_2`$ and
```math
D=3C(N)+Nr+C(\ell_2)-B\ge0.
```
The canonical list at these labels again has weight $W$.
If $D\ge r$, replace one three by three ones.
This loses exactly $r$ points and increases the weight by six,
so (3) covers (4) by $`(1-\gamma)W<.16`$.

Suppose $`D<r`$. We show directly that the canonical shifted list
minimizes mass for the given graph. Among the $N$ main vertices
at most $D$ pairs fail to have demand three. Every low vertex
of label $i=1,2$ has at least $N-D$ main neighbors with full
demand $i$, since each missing unit counts against $D$.
We have by (2)
```math
r\lt .297k,\qquad N=(P-r)/3\gt .478k,\qquad N-r\gt .181k .
```
For the first inequality use $`4.2/\sqrt{200}<.297`$.
Give each low vertex its canonical weight $a_i/Z$ split uniformly
over its full neighbors. On every main vertex the remaining
weight needed for total $Z$ is between $.44Z$ and $Z$ because
```math
\frac{\ell_1+a_2\ell_2}{Z^2(N-D)}
\le\frac{(1+\delta)r}{3(N-r)}\lt .56.
```

The graph of demand three supports these remaining weights.
Indeed every independent set has size at most
$`1+\sqrt{2D}<.06k`$ since all its pairs are missing.
A nonempty independent set has at least $N-1-D\ge N-r$
neighbors, with total remaining weight at least
$`.44Z(N-r)>.06kZ`$. Thus the weighted Hall condition holds for
independent sets. It holds for every set $A$ by applying it to
$A\setminus N(A)$, whose neighbors lie in $N(A)\setminus A$.
Take a flow in the bipartite double cover with these row and
column totals and symmetrize. This gives nonnegative undirected
edge weights with the prescribed incident sums.

Every edge carrying weight is tight at the canonical shifted
list, which also realizes all demands since its pair scores
equal the ordinary scores. Weighted AM–GM on the ratios now
bounds any shifted realization below by this cost. In particular
the list costs at most $M$.

## 5. Retaining just the third-root candidate

In each list constructed above replace two labels two by a
three and a one. This has identical cost since $`2a_2=a_3+1`$.
The internal pair scores one in each case and the cross scores
with any label $1,2,3$ do not decrease. Replace a remaining single
two by two ones, saving $\delta/Z$ with unchanged scores since
no other two remains. This proves the theorem.

For the candidate formulation take any $`M\le T<k+1`$ and put
$p=\lfloor3T/Z\rfloor$. If $P\le p$, the ordinary $d=3$ base
score $H_3(p)$ dominates the constructed score. Otherwise
(2) applied to the final list with $l$ ones gives
```math
P-3T/Z\le2\delta l/Z^2\lt 1,
```
so $P=p+1$. The extra-numerator rule of Part II takes the
smallest affordable nonnegative count of ones of this residue.
It scores at least as much, since removing three ones in
exchange for a main term adds the number of remaining ones
to the score. This proves the stated implication for the actual
two levels of the candidate search.
