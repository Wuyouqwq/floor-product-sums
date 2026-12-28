# Positive offsets at a fixed target as the shift tends to zero

Write $g_0(M)$ for the least ordinary sum reaching $M$ and $T_c(M)$
for the least **normalized** sum reaching $M$ with pair scores
$f_c(v)=\lfloor(1-c)v+c\rfloor$. Thus the least original sum is
$`\sqrt{1-c}\,T_c(M)`$. Put
```math
a_i=(i-c)/(1-c),\qquad Q_d=\sqrt{a_d},\qquad
h_d=a_{d-1}/Q_d,\qquad l_d=1/h_d,\qquad \rho=a_2/Q_5 .
```

**Theorem.** Fix $M\ge381$. Suppose the
[ordinary minimum](../../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)
is $(p+e)/\sqrt d$ with $`0<e<1`$ in row $`d\in\{2,3,5,6\}`$.
For all sufficiently small $`c>0`$ the unique minimizer, up to
permutation and zero padding, is
```math
Q_d^{[n]}\cup Y,\qquad
n=\frac{p-b}{d},\qquad b=\sum_{y\in Y(0)}\lfloor\sqrt d\,y\rfloor .
```
Use the tail below matching $p\bmod d$ and $e$ at $c=0$, equivalently
the [seven-row table](../seven-rows.md) at the ordinary winning offset.
The minimum is $`T_c(M)=nQ_d+\sum Y`$. The score equals the ordinary
maximum at $g_0(M)$, even when that maximum is $M+1$.

| $d$ | $Y$ | Choices | Count |
|---:|---|---|---:|
| 2 | $`(Q_5^{[s]},\rho^{[\mathbf1_{s\le4}]})`$ | $3\le s\le6$ | 4 |
| 3 | $`(h_3^{[s]},l_3)`$ | $2\le s\le4$ | 3 |
| 3 | $`(x,y,y,z)=(\sqrt{a_2/a_3},\sqrt{a_3/a_2}^{[2]},\sqrt{a_2a_3})`$ | | 1 |
| 5 | $`(h_5^{[s]},l_5)`$ | $2\le s\le5$ | 4 |
| 5 | $`(h_5^{[s]},l_5,l_5)`$ | $s=4,5,7$ | 3 |
| 5 | $`(Q_2^{[s]},\rho^{[t]})`$ | $s=3,4$ and $t=0,1$ | 4 |
| 6 | $`(h_6^{[s]},l_6,l_6)`$ | $3\le s\le7$ | 5 |

These 24 tails use seven of the
[families with two free multiplicities](../sharp/two-multiplicities.md).
Rows 2 and 5 with both $`Q_2,Q_5`$ use the same two families.
The smallness bound may depend on $M$. Taking the minimum of finitely
many such bounds covers any fixed finite range simultaneously.

## 1. Only ordinary optimal demand graphs matter

Assign nonnegative integer demands $m_{ij}$ of total **exactly** $M$
to pairs and discard isolated vertices. There are finitely many such
graphs up to relabeling, since each uses at most $2M$ vertices. A list
reaching $M$ admits such an assignment bounded by its pair scores.
For any graph the required products are $`y_i y_j\ge a_{m_{ij}}`$ on
positive edges, so a minimum exists by closedness and a sum bound.
Any coordinate discarded in passing from a minimizing list to these
constraints has to be zero.

Each graph minimum is nondecreasing in $c$. At $c=0$ the minima
strictly above $g_0(M)$ have a positive gap from it by finiteness.
Scaling an ordinary optimizer by $(1-c)^{-1/2}$ meets all its original
demands. Thus for small $c$ only graphs with ordinary minimum
$g_0(M)$ can compete. Each is obtained by lowering the edge scores
of an ordinary optimizer to total $M$.

By the [classification for the inequality constraint](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md)
and the [equality table](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md),
the ordinary optimizers are the displayed lists at $c=0$ with the
following additional choices at the same $p,e$.

* In row 3 one can replace $s=4$ by $s=1$ in the $h_3$ list.
* In row 5 one can replace $s=7$ by $s=2$ in the two-low list.
* In rows 5 and 6 the two lows may be combined into one, also for
  the additional $s=2$ choice in row 5. Use $`a_2/h_d`$ for this single
  coordinate when deforming the graph.

The main count adjusts to the same $p$. The maximum possible $b$
in rows $2,3,5,6$ is respectively $18,9,30,37$. Since $`g_0(M)>28`$,
we have $p\ge\lfloor28\sqrt d\rfloor$, hence respectively
```math
n\ge11,\quad n\ge13,\quad n\ge7,\quad n\ge6 .
```
All ordinary edge scores are required in full, with one possible
exception. In row 2 with $s=6$ the ordinary increment jumps from 1
to 3. At the lower target of a two-target plateau one arbitrary edge
demand is reduced by one.

## 2. Exact minimization on the surviving graphs

At a feasible list $v$, put nonnegative symmetric weights on tight
positive edges so that their sum at vertex $i$ is $v_i$. This proves
unique optimality. For another positive feasible list $u$,
```math
\sum_i (u_i-v_i)\ge
\sum_i v_i\log(u_i/v_i)
=\sum_{i\lt j}w_{ij}\log\frac{u_i u_j}{v_i v_j}\ \ge\ 0 .
```
The first inequality is strict unless $u=v$. In particular a clique
of $r\ge2$ equal entries can supply any common residual weight $W$
by putting $W/(r-1)$ on each edge.

We check the displayed deformations, including the extra choices.
Products that were nonintegral at zero retain their scores for
sufficiently small $c$ by continuity. Each main clique has products
$a_d$. The other integral products at zero are identified in the
following cases. When a demand is reduced we give its edge zero weight.

**Rows 2 and 5 containing both $Q_2$ and $Q_5$.**
There are two cliques with tight products $`a_2,a_5`$. If $\rho$ is
present it has product $a_2$ with each $Q_5$. All cross products
between the cliques, and those of $\rho$ with $Q_2$, are nonintegral
at zero. Distribute weight $\rho$ equally from that vertex to the
$Q_5$ clique and supply each remaining weight internally in its
clique. These residual weights are positive.

In the exceptional two-target case there is no $\rho$. A reduced
cross demand makes no difference. If an edge of a clique of size
$r$ is reduced, omit it. To give each vertex weight $W$, put
$W/(r-2)$ on every other edge incident to its two endpoints and
$W(r-4)/((r-2)(r-3))$ on the edges among the other vertices.
Both cliques have size at least six. Thus even losing one unit on a
main edge cannot lower the cost.

**Row 3 with $(x,y,y,z)$.** The tight products are
$xy=1$, $xz=a_2$, $yz=a_3$ and those within the main clique.
The three quantities $x,2y,z$ satisfy strict triangle inequalities
at zero, since $2y=z=\sqrt6$ and $x=\sqrt{2/3}$. This persists for
small $c$. Hence the triangle on the three types admits positive
edge weights with these vertex sums, for instance $(x+2y-z)/2$
on the first edge. Divide each weight incident to the middle type
equally between its two copies. Supply the main weights internally.

**Rows containing $h_d$.** Let $L$ be the sum of the lows, one of
$`1/h_d,2/h_d,a_2/h_d`$. Each high $h_d$ has tight product $a_{d-1}$
with each main entry and tight product $1$ or $a_2$ with each low.
The other products outside the main clique are nonintegral at zero.
Distribute each low's weight equally among the $s$ highs. Send the
remaining weight $h_d-L/s$ of each high equally to the $n$ main
entries, then supply the common residual
```math
Q_d-\frac{s h_d-L}{n}
```
inside the main clique. Both residuals are positive for small $c$.
Indeed at zero $s h_d^2$ exceeds the number of low units, one or
two, in every listed case including the extra choices. Also
$`nd>s(d-1)`$ by the main count bounds, even for row 6 with $s=7$
where $`6\cdot6>7\cdot5`$.

## 3. Comparing the ordinary ties

A combined low costs $`(a_2-2)/h_d>0`$ more than two separate lows.
For the other two ties increase $s$ by $d$ and remove $d-1$ main
entries. This preserves the ordinary score and all scores of each
construction persist under deformation. The cost change is
```math
d h_d-(d-1)Q_d
=\frac{d a_{d-1}-(d-1)a_d}{Q_d}
=-\frac{c}{(1-c)Q_d}\lt 0 .
```
This selects $s=4$ in row 3 and $s=7$ in the two-low row 5 tie.
Every surviving graph now either costs strictly more or has the
same unique minimizing list up to permutation. This proves the theorem.
