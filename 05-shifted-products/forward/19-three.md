# XIX C. One full unit at the third root

Use the normalized thresholds $a_m=m+(m-1)\delta$ for $m\ge1$,
where $\delta=c/(1-c)$. Put
```math
H=\sqrt3,\quad R=\sqrt{a_2},\quad Z=\sqrt{a_3},\quad
t=R/\sqrt2,\quad z=Z/H,\quad \eta=z-1,\quad \gamma=(1+1/z)/2.
```
Write $C(k)=\binom k2$ and
$2dH_d(P)=P^2-dP+j(d-j)$ for $j=P\bmod d$.

**Theorem.** Let $k\ge45$ and $`0<ck\le1.91`$. Prescribe positive
integer demands of sum $`B>C(k)`$ on a finite graph without isolated
vertices. Let $x$ minimize the ordinary mass $Y=\sum x_i$ for
these demands, and suppose there is a shifted realization of mass
$`M\le T<k+1`$. Put
```math
u_i=Hx_i=b_i+e_i,\qquad b_i=\lfloor u_i\rfloor,\qquad
P=\sum b_i,\qquad E=\sum e_i.
```
If $`E<1`$, then the candidates in [Part II](02-transition.md)
reach $B$ within $T$. Only the second-root base and the third-root
base, extra numerator with labels one, $A(4-j,1)$ and $X$ are needed.
Thus a strict improvement forces $E_3\ge1$. We require neither
$M\ge tY$ nor a lower cutoff on $Y-k$ beyond the automatic $`Y>k`$.

The proof uses the ordinary minimum only for this graph. Its actual
ordinary score $`B_x=\sum_{i<j}\lfloor u_i u_j/3\rfloor`$ can exceed
$B$. Write
```math
S=6B_x-P^2+3P=\sum_i b_i(3-b_i)+2\sum_{i\lt j}c_{ij},
\qquad c_{ij}=3\lfloor u_i u_j/3\rfloor-b_i b_j.
```
For $j=P\bmod3$ we have $`S=6(B_x-H_3(P))+j(3-j)`$.
Let $`\ell_1,\ell_2`$ count labels one and two, respectively, and put
$`\ell=\ell_1+\ell_2`$, $`W=2\ell_1+\ell_2`$. The basic bounds are
```math
\delta\lt .045,\quad \eta\lt .665/k\lt .0148,\quad
HM\ge zP+(1-\eta)E-\eta W. \tag{1}
```
Indeed $`k\eta\le k\delta/3\le45(1.91)/(3(45-1.91))<.665`$. For the price take nonnegative weights on ordinary tight
edges with incident sums $u_i$, obtained by convex minimization in
log coordinates. On an edge of demand $m$, AM–GM on the ratios of
shifted to ordinary coordinates contributes at least
$`2\lambda_{ij}\sqrt{a_m/m}`$ to $HM$. Relative to $z$, demand one
has shortfall $\eta$ and demand two at most $\eta/4$ by concavity.
Charge the former at an endpoint of label at most one and the latter
at one of label at most two. The total debit is at most
$`\eta(2\sum_{b_i\le1}u_i+\tfrac12\sum_{b_i=2}u_i)\le\eta(W+2E)`$.

## 1. Below half a unit

Assume $`E<1/2`$. The ordinary estimate of
[Part XVII B, §1](17-third.md) gives
```math
S\le3\ell-\ell^2-2\ell_1\ell_2,\qquad \ell\lt 2.2\sqrt k. \tag{2}
```
Its score proof uses only $`E<1/2`$. In detail, pairs of labels at
most three have no improvements. If $L,X$ are the errors on labels
at most three and at least four, then for a large $i$ the sum $q_i$
of positive $c_{ij}$ against small labels satisfies
```math
q_i\le u_i L/(1-2e_i)\le u_i(1/2-X+e_i).
```
Here $`b_j\le2c_{ij}`$ on contributing pairs. Large pairs contribute
at most $`\sum_{\rm large}u_i(X-e_i)`$ in positive increments.
The combined integer sum is at most $`\frac12\sum_{\rm large} b_i`$
since $`X<1/2`$. The large diagonals absorb twice this amount.
Counting the small pairs gives (2), using
$`\ell^2-3\ell<(9-3H)k`$ since $`P<H(k+1)`$ and $`B>C(k)`$.
The count also holds for any list of labels $1,2,3$ of numerator
$P$ scoring at least $B$ on the ordinary lattice.

At these three labels use $1/Z,a_2/Z,Z$. Their pair scores are
$`\lfloor b_i b_j/3\rfloor`$ by substitution, and $H$ times the
price is $zP-\eta\gamma W$ with the new weight. A list of $l$
ones completed with threes has six times score $P^2-3P+3l-l^2$.
Choose the largest $l\le\ell$ congruent to $P$ modulo three,
or $P\bmod3$ if there is none. Its score reaches $B$ by (2).
The only possible shortfall in $3l-l^2$ is two when $l=0$,
$\ell=1,2$, absorbed by integrality. Since $`P>Hk-1/2`$ there is
room, and
```math
W-2\gamma l\le4+(1-1/z)l\lt 4.22\lt 4.3(1-\eta).
```
Thus (1) suffices if $E\ge4.3\eta$.

For $`E<4.3\eta<.064`$ put $h=\max b_i$. The diagonal bound
$`\sum x_i^2\le Y^2-2B_x<3k`$ gives $`h<3\sqrt k`$, hence
```math
0\le u_i u_j-b_i b_j\le hE+E^2/4\lt 3(4.3)(.665)/\sqrt{45}+.064^2/4\lt 1.29 .
```
If $h\ge4$, the price bound in (1) gains $.24\eta h$.
At a largest label no tight demand one is possible by the last
display. At demand two the other label is at most one, leaving
$1.5\eta$ per unit of edge weight unused in the debit estimate.
At demand three the other label is at most two, leaving at least
$\eta/2$. Larger demands supply the gain directly since
$`(\sqrt{a_4/4}-z)/\eta=(z+1)/(8(\sqrt{a_4/4}+z))>.12`$.
If $`E>0`$, some tight edge has a positive integer discrepancy,
so $h\ge16$ by $`E<.064`$, and $`E>\eta`$ since $`3\sqrt k\,\eta+\eta^2/4<1`$.
Thus $`(1-\eta)E+.24\eta h>(1-.0148+.24\cdot16)\eta>4.22\eta`$.
This covers the preceding list.
If $E=0$ and $h\ge4$, split each label into threes and a possible
remainder. Cross scores between groups are unchanged and the new
weight is at least $W$. The gain suffices since $`(1-\gamma)W<.22`$.

It remains that $E=0$ with only labels one, two and three.
Write $a=\ell_1$, $b=\ell_2$, $N=(P-a-2b)/3$ and $D=B_x-B$.
Replacing $2,2$ by $3,1$ at identical price gains one point per
existing one. A final unpaired two can become two ones at unchanged
score and with weight increased by three. Thus odd $b$ is settled.
For $b=2g$ the replacements gain $ga+C(g)$, leaving $a+g$ ones.
If $D+ga+C(g)\ge a+g$, change a three into three ones, losing
$a+g$ points and gaining six in weight. Both weight increases
suffice by $`(1-\gamma)W<.22`$.

Otherwise either $g=0$ and $`D<a`$, or $g=1,2$ and $D=0$
(with $a=0$ for $g=2$). In all cases, writing $r=a+2b$,
```math
N-D-3\gt r/3.
```
For $g=0$ use $P\ge Hk$ and $`Hk-11\sqrt k>6`$ at $k\ge48$. For $45\le k\le47$, $\ell\le14$ since $`(9-3H)47<180`$, and $`45H-70>6`$.
For $g=1,2$ use $r\le2.2\sqrt k+4$. To certify the price of the
original shifted labels, split each low entry's weight equally among
the main vertices with full demand to it. Each has at least $N-D$
such neighbors. The total weight so assigned in units of $Z$ is
$`(a+b a_2)/a_3\le r/3`$, leaving positive residual weights at the
main vertices. In their demand-three graph at most $D$ pairs are
missing. For a nonempty independent set $I$ of size $i$,
```math
|N(I)|-i\ge N-2i-D+C(i)\ge N-D-3\gt r/3 .
```
Indeed at least $C(i)$ missing pairs are inside $I$.
The residual weights therefore satisfy weighted Hall on independent
sets, hence on every set $A$ by applying it to $A\setminus N(A)$.
Use a flow on the bipartite double cover and symmetrize to supply
these residual weights. All weighted edges are tight at the proposed
shifted labels. AM–GM on ratios gives their price at most $M$.

Finally reduce any twos as above, obtaining $l$ ones and main
entries. For $p=\lfloor3T/Z\rfloor$ the ordinary base suffices if
$P\le p$. Otherwise $`P-3T/Z\le2\delta l/a_3<1`$ by (2), so $P=p+1$.
The least affordable count in this residue scores at least as much.

## 2. A local ordinary certificate

The following bounds concern arbitrary positive $u_i$ with $`E<1`$.
Merge any pair with product below three, replacing it by its sum,
until all products are at least three. This preserves $P,E$ and
cannot decrease $S$. A **neutral three** is a label three with all
incident $c_{ij}=0$. Deleting it preserves $S$.

* Always $S\le14$.
* If $`E<.725`$ and $S\ge6$, after merging and deleting neutral threes
  the labels are $`1,2^{[n]}`$ with $1\le n\le4$. The resulting score
  at the merged numerator including the threes is $H_3(P)+1$.
* If $`E<.9705`$ and $S\ge12$, the reduced labels are $1,2,2,4$,
  their six scores in lexicographic order are $1,1,2,1,3,3$,
  and $S=12$ with $3\mid P$.

Here are the details of the finite proof. It adapts the ordinary
root-three calculation by retaining **every** label other than neutral
threes after merging. For labels at most five let $C_0$ be their
label sum excluding threes. At error cap $`E<A`$ test
$F=S+2r C_0(A-E)\ge h$. The standalone integer check
[root_three.py](root_three.py) gives the following counts. The last column
counts boxes set aside solely on the allowed labels in the two bullets.

| $A,r,h$ | Prefixes | Initial boxes | Examined | Set aside |
|---|---:|---:|---:|---:|
| $1,1,16$ | 12160 | 8056 | 60864 | 0 |
| $.725,0,6$ | 2796 | 947 | 1317 | 68 |
| $.9705,0,12$ | 12160 | 5083 | 11675 | 53 |
| $1,0,15$ | 12160 | 2386 | 7946 | 0 |

To justify the cutoff at five, take the part $L$ of the merged list
with labels at most five and let $E_L$ be its error. For the rest,
```math
S\le S_L+2C_0(E-E_L)
+\sum_{b_i\ge6}\left[b_i(3-b_i)
          +2u_i\frac{E-e_i}{1-e_i}\right]. \tag{3}
```
Indeed $`c_{ij}\le u_i e_j+b_j e_i`$, and against a three use
$`c_{ij}=3\lfloor e_i+u_i e_j/3\rfloor\le u_i e_j/(1-e_i)`$.
On pairs outside $L$ the overcount of $`e_i e_j`$ is harmless.
The first two terms are below 16 by the first row on $L$.
Each bracket is below $`b_i(5-b_i)+2e_i\le-6+2e_i<-4`$.
Thus $S\ge12$ excludes every such label. For $`E<.725`$ each bracket
is at most $`b_i(4.45-b_i)\le-9.3`$, by expanding its difference from
$`b_i(3+2E-b_i)`$ as
$`2e_i(1-(b_i+1)(1-E)/(1-e_i))`$. The first two terms are then
below $16-.55C_0$. If $C_0\le1$ they are at most four by direct
multiplication on $L$. Thus $S\ge6$ also excludes these large
labels in this range.

For completeness the enumeration covers real coordinates as follows.

1. Removing neutral threes cannot decrease $F$. At most one label
   is at most one. At most two threes remain. Each must lie on
   an improving pair ($`c_{ij}>0`$) costing over half a unit of error,
   since $`5/2+1/16<3`$. Such pairs intersect, and no vertex of
   coordinate $b+e$ can improve against two threes since
   $`e+6(1-e)/(b+e)>1`$ for $b\le5$.
2. Enumerate the prefix of nonzero deciles $`p_i=\lfloor10e_i\rfloor`$
   in decreasing order of $`(p_i,b_i)`$ with sum below $10A$. In the
   tail of zero deciles, a label zero is impossible except in a
   singleton which fails the test. Tail pairs have $c_{ij}=0$ if a
   three occurs and $c_{ij}\le-1$ otherwise, by multiplication.
   Use units $D=1280000$. From open upper endpoints and the lower
   error bound of the prefix, compute $q_b$ bounding $D$ times the
   tail label's diagonal, twice its prefix increments and its term
   in $2rC_0(A-E)$. Let $v$ similarly bound the prefix plus all
   remaining possible threes, adding only positive allowances.
   A tail of $s$ non-threes satisfies
   $DF\le v+\sum q_b-s(s-1)D\le v+s(Q-(s-1)D)$, with $Q$ the
   maximum of zero and eligible $q_b$. Stop once this quadratic
   falls below $hD$ and is nonincreasing. Test each possible label
   with all other allowances set to $Q$, then enumerate multisets.
3. In a box with $`l\le Du_i<u`$, $`v\le Du_j<w`$, let $L$ be the
   smaller of $u+w$ and $l+v$ plus the remaining scaled error
   allowance beyond all lower endpoints. The actual sum is strictly
   below $L$. On the closure with sum $L$ choose $x/2$ closest to
   $L/2$ in $`[l,u]\cap[L-w,L-v]`$. The pair score is at most
   $\lfloor(x(2L-x)-1)/(12D^2)\rfloor$ by strictness. Prune on
   zero scores, insufficient $F$, or a necessarily neutral three.
   Otherwise bisect a widest endpoint interval on an unresolved
   edge. Any unexplained box or exhausted precision raises an error.

In the first allowed family every $1,2$ pair scores one by merging
and each $2,2$ scores one since $`2\sqrt6-4>.725`$. Thus
$S=2+5n-n^2$, giving the stated bonus. In the second family the
two twos cannot score two. This would leave the one below $1.072$
and the smaller two below $2.5$, contradicting their product bound.
The other scores are bounded above by the entries in the displayed
six-tuple, by $`E<1`$. Taking all upper bounds gives $S=12$ and so
all are attained. This proves the three claims.

## 3. Reaching the first bonus

From now on $`1/2\le E<1`$. We first control the weight in (1). Write
$`m=\#\{i:3\nmid b_i\}`$, $h=\max b_i$ and let $N$ count positive
multiples of three having positive error. On a tight edge from
such a vertex $i$, $`D_{ij}=u_i u_j-b_i b_j\ge3`$.
Multiply $`3\le u_i e_j+b_j e_i`$ by $`\lambda_{ij}/(u_i u_j)`$
and sum on these oriented incidences. The left side is at least
$3N/(h+1)$ and the right side at most $2E$ by the incident sums.
Remove exact threes, which are neutral. On two nonmultiples
$`c_{ij}\le3D_{ij}-1`$, since $c_{ij}$ is either negative or
at least one. On all pairs $`c_{ij}\le D_{ij}`$. Expanding,
```math
\begin{aligned}
S&\le3E^2-m(m-1)
+\sum_{3\nmid b_i} b_i(9-b_i)+\sum_{3\mid b_i} b_i(5-b_i)\\
&\lt 3+4(h+1)-(h-5)_+^2+21m-m^2-6W\\
&\le31+21m-m^2-6W .
\end{aligned}
```
Indeed $b(9-b)\le20$, with savings 12 and 6 on one and two.
Only nonintegral threes give positive multiple terms, bounded
by $6N$. If $`h>5`$ the stated further saving holds at this label.
As $`Hk-1<P<H(k+1)-1/2`$ and $`B>C(k)`$ we get
```math
-(9-4H)k+5/4+4H\lt S\lt 141.25-6W.
```
If $W\ge.73k$ then $`m\ge W/2>10.5`$, so
```math
S\lt 31+4.5W-W^2/4\le31+4.5(.73k)-(.73k)^2/4\lt -2.072k+8.17 ,
```
a contradiction. Thus $`(1-\eta)E-\eta W>(1-.0148)/2-.665(.73)>0`$
and (1) gives $p=\lfloor3T/Z\rfloor\ge P$. We need only $p=P$
and $`B>H_3(P)`$ since Section 2 gives $`B_x\le H_3(P)+2`$.
Now $S\ge6$ and consequently $W\le22$.

**A sharper count for $`E<.8`$.** In the same count, a nonmultiple
of three contributes at most $b(7.8-b)$ at label $b$, which is
at most $16.4$ with savings $9.6$ on a one and $4.8$ on a two.
A multiple contributes at most $b(4.6-b)$ after exact threes
are removed. Only nonintegral threes have positive terms, at
most $4.8$ each. Their count is at most $2E(h+1)/3$ by the
ordinary tight weights as above. For $`h>5`$ the largest
label saves a further $(h-5)^2$ in either class. Consequently
```math
\begin{aligned}
S&\lt 1.92+2.56(h+1)-(h-5)_+^2+17.4m-m^2-4.8W\\
 &\lt 19+17.4m-m^2-4.8W .
\end{aligned}
```
If $W\ge19$, then $m\ge10$ and this gives
$`S<19+174-100-4.8(19)<6`$. Hence $W\le18$.

Set $s=a_2/Z$. A tail of $n$ copies of $s$ and one $1/s$,
completed with $(P-2n-1)/3$ main entries $Z$, scores $H_3(P)+1$
for $1\le n\le4$ in the matching residue. This follows directly
from its pair scores. For $n=4-j$, $j=P\bmod3$, its price times
$H$ is
```math
zP+\tfrac12-\eta\left(\gamma n+
      \frac{9z(z+1)}{4(2+\delta)}-\tfrac12\right)
\lt  zP+\tfrac12-3.68\eta,
```
using $`2\gamma>1.98`$ and $`\delta<.045`$. For $`.725\le E<.8`$ and $`.8\le E<1`$ respectively, (1) pays this price by
```math
.0148(18+.725-3.68)\lt .225,\qquad
.0148(22+.8-3.68)\lt .3 .
```

If $`E<.725`$, Section 2 forces $`B=B_x=H_3(P)+1`$. Hence every ordinary
pair score equals its prescribed demand (zero if absent), and all
merges preserved score. The merged list consists of the first
family and neutral threes. At a first reverse split the two pieces
must retain the total score against each other vertex, by floor
subadditivity. Both need a positive edge since the original graph
has no isolates and a merged block contains no original positive
pair. A zero label is impossible by $`.725(3+.725)<3`$. A two
cannot split into ones since both lose against the original one.
Splitting a three into one and two requires the new one to score
against every old two to preserve its two points, as no pair of
twos scores two. But two ones scoring against the same two of
error $v$ require total error at least
$v+2(1-v)/(2+v)\ge2\sqrt6-4$. Thus no split is possible.

The shifted list just described at the actual $n$ attains the
minimum price for this graph. Split the weight $1/s$ uniformly
over the $n$ copies of $s$, each retaining $`s-1/(ns)>0`$.
Split these remainders equally among the main entries, which have
equal positive remaining weights since there are at least 23 of
them. Distribute these on their clique. Every weighted edge is
tight, so AM–GM certifies the price. For $n=1$ use $n=4$ instead
at the same numerator, saving $2Z-3s=\delta/Z$. This completes
the first bonus.

## 4. The second bonus

It remains that $`B=B_x=H_3(P)+2`$. Again the original ordinary
pair scores are the exact demands.

**If $`E<.9705`$**, Section 2 gives $3\mid P$ and $S=12$ preserved by all
merges. Denote the four core coordinates by $a,b,b',d$ and the
error on all other threes by $V$. Their prescribed scores imply
```math
a+12/a\lt 9.9705,\qquad
a+V+2\sqrt{18}\le a+V+d+18/d\lt 9.9705 .
```
Consequently
```math
1.4\lt a,\qquad a+V\lt 1.486,\qquad
2.018\lt b,b'\lt 2.43,\qquad 4.037\lt d\lt 4.45.
```
Use $b,b'\ge3/a$, $d\ge6/a$ and subtract these bounds from the
sum cap. In a first reverse split each piece exceeds $.6$ to have
a positive edge. Splitting $a$ or $b,b'$ requires one piece at
least $3/2.43$ or $3/1.486$ respectively, leaving too little.
Splitting $d$ requires a piece at least $6/a$, or both pieces
at least $3/a$ with one at least $6/2.43$ to score three against
$b$. Neither fits. In a split of $3+e$, a zero label is too
small, and a one and a two lose the point against $a$ since
$`a(2+e)\le2(a+V)<3`$. Thus the graph is precisely the $X$ graph.

With $A=R/Z$, $D=Z/R$, $F=RZ$ the shifted core is $A,D,D,F$,
completed with $(P-9)/3$ entries $Z$. Substitution with $`\delta<.045`$
gives the required scores. In particular $`.80<A<.83,\ 1.20<D<1.25,\ 2.44<F<2.52`$. The products $`R,a_3/R,R a_3`$ against a main entry score $1,2,4$ and $D^2$ scores one. On the core put weights
```math
\lambda_{12}=\lambda_{13}=(A+2D-F)/4,\qquad
\lambda_{14}=(A-2D+F)/2,\qquad
\lambda_{24}=\lambda_{34}=(2D-A+F)/4 .
```
These are positive and have the required incident sums. Give the
main clique constant edge weights of incident sum $Z$. All used
edges are tight, so AM–GM again gives price at most $M$.

**If $E\ge.9705$**, $6B_x\le P^2-3P+14$ and $`B>C(k)`$ permit the following split.
For $P\le97$, $`6(C(k)+1)\le6B\le97^2-3\cdot97+14=9132<6(C(56)+1)`$.
Hence $45\le k\le55$. Use $B\le F_0(P)=\lfloor(P^2-3P+14)/6\rfloor$
and $P\le L=\lfloor H(k+1)-.9705\rfloor$. Direct squaring gives

| $k$ | 45 | 46 | 47 | 48 | 49 | 50 | 51 | 52 | 53 | 54 | 55 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $L$ | 78 | 80 | 82 | 83 | 85 | 87 | 89 | 90 | 92 | 94 | 96 |
| $F_0(L)-C(k)$ | −13 | −6 | 1 | −19 | −12 | −5 | 3 | −19 | −11 | −3 | 5 |

Since $`F_0(L)-F_0(L-1)\ge25`$, only $P=L=82,89,96$ remain.
By $`(z-t)/\eta=(z+1)/(4(z+t))>.24`$, $W\le22$ and (1),
```math
HM/t\ge P+E-\frac{\eta}{t}\big(W+2E-.24(P+E)\big)
\gt  P+.9705-.0148(24-.24\cdot78)\gt P+.89 .
```
Thus the second-root base at $q=\lfloor\sqrt{2/3}(P+.89)\rfloor$
fits. The three comparisons are

| $P$ | $q$ | $H_2(q)$ | $F_0(P)$ |
|---:|---:|---:|---:|
| 82 | 67 | 1089 | 1082 |
| 89 | 73 | 1296 | 1278 |
| 96 | 79 | 1521 | 1490 |

Each covers its target.

For $P\ge98$ we have $`(z-t)/\eta=(z+1)/(4(z+t))>.245`$
and $`.245\cdot98>24>W+2E`$. Thus (1) gives
```math
HM\ge z(P+E)-\eta(W+2E)\gt t(P+E).
```
Thus the second-root base at
$q=\lfloor\sqrt{2/3}(P+.9705)\rfloor$ is affordable. Write
$v=\sqrt{2/3}(P+.9705)$. For $P\ge175$,
```math
4H_2(q)-4B_x
\gt  (v-1)(v-3)-\tfrac23(P^2-3P+14)
\gt  .028P-8.9\ge-4 ,
```
where the middle bound uses $`\sqrt6<2.4495`$ and $`\sqrt{2/3}<.817`$.
Integrality proves the comparison. For $98\le P\le174$ the last
loop of [root_three.py](root_three.py) verifies all 77 inequalities
$\lfloor(q-1)^2/4\rfloor\ge\lfloor(P^2-3P+14)/6\rfloor$ by
integer square roots. This concludes the proof.
