# Transferring the ordinary row at square root two

Write $C(k)=k(k-1)/2$, $a_j=(j-c)/(1-c)$, $q=\sqrt{a_2}$,
$z=\sqrt{a_5}$, $a=\sqrt2$ and $t=q/a$. All masses are normalized.
Fix a target $`C(k)<M\le C(k+1)`$. Take **any** minimum-mass list
for score at least $M$ and denote its mass by $T$ and actual score
by $B$. Prescribe all its positive pair scores as demands. Write
$x$ for the minimum-mass realization of those demands at zero shift,
$Y=\sum x_i$, and put
```math
u_i=a x_i=b_i+e_i,\quad b_i=\lfloor u_i\rfloor,\quad
p=\sum b_i,\qquad E=\sum e_i.
```

**Theorem.** Suppose $k\ge35$, $`0<ck\le1.91`$ and $`E<1`$. Up to
permutation and zeros the original shifted list has one of the
following forms.

* It uses only $q$ and $1/q$.
* It consists of copies of $q$ and one of the four tails
  $`\displaystyle A_s=(z^{[s]},(a_2/z)^{[\mathbf1_{s\le4}]}),\qquad 3\le s\le6 .`$

These are [catalogue entries](../sharp/one-table.md). No exact
copy of $a$ is assumed in the ordinary realization. The conclusion
includes $T=k+1$ and $`B>M`$.

## 1. Using an ordinary increment

Set $H(p)=\lfloor(p-1)^2/4\rfloor$ and $\Delta=B-H(p)$.
The actual ordinary score can exceed $B$. We use the
[ordinary row-two theorem](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md)
with its merging and even-label deletion operations. Each preserves
the parity of the label sum and cannot lower the increment. Merge
before deleting, since deletion creates no new pair. Always
measure the required increment from the original demand sum.

By [sampling](../finite-method.md) and monotonicity of thresholds,
$`k<Y\le T\le k+1`$. The tight-edge weights $\lambda$ of the ordinary
graph sum at each vertex to its coordinate. Let $W$ be twice the
total weight on demand-one edges. The AM–GM comparison on the
ratios of shifted to ordinary entries, as in the
[graph transfer lemma](../../forward/13-transfer.md), gives
```math
T\ge tY-(t-1)W . \tag{1}
```
In fact every demand $m\ge2$ has $\sqrt{a_m/m}\ge t$.
There are at most two ordinary ones since $`3(a-1)>1`$.
The total mass $S$ below one satisfies
$S^2\le Y^2-2B\le3k-1$. Thus $`W\le2+2S<Y`$ and $`Y<k+1`$.

If $\Delta\le0$ the ordinary baseline at $p$ gives a shifted
offer of cost at most $pq/2$ by taking $\lfloor p/2\rfloor$
copies of $q$ and $p\bmod 2$ reciprocals. Hence
```math
E\le a(1-1/t)W
\le\frac{1.91a}{4(k-1.91)}(2+2\sqrt{3k-1})\lt 1/2 .
```
The last bound decreases from row 35. Let $L$ count odd labels.
For $`1/4\le E<1/2`$ the strict price comparison in
[Part XIV, §2](../../forward/14-front.md) gives a cheaper reciprocal
list reaching $B$. It uses $`t-1<1/28`$, $`(t-1)Y<.95`$ and $L\le aY$.

For $`E<1/4`$ we detail the replacement step of
[Part XIII B, §1](../../forward/13-transfer.md) at this cutoff.
Set $N=(p-L)/2$ and $`P_h=\sum_{b_i\ge3} b_i`$. By
[Part XIV, §1](../../forward/14-front.md) the ordinary score is at most
```math
H(p)-H(L)-\sum_i H(b_i)+P_h E\le H(p)-H(L)=N(N+L-1),
```
since $H(b)\ge b/4$ for $b\ge3$. Thus $N$ copies of $q$ and
$L$ reciprocals qualify. Call entries $`x_j<1`$ lows. Since
$`E<1/4`$ excludes $x_j=1$, the basic bound is $T\ge tY-2(t-1)S$.
If some $b_i\ge3$, the incident weight at $i$ away from zero
labels is at least $`(3-E)/a>1.9`$. Tight edges from $i$ to
vertices with $`x_j>1`$ have demand at least three, hence multiplier at least
$\sqrt{a_3/3}\ge t+(t-1)/4$. Those to lows of label one have
demand at least two, hence multiplier at least $t$ instead of
the unit lower bound. This improves the basic bound by at
least $.95(t-1)$. Using $aS\le L+E$ gives
```math
T-Nq-L/q\ge(2-t)E/a+(t-1)(.95-(t-1)L/(at))\gt 0 .
```

Otherwise each $`u_i<2.25`$. A zero label cannot score, and a
positive fractional part cannot be on a tight edge, since
$`1.25^2<2`$, $`1.25\cdot2.25<4`$ and $`2.25^2<6`$. Thus $E=0$.
If $N(N+L-1)-B\ge L$, the choice $(N-1,L+2)$ qualifies and
saves $q-2/q=a(t-1)(1+1/t)$. The preceding price bound without
the $.95$ term still gives a strict improvement. Otherwise
$`L<N`$ since $`S^2<3Y`$ and $`Y>35`$ imply $`S<Y/3`$, and $N\ge6$.
The matching argument of Part XIII B now proves that the
reciprocal list is the unique shifted minimum for these demands.

## 2. The two first-point cutoffs

Now $\Delta\ge1$. The ordinary theorem gives $\Delta\le3$ for
even $p$ and $\Delta\le2$ for odd $p$. At $\Delta\ge2$ its full
$`E<1`$ check leaves only six labels 3 for even $p$ or $`(1,3^{[4]})`$
for odd $p$. We first prove
```math
W\lt 3a . \tag{2}
```

Let $m$ be the number of odd labels. If an entry $u_i=1$ is present,
deleting it increases the ordinary increment by
$\lfloor(m-1)/2\rfloor$, since the score lost is $(p-m)/2$.
For $3\le m\le5$ the new increment is at least two, with at most
four odd labels left. This is impossible since either surviving
pattern for increment two needs at least five odd labels and the
reductions cannot increase their count. For $m=6$ the new increment
is at least three at odd parity, and for $m\ge7$ it is at least four.
Thus an exact $u_i=1$ implies $m\le2$.

On a demand-one edge carrying weight the scaled product is two.
Edges involving a label zero use at most $2E/a$ of $W$. With two
positive labels the pair must be exactly $(1,2)$ in scaled values,
or have both labels 1. When there is an exact $u_i=1$, the latter
possibility is excluded by $m\le2$, and the exact reciprocals use
at most $4/a$ of $W$. Otherwise there can be at most one pair of
labels 1 of product two. Two disjoint pairs would cost at least
$`2(2\sqrt2-2)>1`$ in errors. Two sharing an endpoint $u$ would
cost $u+4/u-3\ge1$. A single pair uses at most two units of $W$.
This proves (2).

For $\Delta=1$ we claim
```math
E\lt .827\quad(p\text{ even}),\qquad E\lt .895\quad(p\text{ odd}). \tag{3}
```
Use $A_3$ or $A_5$ respectively, with enough copies of $q$ to
complete the label sum $p$. Here $`p>a k-1>48`$. The labels against
$q$ are 3 on $z$ and 1 on the optional low. The high pairs score
5 and the low-high edges score 2. These follow by substitution for
$`0<c\le1.91/35`$. Hence both offers give $H(p)+1$. With $g=z/q$,
(1) and (2) imply
```math
E\le
\begin{cases}
6g+2/g-10,&p\text{ even},\\
10g-15,&p\text{ odd}
\end{cases}
\quad +6(1-1/t). \tag{4}
```
Both bounds increase with $c$.

We have $H(p)\ge C(k)$, whence $p\ge1+\sqrt{2k(k-1)}$.
If the respective bound (3) fails, then
```math
Y-k\ge\sqrt{k(k-1)}-k+(1+E)/a\gt .788,\ .836
```
respectively, by substitution at $k=35$. Since $t-1\ge c/4$,
(1) gives $`c\le4(k+1-Y)/(Y-3a)<.0269,\ .0208`$ respectively.
At those endpoints (4) gives less than $`.8264,\ .8928`$,
proving (3).

Rerun the Python block in the linked ordinary proof with just
the following replacements. In the last line retain the original
indentation.

| Original | Replacement |
|---|---|
| `D=256` | `D=1024` |
| `for k in (1,2):` | `for k in (1,):` |
| `(812 if sum(b)%2 else 752)` | `(895 if sum(b)%2 else 827)` |

The bounds on multiplicities, open intervals and edge floors use
only $`E<1`$. The 2,090 multiplicity vectors and 70,541 nodes leave
```math
(3^{[5]}),\qquad (1,3^{[3]}),\qquad (1,1,3).
```
In the first two patterns all pairs of threes must score five
and every low-high pair two, as in the ordinary proof. The third
requires all three scores $1,2,2$ by the same edge caps.

## 3. Recovering the demands before reduction

For either required increment the reduced pattern is $`(3^{[s]})`$
for $s=5,6$, $`(1,3^{[s]})`$ for $s=3,4$, or $(1,1,3)$.
In the first four cases put $v=\sqrt{10}$. Each required pair of
threes scores five, apart from at most one missing unit when
$s=6$ and $\Delta=2$. The total allowed loss in all reductions
and in passing from the ordinary score to $B$ is zero, except
for this same allowance of one in the six-high case.

The reduced error in the first four cases is at least
```math
s(v-3)+\mathbf1_{s\le4}(4/v-1).
```
This follows by AM–GM on the high pairs and the low's demands
against them. The total error discarded by deletions is therefore
below $.086$ by (3) or $`E<1`$. Every retained fractional part is
below $.351$. Indeed, removing one high leaves the same lower
bound with $s-1$ highs and the same low if present. Five highs
with one deficient edge still contain a disjoint triangle and
edge of full scores. For the low alone subtract $s(v-3)$ from
the error cap.

In $(1,1,3)$ the pair of ones has sum at least $2\sqrt2$, so
deletions cost less than $.067$ and the three has error below
$.067$. Each of the ones is below $1.76$, since
$`1.76+2/1.76>2.895`$.

**Restoring deleted entries.** Inductively all restored labels
are 2. A deleted zero label could not pair with a retained entry
after merging, since its value is below $.086$. Restoring
$2h+u$, $h\ge1$, changes the increment by
```math
\sum_i\lfloor h e_i+u u_i/2\rfloor-h(h-1)
```
where $`u_i=b_i+e_i`$ now denotes a present entry. In all cases
$u_i\le3.351$ and $`u<.086`$, so the sum of floors is at most
$`h(E-u)/(1-3.351u/2)<1.17h`$. This uses
$\lfloor x+y\rfloor\le x/(1-y)$ for $x\ge0$, $`0\le y<1`$.
It rules out $h\ge3$ even with a possible loss of one.
For $h=1,2$ all floors vanish in the four standard patterns.
In $(1,1,3)$ they vanish for $h=1$. For $h=2$ the sum is below
two since $`(.895-u)/(1-3.351u/2)<1`$ for $`u<.067`$.
Thus only $h=1$ returns, scoring the other entry's label on
each pair.

**Undoing merges.** Within any merged group every original edge
scores zero. Between two groups the sum of original scores is at
most the floor of their scaled product divided by two. Every
original vertex has a positive demand. In the four standard
patterns a zero label is impossible, since its value would be at
most $.351$ while every partner is at most $3.351$. In $(1,1,3)$
a zero label within a group of label 1 cannot score against the
other such group, since $`.76\cdot1.76<2`$. The required point
therefore uses the two positive labels. They alone already
consume at least $2\sqrt2-2$ of error, leaving every zero label
below $.067$, again impossible.

Splitting a three into positive labels would require a merger
of parts 1 and 2 whose product is at least two. Splitting a two
into two ones loses a point against every three, since each
child is at most $1.086$ and $`1.086\cdot3.351<4`$. Even the
six-high allowance cannot cover this. Thus no merge occurred.

## 4. Shifted costs and the one extra pattern

In the standard cases the group of twos costs at least its count
times $q$ and the group of threes at least its count times $z$.
These bounds force equality of all entries in the respective
groups at equality of sums. Indeed each full clique gives the
bound by pairwise AM–GM. A clique of size at least five with
one deficient edge can be partitioned into a full edge and a
full clique of at least three, both giving the same bound.
The group of twos has at least 15 members. If there is a low
and the $s$ highs have mass $Z$, they and the low cost at least
$Z+s a_2/Z$, strictly increasing for $Z\ge sz$. The resulting
bound is attained by $A_s$ with the stated padding, including
full scores in the six-high case. This proves necessity and
uniqueness for those demands.

For $(1,1,3)$ put $p=2n+1$. We have $B=n^2+1$.
The $n-2$ twos cost at least $(n-2)q$ and all must score three
against the single three. The two ones cost at least two by
their own edge. The same increasing-sum argument gives
```math
T\ge (n-2)q+2+a_3/q=nq+2-1/q=:P(c).
```
For $c\le.0064$ this exceeds the $A_5$ price. The difference
$7q+2-1/q-5\sqrt{4q^2-3}$ decreases in $q$ and exceeds $.0003$
at $.0064$.

Hence $`q>1.41648`$. Since $n\ge\sqrt{C(k)}$ and
$`\sqrt{k(k-1)}>k-.504`$ for $k\ge35$, the inequality
$P(c)\le k+1$ forces $`k<140`$. For $`35\le k<140`$, substituting
$n=\lceil\sqrt{C(k)}\rceil$ in
$1.41648n+2-1/1.41648\le k+1$ leaves only
```math
(k,n)=(40,28),(50,35),(57,40),(74,52),(91,64).
```
There cannot be a larger $n$ in the same row since $`2n+1>k`$.
In row 50 the target $B=C(50)+1$ costs at most $`48+2q<P(c)`$.

For the other four rows use the following integer lists. A label
$b$ denotes $`a_b/\sqrt{a_d}`$. With label sum $m$ and length $l$
the price is $L=(m-lc)/\sqrt{(d-c)(1-c)}$. Each pair of labels
$b,b'$ scores at least $\lfloor bb'/d\rfloor$ by the
[integer rule](../sharp/one-table.md).

| $k$ | $d$ | Labels | Score at least | $`c_*`$ | $`L(c_*)-k<`$ | $`P(c_*)-k>`$ |
|---:|---:|---|---:|---:|---:|---:|
| 40 | 6 | $`6^{[15]},3^{[2]},2^{[2]}`$ | 785 | .01075 | .9990 | 1.0002 |
| 57 | 3 | $`3^{[30]},1^{[10]}`$ | 1605 | .010 | .891 | 1.005 |
| 74 | 3 | $`3^{[41]},1^{[6]}`$ | 2706 | .009 | .683 | 1.0003 |
| 91 | 5 | $`5^{[40]},1^{[5]}`$ | 4100 | .0086 | .981 | 1.0001 |

The last two columns follow by squaring. As $P$ increases we need
only $`c<c_*`$. On $`[0,c_*]`$ each row gives, by substitution,
```math
L'\ge \frac{m}{\sqrt d}
\left(\frac{1+1/d}{2}-\frac{l}{m-.011l}\right)
\gt \frac{n+1/2}{2\sqrt2(1-.011)^2}\ge P'.
```
Thus $`L<P`$ throughout. This excludes the extra pattern and
completes the proof.
