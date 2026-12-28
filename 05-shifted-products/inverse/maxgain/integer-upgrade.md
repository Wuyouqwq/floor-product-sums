# Integer concentration with explicit mass thresholds

Use normalized coordinates and write
```math
C(k)=k(k-1)/2,\qquad f(v)=\lfloor(1-c)v+c\rfloor,\qquad
\delta=c/(1-c),\qquad a_i=i+(i-1)\delta,\qquad Q_i=\sqrt{a_i}.
```
Consider **any** minimum-sum list for the target $C(k)+j$,
$1\le j\le k$. Write $Q=Q_4$, $T=k+u$ for its sum and $B$ for
its score. As usual ignore zeros and order.

**Theorem.** Suppose $k\ge600$ and $`0<ck\le4`$.

1. At least $k/2$ exact ones force the stable list.
2. More than $k/3$ exact copies of $Q$ force the row 4 list, with
   $j\le2$ and $`ck<2`$.
3. Each of the following mass tests forces one of these two outcomes.

| Intervals | Maximum mass outside | Range |
|---|---:|---:|
| $`[1,4/3]`$ and $`[Q,Q_5)`$ | $0.040k$ | $k\ge600$ |
| $`[1,4/3]`$ and $`[Q,Q_5)`$ | $0.041k$ | $k\ge1000$ |
| $`[1,1+\delta]`$ and $`[Q,2+2\delta]`$ | $0.060k$ | $k\ge1000$ |

For the stable list use the [stable jumps](../stable-formula.md),
including both choices at the crossing. At $j=1$ take the tail
$`(Q_5,Q_5,a_3/Q_5)`$, padded with $k-5$ ones. At $j=2$ choose
the cheaper padded list from $`Q_5^{[4]}`$ with $k-8$ ones and
$`(Q_2,Q_2,a_3/Q_2)`$ with $k-4$ ones. At $j\ge3$ take $k+1$ ones.

For row 4 set $h=a_3/Q$, $a=j+1$ for odd $k$ and $a=j+3$
for even $k$. The list is
```math
(Q^{[n']},h^{[a]},(1/h)^{[j]}),\qquad n'=(2k+1-3a-j)/4 .
```
These are necessary forms for each individual minimizer. A listed
choice is optimal when its price equals $T$. Neither maximal score at
$T$ nor equality of the score to the target is assumed. In particular
the tests apply at $u=1$ and at ties.

We use [sampling and tight edges](../finite-method.md). Thus
$`0<u\le1`$, a list of mass at most $x\ge1$ scores at most $C(x)$,
and the mass of a set without an internal tight edge is at most
the mass of all its possible tight neighbors. Throughout,
$\delta\le4/(k-4)$, $`Q<2.006`$ and $`Q_5<2.25`$.

## 1. The exact ones

Let $n\ge k/2$ count the ones and put $`A=\sum_i f(y_i)`$.
If $A\le k-1$, sampling off the ones gives
```math
B\le C(n)+n(k-1-n)+C(k+1-n)=C(k)+k-2n,
```
which is impossible. At $A=k+1$ all entries equal one.
At $A=k$ the error $T-A$ is at most one. The
[closed endpoint bound](all-integer.md#1-left-limits-and-the-endpoint-of-the-tail-bound)
forces $j\le2$. Both stable jumps are strictly below $k+1$ here,
so $`u<1`$. The equality cases of the [first](../plusone/first-jump.md)
and [second](two-point-bound.md) jumps give exactly the stated lists.

## 2. The ordinary comparison at main entry two

For a list $`z_i=b_i+e_i`$, $`b_i=\lfloor z_i\rfloor`$, put
```math
\sum_i b_i=2p+1,\qquad F=\sum_i e_i,\qquad
\Delta=\sum_{i\lt l}\lfloor z_i z_l/4\rfloor-C(p).
```
We use the reductions of the [ordinary main-entry theorem](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md).
Merge pairs of product below four and delete eligible even integer
parts while $\Delta$ does not decrease. These operations preserve odd
parity and never increase $F$ when $`F<1`$.

**Coarse bound.** For $`F<1`$ we have $\Delta\le10$.
Assume $`\Delta>0`$ and reduce. Use the notation $n_b$ for the
multiplicities and $m=\max b_i$. The ordinary proof through its (2)
gives strict bounds at $R=1$ by using any intermediate $`F<R<1`$.
We have $n_1\le1$,
$`n_2<(\max(m,4)+1)/2`$ and $`n_4<(\max(m,8)+1)/4`$.
For classes $b=3,5$ the product remainder modulo four is at least
$1-v/3$ where $`v=b(e_i+e_l)+e_i e_l`$. Using both classes in
the ordinary proof's (3), just as for class five in its (4), gives
```math
\begin{aligned}
8\Delta+3\lt {}&4/3+\sum_b b(6-b)n_b\\
 &-n_3(n_3-1)+2(n_3-4)_+
 -n_5(n_5-1)+\tfrac{10}3(n_5-4)_+ .
\end{aligned}
```
The class three and five contributions are at most 28 and 9
respectively. For $m\le7$ use $`n_2\le3,n_4\le2`$ to bound the
right side by 84. For $m\ge8$ it is below $50+m(12-m)\le82$.
This proves the coarse bound.

**Three enlarged cutoffs.** The following are all the possibilities
after reduction, using the ordinary proof's same integer check.

| Required $\Delta$ | Strict upper bound for $F$ | Multiplicity vectors tested | Surviving integer parts |
|---:|---:|---:|---|
| $1$ | $0.58$ | 155 | $`(1,3^{[2]})`$, $`(1,3^{[4]})`$ |
| $2$ | $0.80$ | 1342 | $`(2,3^{[3]})`$, $`(2,3^{[5]})`$ |
| $3$ | $0.90$ | 7171 | none |

To check that the original loop bounds suffice, take $R=0.90$.
For two threes $`v<3R+R^2/4<3`$, so the ordinary proof's (4)
holds unchanged. The class three contribution is at most $22.1$
and the class five contribution at most $6.25$. For $m\ge13$,
$`n_2<0.45m+0.405`$, $`n_4<0.225m+0.2025`$, giving
```math
11\le 8\Delta+3\lt 38.77+m(10.84-m)\lt 11.
```
Thus $m\le12$, $n_2\le5$, $n_4\le2$, and (4) again rules out
$`n_3,n_5\ge18`$ individually. For reproduction use the unchanged
functions in the linked ordinary proof and replace its final loop by

~~~python
for h,r in [(1,580),(2,800),(3,900)]:
    V = list(vectors(4,h,r))
    print(h, r, len(V), [w for w in V if possible(w,4,h,r)])
~~~

**Reversing the reductions.** In the first two lines let $\eta$
be the required gain, $a$ the surviving count of threes. In a
reduced list each pair of threes scores at most two and the low
entry scores at most $\eta$ against each three. These bounds give
exactly $C(p)+\eta$. Hence they are attained and every reduction
preserved $\Delta=\eta$. If the errors on the threes sum to $s$,
the low entry is at least $4\eta/(3+s/a)$. The total error $d_0$
discarded by deletion therefore satisfies
```math
F\ge d_0+s+4\eta/(3+s/a)-\eta
\ge \eta/3+d_0+(1-4\eta/(9a))s .
```
In both lines $`d_0<1/4`$ and $`d_0+s<1/3`$.

Undo the operations with all integer parts at most four, the
total error of parts three and four below $1/3$, and at least three
odd parts. The error bound persists since it is at most $s$ plus
the errors restored by deletions. The number of odd parts cannot
decrease.

* When restoring $2m+e$, $m\ge1$, we have $`e\le d_0<1/4`$.
  As in the [integer catalogue](integer-catalogue.md#4-a-quantitative-reverse-reduction),
  preservation requires
  $`\displaystyle \sum_i g_i=m(m-2)/2,\qquad g_i=\lfloor(2m+e)z_i/4\rfloor-m b_i/2 .`$
  For $m=1$ the product increase $`2e_i+e z_i`$ is below two
  on odd parts and below four on even parts. Indeed it is at
  most $(2+e)(0.8-e)+e b_i$ since $e_i+e\le F$.
  Thus each odd part loses a half
  and no part gains, excluding $m=1$. For $m\ge3$ each positive
  $g_i$ satisfies $`b_i\le6g_i`$ by parity and $b_i\le4$. Hence
  $`\displaystyle (1-3e/2)\sum_i(g_i)_+ \le (m+e/2)(F-e)/2 < (1-3e/2)m/2`$
  since $`(1+e/6)(0.8-e)<1-3e/2`$ for $0\le e\le1/4$.
  This excludes all $m\ge3$. Only parts zero and four can return.
* Every reverse split must preserve all scores to other entries
  in aggregate. Splitting a three or a four into positive parts
  loses a point against another three. Indeed the total error
  involved is below $1/3$, so a child of part one, two or three
  scores at most zero, one or two respectively against that three.
  A split of the two into two ones is possible, and then each
  scores one against every three. A split involving a zero part
  preserves the other label.

At the end a zero part cannot have any positive edge since each
entry is below $4+1/3$ and the zero part is below $0.8$. Thus if
the original list has no isolated vertices, its parts are fours,
$a$ threes and either a single $\eta$ or, for $\eta=2$, two ones.
The low-to-three scores are as in the reduced list, split into
two ones when applicable.

## 3. An exact block at $Q_4$

Remove the $`n>k/3`$ copies of $Q$. Write $V$ for the remaining
mass, $`b_i=f(Qy_i)`$ on these remaining entries, and
```math
A=\sum b_i,\qquad E=QV-A,\qquad P=4n+A,\qquad d=Q-2 .
```
Since $`Q>2`$, $2n\le k$ and $`V\le k+1-2n<2n`$.
If $P\le2k$, sampling on the remainder gives
```math
B\le4C(n)+n(2k-4n)+C(k+1-2n)=C(k)+k-3n,
```
a contradiction. Since $`P+E=2T-d(2n-V)<2k+2`$,
we have $P=2k+1$ and $`E<1`$.

Use ordinary coordinates $4$ on the copies of $Q$ and
```math
z_i=\max(2y_i,b_i)
```
elsewhere. This gives at least the old score on every edge.
As $`b_i\le z_i\le Qy_i`$, the integer parts are unchanged and
$`F\le E<1`$. Thus §2 gives $B\le C(k)+10$. There are at most
nine parts one. Indeed merging five disjoint pairs of ones would
add at least ten points between the new vertices alone, violating
the same bound after merging.

Only parts one can have $`b_i>2y_i`$, since $2a_b\ge bQ$ for
$b\ge2$. Each such adjustment costs at most $1-2/Q=d/Q$, so
```math
F\le 2u-1-d(2n-9/Q). \tag{1}
```
The [strictly cheaper row 2 comparison](all-integer.md#1-left-limits-and-the-endpoint-of-the-tail-bound)
gives $`B>T^2/Q_2^2-2T/Q_2`$. Using $B\le C(k)+10$ yields
```math
2u-1\lt 2\sqrt2-2+\frac{k\delta}{2+\delta}+\frac{27}{k}.
```
Indeed $`20+2\sqrt2+\delta(2k+1)/(2+\delta)<27`$. Since
```math
2d/3=2\delta/(Q+2)\ge\delta/(2+\delta),\qquad d\le 3/(k-4),
```
we obtain $`F<2\sqrt2-2+27/k+13.5/(k-4)<0.90`$.
The last line of the ordinary test excludes $j\ge3$.

For $j=1,2$ compare with the listed row 4 price
$T'=n'Q+ah+j/h$. This list scores $C(k)+j$ since
$Qh=a_3$, $f(Q/h)=1$, $f(h^2)=2$ and $`h>1`$.
We have $T\le T'$ and
```math
2u\le 2T'-2k\le 1+j/3+kd .
```
Indeed $`2h-3=d(4Q-1)/(3Q)<1.5d`$, $`2/h<4/3`$ and
$2n'+1.5a\le k$. With $b=2k/3-4.5$, (1) gives
```math
F\le \min(1-bd,\ j/3+(k-b)d)\le 1-(1-j/3)b/k .
```
This is below $0.58$ for $j=1$ and below $0.80$ for $j=2$.
Thus §2 applies with $\eta=j$ and gives $F\ge j/3$.
In particular $d\le(2/3)/b$, so $`ck<2`$ by
$\delta=d(Q+2)/3$.

In §2 the residue $2k+1\bmod4$ fixes the count $a$ of threes
as stated. The ordinary score is exactly $C(k)+j$, so every
shifted pair has its ordinary score. There are no isolated entries
by minimality. Each four costs at least $Q$ and each three at least
$h$. If the threes have total mass $R$, the lows cost at least
$ja/R$ by their scores against the threes, strictly more for a
single part two since $`a_2>2`$. As $R+ja/R$ is strictly increasing
for $R\ge ah$, we obtain
```math
T\ge n'Q+ah+j/h=T'.
```
Equality forces all fours equal to $Q$, all threes equal to $h$
and the $j$ lows equal to $1/h$, including when $T=k+1$.

## 4. Excluding a mixture

Use the narrow groups $`G_1,G_2`$ in $`[1,1+\delta]`$ and
$`[Q,2+2\delta]`$ with counts $m,q$ and total deviation $U$ from
their labels one and two. Let $V$ denote the mass outside them.
For each outside entry put
```math
b_i=\lfloor y_i+c\rfloor,\qquad
z_i=\max\{y_i,b_i,\tfrac12\lfloor 2y_i+c\rfloor\},\qquad
A=\sum b_i,\qquad L=\sum (z_i-y_i).
```
Then $`\lfloor z_i\rfloor=b_i`$ and $`z_i\le(1+\delta)y_i`$, since
$f(v)\le v$. Every row in $G_1$ scores at most $b_i$ against
this entry and every row in $G_2$ at most $\lfloor 2z_i\rfloor$.
All internal scores on the groups are at most their label products.

**Exclusion criterion.** A minimizer cannot satisfy both
```math
U\gt L+9\delta,\qquad m\gt A+1. \tag{2}
```
Indeed put $r=k-m-2q-A$. The outside errors have sum
$`F=V+L-A=u+r-U+L<r+1`$, so $r\ge0$. Each entry of $G_2$ gains
at most $2r+1$ against the outside over its label products,
and its diagonal cost cancels the one. If $r\ge1$, then
$`V<A+r+1`$ and sampling gives
```math
B\le C(k-r)+2rq+C(A+r+1)-C(A)
  =C(k)+A+r-rm\lt C(k).
```
Thus $r=0$. The ordinary list of outside $z_i$ has gain at least
$j$ over $C(A)$ with error $`F<1`$. By the ordinary cases of the
[first](../plusone/first-jump.md) and [second](two-point-bound.md)
jump theorems this gain can be supplied by a tail of integer-part
sum at most eight and error at most $F$. Scale the witness by
$1+\delta$ and pad with ones to the original integer-part budget
$k$. This preserves at least every required ordinary score since
$f((1+\delta)v)\ge\lfloor v\rfloor$. The sum is at most
$`k+F+9\delta<T`$, a contradiction.

## 5. Checking the interval tests

Assume there are fewer than $k/2$ exact ones and at most $k/3$
copies of $Q$. Let $X,Y$ be the masses in the two broad intervals
and $W=T-X-Y$. A nonunit in the first has no tight edge to that
interval. A member strictly above $Q$ in the second has no tight
edge to that interval. Consequently
```math
Y+W\gt k/4,\qquad X+W\ge (T-Qk/3)/2\gt 0.1656k . \tag{3}
```
Every member of either broad interval outside its narrow group
has no tight edge to either broad interval. Indeed the product
across the two intervals is below three, and a member above
$s(1+\delta)$ paired with a member of label $t$ gives product
strictly above $a_{st}$. These excess members have combined mass
at most $W$ and already have $`z_i=y_i`$ in §4. Thus
```math
V\le2W,\quad L\le\delta W,\quad A\le(2+\delta)W,\quad
X\le(1+\delta)m+W,\quad Y\le2(1+\delta)q+W .
```
Since $`d=Q-2>0.74\delta`$, (3) gives
```math
U\ge qd\gt \frac{0.37\delta}{1+\delta}(k/4-2W)\gt \delta(W+9).
```
If $m\le A+1$ then
```math
X+W\le2W+(1+\delta)((2+\delta)W+1)\lt 0.1656k .
```
Both numerical comparisons hold at $W/k=0.040,k=600$ and
$W/k=0.041,k=1000$, using $\delta\le4/(k-4)$, and improve as
$W/k$ decreases or $k$ increases. We get (2), which is impossible.

For the last test take $X,Y$ to be the masses of the narrow groups
and $W=V$. Again (3) holds. Now $L\le\delta W$, $A\le(1+\delta)W$
and
```math
U\gt \frac{0.37\delta}{1+\delta}(k/4-W)\gt \delta(W+9).
```
At $W/k\le0.060$, $k\ge1000$, the assumption $m\le A+1$ gives
$`X+W\le(1+\delta)((1+\delta)W+1)+W<0.1656k`$.
Thus (2) rules out this case as well.
