# XXVIII D. All ordinary maximizing graphs at the fifth root

Use [Part XXVI D](26-ordinary.md) with $d=5$, $z=z_5$, $a_j=j+(j-1)\delta$ for
$j\ge1$, and remove all exact copies of $z$ from the minimum-mass
realization of each maximizing graph. Assume $k\to\infty$, $`c>0`$,
$ck=O(1)$ and $P=p=\lfloor5(k+u)/z\rfloor$, with $v$ the
corresponding fractional part. Write $r=p\bmod5$ and
$`J=\widehat F_c(k+u)-H_5(p)`$. The scaled coordinates on the tail
are $`t_i=zy_i=b_i+e_i`$.

**Result.** There are 63 tail graphs in total. The maximum
multiplicities in one ordinary column are as follows. Every positive
cell can be attained in full at one budget.

| $J\backslash r$ | 0 | 1 | 2 | 3 | 4 |
|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 6 | 5 | 5 | 7 |
| 1 | 9 | 3 | 2 | 4 | 3 |
| 2 | 5 | 5 | 2 | 2 | 3 |
| 3 | 0 | 0 | 1 | 0 | 1 |

The sharp maximum number of distinct positive coordinates in one
graphwise minimum is **four**, including the main value. For
example, $123$ achieves four.

## 1. Short list and exact prices

Each digit is the label of one tail vertex. Concatenation denotes
multiset union and $\varnothing$ is the empty suffix. An ordinary
digit $b$ has coordinate $t=a_b$. Use the following replacements
on the indicated block only, leaving the suffix ordinary. Put
```math
A=a_4,\quad D=a_5,\quad R=\sqrt{a_2D},\quad
U=D/A,\quad W=a_2D/A .
```
All scores start at $`\lfloor b_i b_j/5\rfloor`$. A listed carry
adds one to that pair score. Edges to main copies have score $b_i$,
and the main clique has score 5.

The 22 ordinary words at $J=0$ have no carries. Grouped by residue
they are
```math
\begin{array}{c|l}
 1 & 1,\ 123,\ 24,\ 33,\ 344,\ 4444\\
 2 & 11,\ 2,\ 223,\ 34,\ 444\\
 3 & 111,\ 12,\ 233,\ 3,\ 44\\
 4 & 1111,\ 112,\ 13,\ 22,\ 234,\ 4 .
\end{array}
```
The remaining words are in this table. The carry descriptions
refer only to the block, except for the explicit edges to 8.

| $J$ | Block | Suffix or range | Changed coordinates | Carries |
|---:|---|---|---|---|
|0|$`1\,4^7`$|none|$1\mapsto U$|all $14$|
|1|$23$|none|none|none|
|1|$`1\,4^m`$|$1\le m\le6$|$1\mapsto U$|all $14$|
|1|$22$|$\varnothing,1,3,33$|both $\sqrt D$|$22$|
|1|$33$|$\varnothing,2,22,4$|both $R$|$33$|
|1|$333$|$\varnothing,2$|one center $`a_2D/a_3`$|both center edges|
|1|$333$|$1,22,24,4$|all $R$|all $33$|
|2|$`11\,4^m`$|$2\le m\le7$|both ones $U$|all $14$|
|2|$`2\,4^m`$|$2\le m\le7$|$2\mapsto W$|all $24$|
|2|$333$|$\varnothing,2$|all $R$|all $33$|
|2|$3333$|$22,4,8$|all $R$|all $33$ and all $38$|
|3|$3333$|$\varnothing,2$|all $R$|all $33$|

For a word of label sum $S$, append $(p-S)/5$ copies of $z$,
requiring an integral nonnegative count. The exact remaining test
is
```math
\pi=\sum_i(5t_i/D-b_i)\le v .                 \tag{1}
```
Use only the row of the actual gain $J$. In particular every
ordinary digit contributes $(b_i-5)\delta/D$ to the price. At
$r=4$ the word $`1\,4^7`$ enters exactly $5\delta/D$ before
$`1\,4^2`$ opens gain one.

To verify the prices, the clique argument of Part XXVI D fixes the
main copies. The single-coordinate lower bounds are $`t_i\ge a_{b_i}`$,
and a carry of target score $q$ requires product at least $Da_q$.
On the complete $22$ or $33$ blocks the minima follow by summing
AM–GM on their edges. The $333$ star has center cost $x$ and two
partners of cost at least $`\max(a_3,a_2D/x)`$. The sum is minimized
at $`x=a_2D/a_3`$ since $`a_2D<2a_3^2`$. For the complete blocks with
fours take the least four $y\ge A$. The other side costs at least
$D/y,2D/y$ or $a_2D/y$, respectively. With the cost $my$ added,
all three bounds increase for $y\ge A$ for small $c$. In the
$3333$ block with suffix 8 the extra edges hold strictly because
$`8\sqrt{10}>25`$. Substitution gives all the indicated scores for
small positive $c$. All incidental tail products are strictly between
their consecutive thresholds at $c=0$. Strict convexity in the
logarithms gives uniqueness. The main clique is identified by its
unbounded class of equal rows, and the scores to that clique recover
the labels.

For simultaneous attainment take $c=0.001/k$. Choose $p\equiv r$
modulo 5 so that $p/\sqrt5-k$ lies in a small interval about
$(\sqrt5-1)/2+0.0001$, and set $u=(p+v)z/5-k$. Use $v=0.1$ at
gain zero except at residue 4, where one takes the midpoint of
the two prices above. At gain one use $0.48$ in residues 1 and 4
and $0.49$ elsewhere. At gain two use $0.6$ for residues 2 and 4
and $0.652$ elsewhere. Use $0.652$ at gain three. By (1) these
choices cover the entire indicated cell. Part II gives the required
ordinary gain and rules out the next numerator at this clearance
from $v=1$. The fifth-root score beats $C(k)$ by a positive multiple
of $k$, while $`u<0.911`$ for small enough intervals. The four other
squarefree roots can be kept strictly below $C(k)$ as in Part II,
Section 6. Indeed $`0.911<\sqrt2-1/2`$, so each root admits an
open phase arc with fixed clearance, and the choices can be made
simultaneously with that of $p$ by Kronecker's theorem applied
to $\sqrt5/5,\sqrt2,\sqrt3,\sqrt6,\sqrt7$. The varying $v$ in
the narrow window tends to $1/4$ and preserves this clearance.

## 2. Removing large labels

Write $E=\sum e_i$. Part XXVI D gives a bounded tail and
$E\le v+o(1)$. By comparison to the rounded second root in Part II,
$v\le\sqrt{10}-5/2+o(1)$. The next offers in Part II give the
following strict upper bounds on $E$ for sufficiently large $k$.
At gain zero the residue must be nonzero.
The [unshifted fifth-root bound](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md)
at $`E<2/3`$ gives $J\le3$ by replacing the tail scores with
$`\lfloor t_i t_j/5\rfloor`$, which can only increase them.
```math
\begin{array}{c|l|c}
 J&\text{upper bound}& e\text{ used below}\\ \hline
 0&0.25001&0.251\\
 1&0.48685\ (r=1,4),\quad0.50001\ \text{otherwise}&0.501\\
 2&0.64912\ (r=2,4),\quad0.66229\ \text{otherwise}&0.663\\
 3&0.66229&0.663
\end{array}                                                   \tag{2}
```

Here is the large-label reduction, adapted from the unshifted
fifth-root proof. Use the unshifted scores $`\lfloor t_i t_j/5\rfloor`$
for comparison. Their increment over $H_5(S)$ is at least $J$.
Merge two entries whenever their product is below 5, replacing them
by their sum. This preserves label sum and error since $`E<1`$, and
cannot decrease the comparison score. Delete any five with scores
equal to its partners' labels. This preserves the increment.
Repeat to termination. Every original label at least eight leads
to a surviving label at least as large. Two such labels cannot
merge into one. These operations will only be used for the size
bound.

On the reduced list put $c_e(b)=b(5+2e-b)$ and
$`R_{ij}=t_i t_j\bmod 5`$ in $`[0,5)`$. Expanding the score gives
```math
10J\lt e^2+\sum_i c_e(b_i)-2\sum_i b_i e_i-2\sum_{i\lt j}R_{ij}.
                                                              \tag{3}
```
Let $i,j,k',l,u$ be the numbers of labels $1,2,3,4,6$.
Split $k'=h+v'$ at error $1/7$ and $u=x+m$ at error $1/6$,
the first summand counting errors at least the indicated cut.
All products are at least five. Thus $i\le1$, $i(j+k')=0$,
$j\le2$, and
```math
(3\mathbf1_{j=2}+h)/7+x/6\lt e .
```
Indeed two twos require total error at least $`2\sqrt5-4>4/9`$,
and a one and a three cannot reach five. With $C(n)=n(n-1)/2$,
```math
\begin{aligned}
 R_0={}&4C(v')+C(l)+C(m)+jk'+2k'l+3l\mathbf1_{j=2}+iu\\
       &+4hv'\mathbf1_{h=4}+3v'm\mathbf1_{h=3}
       \le\sum_{i\lt j}R_{ij}.
\end{aligned}
```
These terms use pairs unable to gain a carry. For labels $a\le b$
and combined error $f$, their product is at most
$ab+bf+\mathbf1_{a=b}f^2/4$. For the term with $j=2$ use the
smaller two, since the larger has error at least $\sqrt5-2$.
For the last two terms there are three errors at least $1/7$
outside the pair.

In (3) omit fives and labels at least eight provisionally. A zero
contributes zero and a seven has negative $c_e$. The upper bound
```math
e^2+i c_e(1)+j c_e(2)+k'c_e(3)+l c_e(4)+u c_e(6)
         -2R_0-6h/7-2x
```
is below $20,35,40,40$ in the four rows respectively by
the integer check below. It suffices to maximize with
$v'\le2,l\le5,m\le1$, since the three quadratic deductions
prevent any gain from further increases.

Suppose the maximum label is $M\ge8$. For a surviving five of
least error $f$, a partner of label $b$ and error $g$ must
satisfy $5g+f(b+g)\ge5$, forcing $b\ge8$ and $f+g\ge5/M$.
The number of fives is at most
$`(E-g)(M+g)/(5(1-g))<e(M+1)/5`$. Hence if there are $l_M$
copies of $M$, the omitted contribution is bounded by
```math
l_M c_e(M)+\max(0,2e^2(M+1)-50/M).
```
This decreases for $M\ge8$. The check at $(M,l_M)=(9,1),(8,2)$
excludes both cases in every row. Therefore the **original**
labels are at most eight with at most one eight.

Return to the original graph. A zero needs a scoring partner,
and a five off the main clique must score more than some partner's
label since otherwise lowering it to $z$ preserves all demands.
Either requires a partner eight. With $f$ the error of this zero
or five and $g$ the error of the eight,
$5\le8f+(5+f)g$ implies $f+g\ge5/8$ and $`g<0.131`$.
All other errors sum to less than $0.038$. Thus no other pair
can carry. For the eight this follows by checking
$`bg+(8+g)0.038<5-(8b\bmod5)`$ for $b\le7$, and the exceptional
zero or five cannot carry with a label below eight.
At integer coordinates ten times the increment is at most
$6l'-l'(l'-1)-30$ for $l'$ labels not divisible by five.
Indeed each such pair loses at least one in the product remainder
and an eight costs 30 more than a three on the diagonal.
Even adding ten for the single carry leaves a negative result.
This proves that all original labels belong to $1,2,3,4,6,7,8$.

## 3. Integer certificate on the original graph

Run [fivelist.py](fivelist.py) with ordinary Python and assertions
enabled. It uses only integers. All pairs start at their integer
scores for sufficiently small $c$ since no label is divisible by
five. At most one additional unit is possible by the product bound.
The following explains why the certificate can only overcount.

* Place each error in bin $`u_i=\lfloor15e_i\rfloor`$. The positive
  bin indices sum to at most $\lfloor15e\rfloor$ by (2).
  The product of the upper endpoints, with strict rounding, gives
  an upper score on each pair. Two bin-zero vertices cannot carry,
  as one checks on the seven labels excluding a pair of eights.
* Enumerate the positive bins first and then a sorted bin-zero
  suffix, always with the cutoff 28 of Part XXVI D. For a prefix
  write $`D_0=\sum b_i(5-b_i)+2\sum_{i<j}(5q_{ij}-b_i b_j)`$
  using upper scores. If $W_0$ is the largest possible increase
  from one allowed bin-zero vertex, adding $l$ such vertices
  increases $D_0$ by at most $lW_0-l(l-1)$. The code maximizes
  this quadratic over the remaining integer range. Completion
  requires $D_0\ge10J+r(5-r)$ with the final residue $r$.
* Within each label use decreasing error order. A carry is
  compulsory if the lower endpoints have product strictly above
  its unshifted threshold, since this fixed grid has positive
  clearance from every strict lower test. Choose all other possible
  carries subject to the exact score and monotonicity within labels.
* In a second grid of denominator $Q=10^5$ let $`l_i,h_i`$ bound
  $\lfloor Q t_i\rfloor$. Apply the total budget of (2) to the
  upper endpoints. A required score $q$ implies
  $`l_i\ge\lfloor5qQ^2/(h_j+1)\rfloor`$ and conversely for $j$.
  Repeat these tests and bisect integer intervals. A graph is
  dropped only if all boxes are empty. A surviving box need not
  realize the requested scores.

The four rows have respectively $37,42,19,2$ surviving graphs.
The certificate checks equality of sets with Section 1 together
with precisely the exclusions below, including all edge demands.

## 4. Excluding the remaining 37 graphs

At the first jump in residue $r\ne0$ the competing price is
$`P_{1,m_0}=5/A-1-m_0\delta/D`$ with $m_0=6-r$.
At the second jump in residues $0,2,3$ it is
$`P_{2,m_0}=2(5/A-1)-m_0\delta/D`$ with $m_0=7,5,4$ respectively.
A graph already costing this much at the preceding gain is
excluded by maximality.

**Missing edges.** At $J=0$ the words $`1\,4^m`$ for $m=2,3,4,5$
can have a single missing $14$ carry in the certificate.
At $J=1$ the words $`11\,4^m`$ and $`2\,4^m`$ for $m=2,4,5,7$
can miss a single $14$ or $24$ carry respectively. Every center
still has a neighbor. In the first two types choose one four
neighbor for each one. Each four chosen $j\le2$ times costs
at least $y+jD/y$ together with those ones, increasing for $y\ge A$.
In the last type use $y+a_2D/y$, also increasing. Consequently
completing the missing carry costs nothing. The same applies at
$J=2$ to $3333$ with optional suffix 2 and a single missing $33$
carry, since two disjoint remaining edges force the cost $4R$.
This rules out 14 graphs.

**Other gain-zero words.** The six words $`1\,j\,4^m`$ with
$1\le m\le j\le3$ have all $14$ carries on the first one only.
Their price is $`P_{1,m_0}`$, since $m+5-j=m_0$.
The four words $`6\,4^m`$ for $2\le m\le5$ have all $46$ carries.
At a least four $y\ge A$ use the increasing bound $my+D^2/y$.
Relative to the one in $`P_{1,m_0}`$, here $m=m_0$, replacing it
by a six costs an additional
```math
5D/A-6-(5/A-1)=5\delta/A\gt 0 .
```

**Other gain-one words.** For $`16\,4^m`$ with $m=2,4,5,7$, all
$14,46$ pairs carry. Use the increasing bound $my+(D+D^2)/y$
for $y\ge A$. Again the replacement costs $5\delta/A$ above the
two-one price, and $m\le m_0$.

The eight words
```math
2224,\ 22344,\ 224,\ 2244,\ 224444,\ 2344,\ 23444,\ 2344444
```
have a center two gaining with every other two and four. One
four already forces the combined cost at least $A+W$, attained
with the remaining digits at their thresholds as $`a_2^2>A`$.
The noncentral digits contribute $-m_0\delta/D$ in (1),
while replacing the two special ones by this two costs
```math
5a_2/A-2-2(5/A-1)=5\delta/A\gt 0 .
```
Finally $226$ has the center two gaining against both partners.
The six and the center cost at least $`a_6+a_3D/a_6`$ by the
same increasing bound. The center costs more than the two special
ones since $`a_3A>2a_6`$, while the other digits contribute
$-2\delta/D$ instead of $-7\delta/D$. This excludes the last
13 graphs and completes the proof.
