# XXVIII B. All ordinary third-root score graphs

Use [Part II](02-transition.md) and the graphwise minimum convention of
[Part XXVI D](26-ordinary.md), omitting isolated vertices. Suppose
$k\to\infty$, $`c>0`$, $ck=O(1)$, the limiting mass is concentrated at
$\sqrt3$ and the actual numerator is the ordinary $p=\lfloor3(k+u)/z\rfloor$.
Set
```math
a=a_2,\quad b=a_3,\quad d=a_4,\quad f=a_5,\quad g=a_6,\quad
z=\sqrt b,\quad x_j=a_j/z,\quad
v=3(k+u)/z-p,\quad J=\widehat F_c(k+u)-H_3(p).
```

**Result.** There are exactly 39 possible tail graphs in this regime.
Each one occurs for arbitrarily large rows. The sharp maximum number
of distinct positive coordinates in a graphwise minimum is **five**,
including the main value. Here are the counts by bonus and residue.

| $J$ | $p\equiv0$ | $p\equiv1$ | $p\equiv2$ |
|---:|---:|---:|---:|
| 0 | 5 | 2 | 4 |
| 1 | 12 | 7 | 8 |
| 2 | 1 | 0 | 0 |

## 1. The table

A digit $i$ means a tail vertex scoring $i$ against every main copy.
The table gives ordinary coordinates $y$. For compactness put
```math
D=x_4,\quad R=a/D,\quad S=b/D,\quad T=b/x_2,\quad U=f/T,
\qquad Q=\sqrt a,\quad W=\sqrt g .
```
Exponents in a word indicate repetition, as do bracketed exponents in
the coordinates. Start each tail edge at $\lfloor ij/3\rfloor$ and
add one for each pair of types indicated in the third column. Use all
such pairs that occur, subject to the two exceptions below.

| $J$ | Word | Raised pairs | Minimum coordinates in word order |
|---:|---|---|---|
| 0 | empty, $1,2,11,12,22,111,222$ | none | $x_i$ at each digit $i$ |
| 0 | $24$ | $24$ | $S,D$ |
| 0 | $224$ | $24$ | $z/\sqrt2,z/\sqrt2,\sqrt2z$ |
| 0 | $12^5$ | $12$ | $`1/x_2,x_2^{[5]}`$ |
| 1 | $12^r$, $1\le r\le4$ | $12$ | $`1/x_2,x_2^{[r]}`$ |
| 1 | $112,1125$ | $12,15,25$ | $1/\sqrt2,1/\sqrt2,\sqrt2$, optionally $x_5$ |
| 1 | $i^r33$, $`i,r\in\{1,2\}`$ | $33$ | $`x_i^{[r]},\sqrt d,\sqrt d`$ |
| 1 | $22,222,224,2244,225$ | $22,24,25$ | two $Q$'s and $x_i$ on the other digits |
| 1 | $2^r34$, $1\le r\le4$ | $24,34$ | $`x_2^{[r]},U,T`$ |
| 1 | $124^r$, $1\le r\le3$ | $12,14,24$ | $`R,S,D^{[r]}`$ |
| 1 | $1224$ | $12,24$ | $1/S,S,S,D$ |
| 1 | $1224$ | $12,14,24$ | $R,x_2,S,D$ |
| 1 | $2^r4^m$, $(r,m)=(2,2),(3,2),(1,3)$ | $24,44$ | $`(b/W)^{[r]},W^{[m]}`$ |
| 2 | $1224$ | $12,14,24$ | $Q/z,z/Q,z/Q,zQ$ |

In $222$ at bonus one, only the last two digits have the raised
$22$ edge and coordinate $Q$. In $1224$ with coordinates $R,x_2,S,D$,
only the **second** two has a raised $24$ edge.

For digit sum $s$ require $s\equiv p\pmod3$ and add $(p-s)/3$ copies
of $z$. At a given budget keep precisely the rows of the actual bonus
$J$ that satisfy
```math
\frac3z\sum_{\rm tail}y_i-s\le v .           \tag{1}
```
Thus the table is also a direct price rule. The labels are recovered
as the most frequent incident scores since the main group has
$\asymp k$ vertices. None of the tail vertices is a main twin.
The only row with five different values is $R,x_2,S,D$ with the
main value $z$. Their limits in increasing order are
$\sqrt3/2,2/\sqrt3,3\sqrt3/4,\sqrt3,4/\sqrt3$.

## 2. A small integer certificate for completeness

Write $`t_i=zy_i=b_i+e_i`$, $`b_i=f_c(t_i)`$, $E=\sum e_i$ and let
$q_{ij}$ be the tail scores. Part XXVI D gives at most 28 tail
vertices, including any zero labels. In particular $E\le v+O(\delta)$.
The comparison with the second-root reference in Part II, Section 3,
uses only the bounded tail and maximal score. Thus
$v\le\sqrt6-3/2+o(1)$ and $`E<.95`$ eventually. The ordinary offers
of that part and their unshifted upper bounds give
```math
\begin{array}{c|c}
J&\text{necessary bound}\\ \hline
0&E\lt .5001\\
1,\ 3\mid s&E\lt .9000\\
1,\ 3\nmid s\ \text{or}\ J=2&E\lt .9500
\end{array}
```
Here the exclusions at zero and at bonus one in residue zero follow
from the available prices tending to $1/2$ and $7\sqrt2-9$, respectively.
Only $3\mid s$ allows $J=2$, and no larger bonus is possible.
For $r=s\bmod3$ use
```math
F=\sum_i b_i(3-b_i)+2\sum_{i\lt j}(3q_{ij}-b_i b_j)
                =6J+r(3-r).                                 \tag{2}
```

**Large labels.** All $b_i\le6$ and at most one equals six. To see
this use the [unshifted third-root proof](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md),
inequality (1) and its first finite check. Pass to scores
$`\lfloor t_i t_j/3\rfloor`$ and merge pairs of product below three
until none remain. This cannot decrease $F$, preserves $s,E$ since
$`E<1`$, and keeps distinct entries of label at least six distinct
with at least their original labels. By the quoted check and inequality,
the new $F$ satisfies
```math
F\lt 18+\sum_{i:\,b_i\ge5}
\left[b_i(3+2E-b_i)+2e_i
   \left(1-\frac{(b_i+1)(1-E)}{1-e_i}\right)\right] .
```
Each summand is below $`b_i(4.9-b_i)+1/2`$, hence negative. For $J\ge1$
one seven or two sixes would give $`F<6`$. For $J=0$ each summand is
at most $`b_i(4.0002-b_i)`$, ruling them out by $F\ge0$.

**Multiples of three.** A zero must score on some edge. A three off
the main group needs $`q_{ij}>b_j`$ on some edge or it could be lowered
to $z$. Call these edges required. They satisfy
```math
e_i(b_j+e_j)\ge3(1-e_j),\qquad e_i+e_j\ge1/2 .
```
Indeed for $`e_i+e_j<1/2`$ the product excess over $`b_i b_j`$ is at
most $`6e_i+(3+e_i)e_j<3`$. Two required edges must intersect. No
vertex can serve two such neighbors since that would imply
```math
E\ge e_j+\frac{6(1-e_j)}{6+e_j}
       =1-\frac{e_j(1-e_j)}{6+e_j}\ge 1-1/24\gt .95 .
```
The only possible required edge internal to labels zero and three
is $33$. Hence there is either at most one zero and no three, or
at most two threes and no zero. Two threes require a mutual score
of four, impossible if one error is below $.1$, since
$`3.1\cdot3.85<12`$. A zero has error at least $`3/6.95>.4`$.
For a six, replacing it by two main vertices is affordable. It follows
that $`\sum_{j\ne i}(q_{ij}-2b_j)_+\ge3`$, allowing equality.

**Cover.** Run [threelist_search.py](threelist_search.py) with
Python 3 and assertions enabled. The two passes are $J=0$ with
$`E<.5001`$ and $J\ge1$ with $`E<.95`$. The lower cap for $J=1$ in
residue zero is used at the last step. Here are the reproducible counts.

| Pass | Prefixes | Boxes | Boxes reaching edge search | Distinct graphs |
|---|---:|---:|---:|---:|
| $J=0$ | 1158 | 1141 | 166 | 26 |
| $J\ge1$ | 42689 | 22744 | 1140 | 770 |

For clarity, the following describes every pruning step.

* Enumerate the vertices of positive error decile
  $`p_i=\lfloor10e_i\rfloor`$ in decreasing $`(p_i,b_i)`$ order, pruning
  by the error cap and the multiplicities just proved. Bound pair
  scores above by using both open upper endpoints and dividing their
  product by three. In the remaining decile zero, first select the
  possible three and six. For each other digit $t=1,2,4,5$ write
  $v_t$ for its diagonal term in (2) plus twice its edge contributions
  to the prefix at the upper scores. Two decile-zero vertices cannot
  improve on $`\lfloor b_i b_j/3\rfloor`$ by direct substitution.
  Their contribution to (2) is therefore nonpositive and at most
  $-2$ if both digits lie in $`\{1,2,4,5\}`$. Thus $k'$ such digits
  add at most $k'(\max v_t-(k'-1))$. During their multiset search,
  each further digit also costs at least two per previously fixed
  digit in this group. The program stops increasing $k'$ only when
  the upper quadratic is already too small and nonincreasing.
* In a full box sort the vertices by label and decile, ordering ties
  by the actual coordinate. In units $1/D_0$, $D_0=10000$, consider
  intervals $`[l,u),[h,w)`$ and unused strict error allowance $B_0$
  above all lower endpoints. Their sum is strictly below
  $M=\min(u+w,l+h+B_0)$. On the closure at sum $M$ project $M/2$
  to the interval of possible first entries. If $x$ is twice the
  projection, the score is at most
  $\lfloor(x(2M-x)-1)/(12D_0^2)\rfloor$. A lower bound is
  $\lfloor(lh-1)/(3D_0^2)\rfloor$ for all sufficiently small shifts,
  since strict margins persist on this fixed finite grid. Also
  $`\lfloor b_i b_j/3\rfloor`$ is a lower bound, allowing one less on
  $16,26$. For integral products involving a three this follows
  from its coordinate being at least $z$. For two high digits use
  $`a_i a_j-a_3a_{ij/3}=\delta(1+\delta)(3-i)(3-j)/3`$.
* Enumerate the remaining integer scores between the two bounds.
  Every row is nondecreasing in the other index away from its
  diagonal. Use this order, the score targets and the necessary
  row tests for zero, three and six. Identical ordered graphs are
  retained once.

**Integer lower certificate.** For any edge with $`3q_{ij}>b_i b_j`$
choose a nonnegative weight $w_{ij}$. Put $`r_i=\sum_j w_{ij}`$,
$`s_i=\max(b_i,r_i,10^{-8})`$. For every realization,
```math
\sum_i t_i\ge
\sum_i (s_i-r_i)\frac{b_i}{s_i}
      +2\sum_{i\lt j}w_{ij}\sqrt{\frac{3q_{ij}}{s_i s_j}} .
```
This is AM–GM on $`t_i/s_i+t_j/s_j`$ and the individual lower bounds.
The program uses real arithmetic solely to suggest weights. It rounds
them to nonnegative multiples of $10^{-8}$ and recomputes the right
side rounded down termwise with integers and integer square roots.
Subtract $s=\sum b_i$ and compare with the strict error cap.
The remaining **54** ordered graphs are checked by full equality of
sets against the 39 in the table and the 15 exclusions below.

## 3. The fifteen exclusions

Use the scaled excess
$P=\sum t_i-bs/3$, so the left side of (1) is $3P/b$.
For $12^m$ with every $12$ raised this excess is
```math
P_m=b/a-b/3-m\delta/3 .
```
The available bonus-one offer has $m=4-j$ for $j=p\bmod3$.
Any bonus-zero row must cost strictly less. Each bare digit $1,2,4$
at its lower bound adds $-2\delta/3,-\delta/3,\delta/3$, respectively.
For every exclusion the listed pairs are precisely those raised.

* In $112,1122$ with just the larger one joined to every two the
  excess is $`P_3,P_4`$ respectively. In $12^r$, $r=2,3,4$, with just
  the smallest two omitted from the raised edges, the minimum with
  these lower demands raises all $12$ edges. Indeed if $u$ is the
  smallest participating two in scaled units, $u\ge a$ and
  $mu+b/u$ increases there for $m\ge1$. The omitted two may be
  lowered to $a$ as well. This would strictly raise the score.
* In $14,114,144,124,1224$ raise each $14$ and $12$ on the active
  one, leaving the smaller one bare in $114$. The active one and
  fours alone cost at least $ab/d$ and $d$ per four in the sum
  bound, by minimizing $mu+ab/u$ for $u\ge d$. Since
  $`ab/d>b/a`$ by $`a^2>d`$, adding the remaining bare-digit prices
  gives strictly more than $P_{4-j}$ in each case.
* In $2224,22224,2244$ raise each $24$. For $r=3,4$ twos and one four
  the scaled minimum is $ra+b^2/a$, by minimizing
  $u+r\max(a,b^2/u)$ for $u\ge d$. The excess is
  $`P_r+b\delta/a>P_r`$. For $2244$ it is
  $2d+2b^2/d-4b$ after subtracting the neutral price. The difference
  from $P_4$ vanishes at $\delta=0$ with derivative $`19/8>0`$.
* The two remaining graphs have bonus one and residue zero.
  In $1224$ raise $14$, both $24$ and only one $12$. The minimum
  already gives the bonus-two row $X=(A,B,B,H)=(Q/z,z/Q,z/Q,zQ)$.
  Indeed give the participating $12$ weight $w=(A+2B-H)/2$, the
  $14$ weight $A-w$ and the two $24$ weights $B-w,B$ respectively.
  These are positive, all edges are tight, and the incident weights
  sum to the coordinates. The weighted logarithmic inequalities
  prove minimality as in Part II. Finally $144$ with both $14$ and
  the $44$ raised costs $2W+a/W$ by symmetry and monotonicity on
  $`[W,\infty)`$. Its difference from $A+2B+H$ vanishes at zero
  with derivative $`4/(3\sqrt6)>0`$. Both graphs are precluded by $X$.

## 4. Minimum realizations and sharpness

With the main group fixed, each coordinate is at least $x_i$ at
digit $i$. Every displayed list gives exactly the specified demands
for all sufficiently small $`c>0`$. One can check at $\delta=0$ and
retain the tight identities in the table. In particular $`R x_2=a^2/d>1`$
in the five-coordinate row. Here are lower bounds proving optimality.

* The ordinary $12^r$ rows were minimized above. For $24,224$ minimize
  $u+rb/u$ for the four $u\ge D$ with $r=1,2$. For $112,1125$ the
  two is charged $u+2/u$ with the ones. Its unconstrained optimum
  $\sqrt2$ works even with the five at its lower bound. A raised
  pair $33$ or $22$ attains its AM–GM bound with every other digit
  in that table row at its lower bound.
* For $2^r34$ the four $u$ and its partners cost at least
  $u+r\max(x_2,b/u)+f/u$. This decreases up to $T$ and increases
  thereafter, since $`f<T^2<f+b`$ for small shifts. For $124^r$ use
  the smallest four $u\ge D$ to get $ru+(a+b)/u$, increasing since
  $`D^2>a+b`$. The same bound for $r=1$ plus a bare two works for
  $R,x_2,S,D$.
* In $1/S,S,S,D$, the two twos are twins of common value $w$.
  Minimize $u+2w+1/w$ subject to $u\ge D$ and
  $w\ge\max(x_2,b/u)$. The lower bound on $w$ is optimal. Up to
  $T$ the resulting derivative in $u$ is
  $`1+1/b-2b/u^2>0`$, and beyond $T$ it is one.
* For $2^r4^m$ with raised $44$ the fours are twins of common
  value $u\ge W$. The bound $mu+rb/u$ increases there in all
  three cases. The last row is the $X$ minimum proved above.

Uniqueness follows by strict convexity in log coordinates. The main
group is also minimizing with its value free, by the twin scaling
argument of Part XXVI D, Section 4.

To see that no listed graph is redundant, choose the local phase
$v$ at its price (1), or zero for negative prices. In the bonus-zero
rows the positive limiting prices are $1/4,6\sqrt2-8,1/2$.
The last belongs to $12^5$ and $`P_5<P_2`$ at every positive shift.
Thus the local bonus is zero. For bonus one in residue zero the
largest limiting price is $`2\sqrt6-4<7\sqrt2-9`$, strictly below
the second jump. All the other bonus-one rows are at or above their
first jump by the local upper bound of Part II, and no second jump
is available in their residue. The bonus-two row is the exact
second jump. In every case $`v\to v_0<.93`$.

Take $c=k^{-2}$ and choose $p$ in the prescribed residue class with
$p/\sqrt3-k\to.37$, setting $u=(p+v)z/3-k$. Then
$`u\to.37+v_0/\sqrt3<.908`$. Simultaneously choose the other phases
$j(k+u)/z_j$ modulo one to tend to $.997$ for $j=2,5,6,7$.
These choices are possible by Kronecker's theorem applied to
$k/\sqrt3,k\sqrt2,k\sqrt5,k\sqrt6,k\sqrt7$, since their coefficients
and one are rationally independent. The first coordinate determines
$p=3n+j_0$ with the selected residue $j_0$. Each competing ordinary
squarefree offer loses a positive multiple of $k$ to $C(k)$, and
the extra numerators are separated from the budget by fixed phase
gaps. The stable and fourth-root offers have bounded gain. The third
root gains $(.37-(\sqrt3-1)/2+o(1))k$ over $C(k)$, proving global
optimality and the claimed sharpness.
