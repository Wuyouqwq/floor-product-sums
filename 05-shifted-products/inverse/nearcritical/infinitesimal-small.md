# A common small-shift interval through target 381

Use $T_c(M)$ for the least **normalized** sum at score at least $M$.
Thus $a_i=(i-c)/(1-c)$, $`Q_d=\sqrt{a_d}`$, and the original minimum
is $`\sqrt{1-c}\,T_c(M)`$. Multiplicities in brackets may be zero.

**Theorem.** For every sufficiently small $`c>0`$ the
[36 families](../sharp/two-multiplicities.md) attain all the minima
$T_c(M)$ for $1\le M\le381$. In $37\le M\le381$ only 213 requires
a family beyond the original thirty. Consequently the minimum cover
size is exactly **36** on the union of normalized budgets
$S\le T_c(381)$ and $\lfloor S\rfloor\ge10^{49}$, also if the first
range is shortened to $\lfloor S\rfloor\le27$.

The shift interval here is existential. The conclusion for budgets
follows by taking $M$ to be the maximum feasible score, using the
empty list for zero. At $T_c(381)$ the score is exactly 381 by the
[continuation theorem](../tailopt/small-shift-continuation.md).
The lower bound uses the same tests as Sections 2–6 of the
[family count](../sharp/two-multiplicities.md), including 213 in row
21. We give a rule for every minimum in the new range.

## 1. Which records matter

For $M\le36$ use the [first seven rows](small-budgets.md) and
[rows 7 and 8](../plusone/early-jumps.md), as in Section 5 of the
family count. For the remaining targets use the
[old plateaus and counts](../../../04-computations/exact-results-through-381.md)
from the [unshifted interval proof](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md).
If $T_0(M)$ is an integer, that many normalized ones work for every
shift, since normalized thresholds only increase.

For each other $M$ take integer edge demands of total $M$ from a
minimizer. No positive vertex can become isolated. Hence there are
at most $2M$ vertices and finitely many records. The price of each
record in normalized coordinates lies between its old price and
$1/\sqrt{1-c}$ times its old price by scaling. For sufficiently small
$c$ only records with old price $T_0(M)$ can win. This holds on one
common interval since the target range is finite.

Each surviving record has a unique old minimizer by strict convexity
in log coordinates. It is an old optimal vector of some score
$B\ge M$ on the same plateau. In particular the record retains all
but at most $B-M$ edges at their full old scores. This handles all
ways to reduce the demands, even within a plateau.

## 2. Prices on the nonintegral lattices

For $37\le M\le380$ suppose $T_0(M)=p/\sqrt d$ with integer $p$
and $`d\in\{2,3,5,6\}`$. The old vectors have the form
$z/\sqrt d$ for integer partitions $z$ of $p$. Section 4 checks
completeness. Let $N$ be the greatest length of such a vector scoring
at least $M$.

**Longest vectors give exactly the minimizers.** Replace every
numerator $i$ by $`a_i/Q_d`$, meaning that the old entry $i/\sqrt d$
becomes $`a_i/Q_d`$. Then
```math
T_c(M)=\frac{p-cN}{(1-c)Q_d}.
```
For one witness choose the largest $\ell\le p$ with $\ell\equiv p\bmod d$
for which $r=(p-\ell)/d$ satisfies $d\binom r2+r\ell\ge M$.
Use $r$ copies of $Q_d$ and $\ell$ copies of $1/Q_d$.
The only exceptions to this choice have the following complete
numerator lists before replacement.
```math
38:\ (6,6,4,3,3,2),\qquad 331:\ (5^{[11]},3,2).
```
They use the free digit 4 with fixed digits 233 in row 6, and the
fixed digits 23 with zero free ones in row 5. In particular 379
and 380 both use $`Q_2^{[19]}`$ with two copies of $1/Q_2$.

To prove the formula work in **original** units. The proposed entries
are $`v_i=(z_i-c)/\sqrt{d-c}`$. A longest vector has every $z_i\le d$.
Indeed splitting $`z_i>d`$ into $d,z_i-d$ preserves all external
scores and adds a positive internal score. For $`z_i,z_j\le d`$ use
```math
v_i v_j+c-\frac{z_i z_j}{d}
   =\frac{c(d-z_i)(d-z_j)}{d(d-c)}\ge0 .
```
Thus the longest lists are feasible and keep their old scores for
small $c$. Their common original price is $(p-cN)/\sqrt{d-c}$.

**Shorter vectors.** Here $d$ is prime since the sole row with $d=6$
has a unique old vector. Let $z$ have length $`n<N`$. For any retained
record take its [old tight-edge weights](../finite-method.md) scaled
to incident sums $z_i$. Write them as $w_{ij}$ and put
$`q_{ij}=z_i z_j/d`$ on their support, a positive integer equal to the
demand there. For any shifted realization $x$ of this record,
AM–GM applied to $`\sqrt d\,x_i/z_i`$ on the weighted edges gives
```math
\sqrt d\sum_i x_i\ \ge\
    \sum_{i\lt j:\,w_{ij}\gt 0} 2w_{ij}\sqrt{1-c/q_{ij}} .
```
At zero the right side is $p$. Its derivative is
$`-\sum w_{ij}/q_{ij}`$. We have
```math
\frac1{q_{ij}}
   =\frac1{z_i}+\frac1{z_j}-\frac1d
    +\frac{(d-z_i)(d-z_j)}{d z_i z_j}.
```
Two numerators below $d$ cannot share a tight edge by primality.
Bounding the positive remainder for two numerators above $d$ by
the half-sum of squares divided by $d$ gives
```math
\sum\frac{w_{ij}}{q_{ij}}
\le n-\frac p{2d}
     +\sum_{z_i\gt d}\frac{(z_i-d)^2}{2dz_i}
\lt  N-\frac p{2d}.
```
Indeed each summand is strictly less than
$\lfloor(z_i-1)/d\rfloor$, and repeated splitting gives at least
that many new entries per such numerator. For the comparison list
$`\sqrt d\,(p-cN)/\sqrt{d-c}`$ has derivative $-N+p/(2d)$.
The strict derivative gap rules out the shorter record on a right
neighborhood of zero.

**Longest vectors.** Let $r$ be the number of numerators equal to
$d$ minus $B-M$. Section 4 checks
```math
r\ge2,\qquad 2dr\gt p
 \quad\text{or}\quad r\ge2,\quad 2dr=p,\quad 2r\lt N .
```
Mark one main vertex on every reduced edge meeting a main vertex.
At least $r$ unmarked main vertices remain. Take $r$ of them.
They retain the full clique and every demand to the outside.
Their mass in $v$ exceeds the outside mass for small positive $c$
because $`2r(d-c)>p-cN`$.

Give each exterior vertex its mass in $v$ distributed uniformly as
edge weights to this clique. Spread the remaining clique capacities
equally on its internal edges. This supplies incident weights $v_i$
at every vertex, supported on retained demands tight at $v$.
For any realization $x$, AM–GM on $`x_i/v_i,x_j/v_j`$ gives
$`\sum x_i\ge\sum v_i`$. Equality forces $x=v$. This completes the
classification, including records whose old scores exceed the target.

## 3. Other singleton plateaus

For 213 and 381 use the [explicit continuations](../tailopt/small-shift-continuation.md).
At 381 the normalized vector is $`Q_2^{[15]},Q_5^{[3]},a_2/Q_5`$,
already in the family with those two free main values. For each other
singleton put $`h=a_{d-1}/Q_d`$. The unique shifted minimizer is
```math
Q_d^{[r]},\qquad h^{[b]},\qquad (1/h)^{[j]} .
```

| $M$ | $d$ | $r$ | $b$ | $j$ |
|---:|---:|---:|---:|---:|
| 37 | 4 | 3 | 2 | 1 |
| 58 | 3 | 5 | 2 | 1 |
| 67 | 4 | 3 | 4 | 1 |
| 93 | 3 | 6 | 3 | 1 |
| 137 | 4 | 7 | 2 | 1 |
| 157 | 5 | 5 | 4 | 1 |
| 211 | 3 | 10 | 3 | 1 |
| 212 | 4 | 8 | 3 | 2 |
| 261 | 3 | 12 | 2 | 1 |
| 277 | 4 | 9 | 4 | 1 |

At zero substitution gives the old scores and prices. The counts
show that these give every old vector except for the second choice
at 212, with the last two entries merged into $2/h$ at zero.
Each record must retain all old demands. For this second choice
replace the merged entry by $a_2/h$. In all cases the tight products
are exactly those within the main clique, from it to the $h$ group,
and from the $h$ group to the last group. The other old products
are nonintegral, so all scores persist for small shifts.

Write $A,H,L$ for the three group sums. Use total edge weights
$(A-H+L)/2,H-L,L$ respectively on these three edge sets, distributed
uniformly within each. All totals are strictly positive at zero by
the table and remain so near zero. The same AM–GM argument gives
uniqueness for the record. At 212 the merged last entry costs strictly
more since $`a_2>2`$.

## 4. Reproducing the finite checks

From this directory run

~~~powershell
python -B infinitesimal_small.py
~~~

The [checker](infinitesimal_small.py) reads the old plateaus using
[prices.py](../../../lab/math_ai/theory/prices.py). For each nonintegral
lattice plateau it partitions $p$ once, retaining scores at least the
left endpoint. A remaining numerator sum $u$ can add at most
$`[u(p-u)+\binom u2]/d`$ by dropping floors and using
$\sum z_i^2\ge u$ on the remaining entries. Exact score counts
match the [old counts](../../../lab/math_ai/theory/counts.py) separately
at every target. This accounts for 732 old vectors, with counts
$486,205,40,1$ for $d=2,3,5,6$. For each target the checker verifies
the clique inequalities for every longest vector and the indicated
choice of one witness. The numbers of targets with one, two or three
longest vectors are $147,13,3$ respectively. No larger tie occurs
on these lattices.
