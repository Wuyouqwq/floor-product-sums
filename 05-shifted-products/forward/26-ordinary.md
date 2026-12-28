# XXVI D. Ordinary columns for every maximizing graph

Use the normalization of [Part II](02-transition.md). Take a
sequence with $k\to\infty$, $`c>0`$, $ck=O(1)$. Delete isolated
vertices and minimize mass **separately for each maximizing score
graph**, as in [Part III A](03-graphs.md). Suppose the limiting
mass measure is concentrated at $\sqrt d$, where
$`d\in\{2,3,5,6,7\}`$. Write $z=z_d$, $\delta=c/(1-c)$ and
$a_b=b+(b-1)\delta$ for $`b>0`$, with $a_0=0$.
The pure-support argument of Part II, Section 2 uses only
demand-preserving perturbations and gives $m\sim k/\sqrt d$
exact copies of $z$. Remove all of them and call the remaining
$N$ vertices the tail. Write
```math
t_i=zy_i=b_i+e_i,\quad b_i=f(zy_i),\quad S=\sum b_i,\quad
E=\sum e_i,\quad P=dm+S,\quad
\frac{d(k+u)}z=p+v,\quad p\in\mathbb Z,\quad 0\le v\lt 1 .
```

**Theorem.** On the ordinary branch $P=p$, eventually the following
upper bounds hold, including every vertex of label zero.

| $d$ | 2 | 3 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|
| $N$ | 34 | 28 | 28 | 33 | 37 |
| $\max b_i$ | 15 | 17 | 23 | 28 | 33 |

The argument below needs just $m\ge2$, score at least $H_d(p)$,
a minimum for a maximizing graph, $P=p$ and $E\le1.001$.
[Part XXVI A](26-graphs.md) verifies these hypotheses quantitatively.
The bound is a sufficient cutoff, with no assertion of sharpness.
In particular no unbounded family of distinct tail graphs occurs
at an ordinary column. Only the number of copies in the main clique
can grow.

## 1. Counting the multiples of the main label

Suppose $`N>0`$ and let $`M=\max_i t_i`$. Throughout put $`E_*=1.001`$.
The exact budget inequality on this branch is
```math
E-\frac{d-1}{d}\delta S
\le \frac{a_d}{d}v \lt  1+\frac{d-1}{d}\delta .                 \tag{1}
```
Since $S=o(k)$, this gives $`E\le E_*`$ eventually. Write $q_{ij}$
for the pair scores on the tail, and $l$ for the number of labels
not divisible by $d$. Set
```math
\tau=\min\{d(1-E_*/2),\, d-(2-\mathbf1_{d=2})E_*\},
\qquad n_4=\mathbf1_{d=2}\#\{i:b_i=4\}.
```
We first prove
```math
N\le l+n_4+1+E_* M/\tau .                  \tag{2}
```

Call a vertex large in error if $e_i M\ge\tau$. Every zero
label is in this set. Indeed it has no main neighbor, so some
tail edge of positive score requires $e_i M\ge z^2$.

Consider a vertex of label $b_i=rd$, $r\ge2$. Replacing it by
$r$ copies of $z$ is affordable, since
$`a_{rd}=r a_d+(r-1)\delta`$. The main interactions are unchanged.
The new internal score is $d\binom r2$, and the new score
against a tail vertex $j$ is $r b_j$. Maximality gives
```math
G=\sum_{j\ne i}(q_{ij}-r b_j)_+\ge d\binom r2 .
```
Equality here is allowed because the replacement changes the graph.
On each positive term $`q_{ij}-r b_j\le r e_j+e_i M/d`$, using
$`q_{ij}\le t_i t_j/d`$. At most $G$ terms are positive. Hence
```math
e_i M\ge d(1-r E_*/G)\ge d-2E_* /(r-1).
```
This forces a large error except possibly for $d=r=2$.

It remains to count vertices of label $d$ with $`e_i M<\tau`$.
They are strictly above $z$. They have no tight edge to a main
copy, and any tight positive edge to a tail vertex $j$ must
score at least $b_j+1$, since $`y_i y_j>zy_j\ge a_{b_j}`$.
Consequently
```math
e_j\gt 1-\tau/d=:\eta\ge E_*/2.
```
There is at most one such $j$ in the entire tail. It is outside
the group being counted since members have $`e_i<\tau/d<1/2`$.
If the group is nonempty, the neighbor must exist. Otherwise
slightly shrinking the group saves mass. Shrink the whole group
and inflate that neighbor by the reciprocal factor. Every tight
demand persists and all strict inequalities persist for a small
change. Graphwise minimality bounds the group's mass by the
neighbor's mass, hence its size by $M/d$. The large-error set
then has at most $`1+(E_*-\eta)M/\tau`$ vertices. Since
$\eta\ge\tau/d$, this proves (2). If the group is empty the
direct error bound suffices.

## 2. The potential tie at label four over the second root

For $d=2$ we claim
```math
n_4\le 2+\max\{M/2,\ 3E_*/4+l/2\}.              \tag{3}
```
If any such vertex exists, choose one of least error $e\ge3\delta$.
The preceding replacement requires at least two positive units
of surplus. Choose a set $J$ of at most two partners with demands
$`q_{ij}\ge2b_j+g_j`$, taking $g_j\ge1$ integral and
$`\sum_{j\in J}g_j=2`$.
The exact shifted thresholds give
```math
(4+e)t_j\ge(2+\delta)a_{2b_j+g_j}
\ge 4b_j+2g_j+(6b_j+3g_j-2)\delta .
```
With $`T_J=\sum_{j\in J}t_j`$ this yields
```math
\sum_{j\in J}(e_j-\delta b_j/2)
\ge 1+\delta/2+\delta\sum_{j\in J}b_j-eT_J/4 .
```
Outside $J$, every label four contributes at least
$`q=e-2\delta\ge\delta>0`$ to the left side of (1).
The other labels contribute nonnegatively except possibly label
one, of which there are at most $l$, each costing at most
$\delta/2$ in this inequality. By (1),
```math
n_4-2 \lt  T_J/4+\frac{\delta}{q}
             \left(T_J/2-\sum_{j\in J} b_j+l/2\right).
```
Take the larger of the values at $\delta/q=0,1$. The first is
at most $M/2$ and the second is at most $`3E_*/4+l/2`$, proving
(3). Keeping the positive shift in this step resolves the tie
even along sequences with $ck\to0$.

## 3. Pair losses and a numerical cutoff

Write $`L=\sum_{i<j}(t_i t_j/d-q_{ij})\ge0`$ on the tail.
The ordinary score $H_d(p)$ is affordable. Subtract the main
and cross scores from this comparison to obtain
$`\sum_{i<j}q_{ij}\ge H_d(S)\ge(S^2-dS)/(2d)`$. Thus
```math
\sum b_i^2+2dL\le(d+2E_*)S+E_*^2.                  \tag{4}
```
Let $`S_*`$ be the sum of the $l$ labels not divisible by $d$.
For each pair of these labels put
$`r=b_i b_j\bmod d`$, $`X_{ij}=t_i t_j-b_i b_j`$. Then
```math
t_i t_j-dq_{ij}\ \ge\ \min(r,d-r)-X_{ij}.
```
Indeed exceeding the integer score $`\lfloor b_i b_j/d\rfloor`$
requires $X_{ij}\ge d-r$, and otherwise the loss is at least $r$.

For prime $d$ use weight 1 on all these ordered pairs including
the diagonal. For $d=6$, use weight 2 within each of the residue
groups $`\{2,4\}`$ and $`\{3\}`$, zero between these groups, and 1
otherwise. These weights are bounded by $\min(r,d-r)$ and sum to
at least $l^2$, since the change from constant weight 1 is the
square of the difference of the two group sizes. The diagonal
costs at most $c_0 l$, where $`c_0=1+\mathbf1_{d=6}`$. Hence
```math
2dL\ge l^2-c_0 l-2E_* S_*-E_*^2 .
```
Set $`g=d/2+E_*`$, $`G=g+E_*`$, $h=(c_0+G^2-g^2)/2$ and
$`F=h^2+2E_*^2`$. Complete squares in (4), centering $b_i$ at
$G$ if $d\nmid b_i$ and at $g$ otherwise. This gives
```math
(M-G-E_*)_+^2+(l-h)^2\le g^2 N+F .            \tag{5}
```

By (2) and (3), $N\le aM+bl+c'$ for at least one of the
following triples.
```math
\begin{array}{c|ccc}
& a & b & c'\\ \hline
d\gt 2 & E_*/\tau & 1 & 1\\
d=2 & E_*/\tau+1/2 & 1 & 3\\
d=2 & E_*/\tau & 3/2 & 3+3E_*/4
\end{array}
```
Thus $N\le U+\sqrt{R(g^2N+F)}$ with
$`U=a(G+E_*)+bh+c'`$ and $R=a^2+b^2$. The following rational
check proves both cutoffs. At the first excluded integer the
quadratic is positive and increasing. Each individual centered
label square is also bounded by $g^2N+F$ in the derivation of (5).

See `ordinary()` in [the rational checks](graph_templates.py).

## 4. A finite graph rule

Choose a tail within the table bounds, its labels $b_i$, and its
integer edge demands $q_{ij}$, omitting isolated vertices of label
zero. It suffices to test $0\le q_{ij}\le165$ since
$`q_{ij}\le(\max b_i+E_*)^2/d`$ in each row. Compute the minimum
$V_c$ of $\sum y_i$ on the tail with
```math
y_i\ge a_{b_i}/z,\qquad y_i y_j\ge a_{q_{ij}} .
```
Use $V_c=0$ for the empty tail. Put $m=(p-S)/d$ and require
$m$ to be a nonnegative integer. Append $m$ twin vertices with
mutual score $d$ and score $b_i$ against tail vertex $i$.
Keep precisely the feasible maximizing graphs, by the two tests
```math
\frac d z V_c-S\le v,\qquad
H_d(p)+\sum_{i\lt j}q_{ij}-H_d(S)=\widehat F_c(k+u).
```
The first test says exactly that the construction fits. The second
precludes any increase of a prescribed score. Conversely our
canonical realization supplies such a tail. For a nonredundant
description omit any candidate whose minimizing tail still has
an entry equal to $z$, and identify permutations.

For completeness, these realizations minimize mass for their
graphs for all sufficiently large $k$. Strict convexity in the
logarithms gives uniqueness, so all the main twins have a common
value $y\ge z$. Their count is $\sim k/\sqrt d$ and the remaining
mass is bounded by the cost of the displayed construction minus
$mz$, hence bounded independently of $k$. If $`y>z`$, lowering all
twins to $z$ and increasing the remaining entries by the factor
$y/z$ saves mass while preserving every demand. Thus $y=z$ and
the tail indeed solves the finite minimum problem above.
