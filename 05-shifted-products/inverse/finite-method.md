# Exact minimization at any finite target

Fix an integer $M\ge1$ and $`0\le c<1`$. In normalized coordinates set
$a_j=(j-c)/(1-c)$ for $j\ge1$ and $f(v)=\lfloor(1-c)v+c\rfloor$.
Let $T_c(M)$ be the minimum sum for a score **at least** $M$. The
original minimum is $`\sqrt{1-c}\,T_c(M)`$.

**Theorem.** Every minimizer, modulo permutation and zeros, is among a finite list depending only on $M$ and $c$. At most $M+1$ positive coordinates are needed, and each coordinate squared is a rational function of $c$ chosen from a finite set. At rational $c$ all comparisons can be made exactly.

This gives a direct proof of finiteness without any classification. Its enumeration can be very large. For computation use the [all-target formula](all-targets.md) and the exact [forward](../forward/shifted.py) or [inverse](inverse.py) query. The [coordinate theorem](sharp/coordinates.md) gives a sharper length bound and its only exception.

## 1. Locating the right interval

Let a list of sum $T$ score $`B>0`$. Draw two distinct indices in succession, each time choosing with probability proportional to the remaining coordinates. A scoring pair has $`y_i y_j\ge1`$, hence $`y_i+y_j\ge2`$. Its probability in either order combined is

```math
\frac{y_i y_j}{T}\left(\frac1{T-y_i}+\frac1{T-y_j}\right)
\ge\frac{2y_i y_j}{T(T-1)}\ge\frac{2f(y_i y_j)}{T(T-1)} .
```

Summing gives $2B\le T(T-1)$. Equality for positive score forces all positive entries to equal one. Indeed each scoring pair must have equal endpoints and sum two, and a positive pair with score zero would waste positive probability.

Consequently $`C(k)<M\le C(k+1)`$ implies $`k<T_c(M)\le k+1`$, where $C(k)=k(k-1)/2$. The upper bound uses $k+1$ ones. Conversely, at a fixed sum bound $S$ one need only check $1\le M\le\lfloor S(S-1)/2\rfloor$ if $S\ge2$. For $`S<2`$ the answer is zero. Feasibility is monotone in $M$, so binary search suffices.

## 2. Finite records

Sort the coordinates in descending order. Their pair scores in the strict upper triangle decrease weakly along every row and column. If the total exceeds $M$, subtract one at a time from a positive entry with no positive entry to its right or below in the same column. A maximal cell of the positive support always works. Stop at total $M$ and delete trailing zero vertices.

This gives a demand record $m_{ij}$ of total $M$. Every retained vertex except the first has a positive demand to the first, proving the $M+1$ bound for the record. Every minimizer has the same bound, since discarded positive vertices would allow a smaller sum. Conversely, any list satisfying

```math
y_i y_j\ge a_{m_{ij}}\quad (m_{ij}\gt 0)
```

scores at least $M$. Search the finitely many such records, with no ordering constraints on the variables in each minimization. Extra scores on pairs are allowed. Requiring total score exactly $M$ at this step could discard all minimizers. See [the exact-score distinction](tailopt/exact-targets.md).

## 3. Solving a record by trees and one extra edge

For a given record take a large feasible constant list and restrict to its sum sublevel set. It is compact, with all coordinates bounded away from zero because every vertex has a neighbor. In $`v_i=\log y_i`$ the constraints are affine lower bounds on $`v_i+v_j`$, and $`\sum_i e^{v_i}`$ is strictly convex. The minimizer is unique. Strict feasibility gives nonnegative multipliers on tight edges with

```math
\sum_{j:\,ij\ \mathrm{tight}}\lambda_{ij}=y_i .
```

Equivalently, the normal to the objective at the minimum belongs to the cone of the inward constraint normals. Every vertex is incident to a tight edge.

Enumerate possible spanning trees of the connected components of the tight graph, with no isolated vertices. In a tree choose a root, give it value $t$, and propagate the equations $`y_i y_j=a_{m_{ij}}`$. With $r_{\rm root}=1$ each child gets coefficient $`r_j=a_{m_{ij}}/r_i`$. The values are $r_i t$ on the even levels and $r_i/t$ on the odd levels.

* If the tight component is bipartite, summing the multiplier equations on each side gives the same total. Therefore $`t^2=\sum_{\rm odd}r_i/\sum_{\rm even}r_i`$.
* Otherwise there is a tight edge within one parity class. Try each such edge. On the even side it gives $`t^2=a_{m_{ij}}/(r_i r_j)`$, and on the odd side it gives $`t^2=r_i r_j/a_{m_{ij}}`$.

After combining the components, check **every** demand, including edges between components. Keep the feasible vectors of smallest sum. This list contains every minimizer by the argument above. There is no need to verify multipliers for spurious feasible vectors, since feasibility alone prevents their sums from falling below the minimum.

## 4. Exact arithmetic and variation in the shift

At rational $c$ all coordinate squares are rational. To compare two sums, group radicals whose ratios are rational, using a perfect-square test on the ratio of their squares. A difference is zero exactly when the signed coefficients in every group vanish. Indeed distinct squarefree positive integers have linearly independent square roots over the rationals. To see this, adjoin the square roots of the finitely many primes involved one at a time. If the next prime already had a square root in the field, that root would be an eigenvector for every independent sign change, hence a rational multiple of one existing squarefree monomial. Squaring contradicts the prime exponents. This induction also proves the independence of the sign changes and the monomial basis. In the nonzero case, enclosing the radicals between consecutive multiples of $2^{-p}$ by integer square roots eventually separates the sums.

For fixed $M$, feasibility of each candidate and comparisons of costs are polynomial sign conditions after a finite number of sign checks and squarings. Thus the minimum has only finitely many analytic pieces on $`0<c<1`$. Identical costs on a whole interval are possible. Continuity follows independently from

```math
T_c(M)\le T_{c'}(M)\le
\sqrt{\frac{1-c}{1-c'}}\,T_c(M)\qquad (c\le c'\lt 1).
```

The left inequality is monotonicity of the normalized thresholds. The right follows by scaling a feasible list, since $`a_j(c')/a_j(c)\le(1-c)/(1-c')`$. The [seven-row theorem](seven-rows.md) replaces this finite but potentially enormous search by a bounded list for large $M$.
