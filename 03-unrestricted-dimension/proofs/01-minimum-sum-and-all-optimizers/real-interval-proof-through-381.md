# Real interval verification of minimum sums and all optimizers for $1\le M\le381$

**For $1\le M\le381$, the minimum sum function $g$ has 91 plateaus and there are 1,454 exact optimizers in total.** Let $x$ be a nonnegative real vector of arbitrary finite dimension, with $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. Then $g(M)$ is the minimum sum subject to $\Phi(x)\ge M$. Every target admits a solution with $T(x)=g(M)$ and $\Phi(x)=M$. Ignore permutations and zero padding. For $M\le380$ the positive coordinates of each optimizer belong to a single square class. The first target requiring two square classes is $M=381$.

[Look up targets and vectors](../../../reader.html#score/381) · [Statistics by target](../../../04-computations/exact-results-through-381.md) · [Python program](../../../lab/math_ai/theory/verify_unrestricted.py) · [Real interval subdivision](../../../lab/native/ScoreBoxes.cs)

## Verifying one plateau at a time

Consider $59\le M\le66$. It suffices to list every vector satisfying $T(x)\le12$ and $\Phi(x)\ge59$. The proof below gives the complete list of 27 vectors, all with $T(x)=12$, and the maximum of $\Phi(x)$ is 66. Thus $g(M)=12$ for all eight targets. Grouping by $\Phi(x)$ gives the first row of counts below. Summing cumulatively from right to left gives the second.

| Target $M$ | 59 | 60 | 61 | 62 | 63 | 64 | 65 | 66 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Exact optimizer count $N(M)$ | 9 | 9 | 2 | 2 | 2 | 1 | 1 | 1 |
| Optimizers satisfying $\Phi(x)\ge M$ | 27 | 18 | 9 | 7 | 5 | 3 | 2 | 1 |

The inputs for each plateau are its left endpoint $M$, a candidate minimum sum $U$ and a proposed right endpoint. The program `ScoreBoxes.cs` covers the continuous range using squared coordinates and outputs bounds on each floored product. The program `verify_unrestricted.py` resolves each table of bounds and recovers the original vectors from merged solutions. The maximum of $\Phi(x)$ and the counts are computed. The input right endpoint is used only for a final check.

Remove zeros and repeatedly merge two entries whose product is less than 1. This cannot decrease $\Phi(x)$. When merging stops, all pairwise products are at least 1. Write $n$ for the remaining number of entries. By the arithmetic–geometric mean inequality on each pair and a lower bound on the sum of squares,

```math
2\le n\le U,\qquad 2nM\le(n-1)U^2 .
```

It suffices to enumerate merged vectors satisfying $T(x)=U$ and $\Phi(x)\ge M$. A feasible vector with $T(x)<U$ could be merged and the difference distributed arbitrarily between two positive coordinates. This would give infinitely many feasible vectors of sum $U$, contradicting the finite list obtained. Alternatively, scale a vector of sum below $U$ proportionally to sum $U$. For every single-radical equality vector, the program verifies that each coordinate is incident to strictly more than $\Phi(x)-M$ edges with integral product. Thus slightly reducing any coordinate gives $\Phi(x)<M$, as does scaling down proportionally.

## Step 1. Covering real values with intervals for the squares

For the detailed loss formula and endpoint conventions see Section 4 of the [proof for M = 213,381](uniqueness-at-213-and-381.md). Here we explain how the method applies to every plateau.

- Let $S=10^5$, $H=S^2$, $c=\lfloor HU^2\rfloor$ and $q=c-2HM$. The inequality for the number of entries gives $n(q+1)>c+1$, so it is safe to start checking at $\lceil(c+1)/(q+1)\rceil$. We have $\lfloor SU\rfloor=\lfloor\sqrt c\rfloor$.
- First enumerate nondecreasing sequences of integer parts $\lfloor x_i^2\rfloor$. Their sum is at most $\lfloor q/H\rfloor$ and at most one can be zero. Bisect each group of squared coordinates at the midpoint of its interval, allowing any number of its coordinates in the left half. At each step account for the unavoidable flooring losses on edges whose floors are fixed.
- Continue until each group with potentially varying floors occupies an interval of width at most $1/256$ or the relevant floors are fixed. Store lower and upper bounds for each floored product. If $x_i^2\in[a/256,b/256)$ and $x_j^2\in[c'/256,d/256)$, the bounds are $\lfloor\sqrt{ac'}/256\rfloor$ and $\lfloor\sqrt{bd-1}/256\rfloor$. The lower bound can be raised to 1 if smaller. Relabel the coordinates in descending order.
- For $M=213,381$ only [regions (A) and (B)](uniqueness-at-213-and-381.md), respectively, remain. Equality there is checked by hand. Any other unresolved region for these targets signals an error. Interval tables for the other targets proceed to Step 2.

These integer tables enclose the real intervals from outside. Even when a table still admits many continuously varying values, the tests below apply to the whole region.

## Step 2. Excluding an entire interval or forcing equality from lower bounds on floors

Suppose a branch has known bounds $\lfloor x_i x_j\rfloor\ge a_{ij}$ with $a_{ij}$ integral. Equivalently $x_i x_j\ge a_{ij}$. After sorting in descending order, each upper triangular table of floors is nonincreasing along both rows and columns. The two tests below use only lower bounds. Either one, if successful, resolves the entire branch.

**The coordinate sum strictly exceeds $U$.** Choose nonnegative integers $p_{ij}$ with each row sum at most $D$. Applying the arithmetic–geometric mean inequality to each pair gives

```math
D\sum_i x_i\ge
\sum_{i \lt j}(p_{ij}x_i+p_{ji}x_j)
\ge 2\sum_{i \lt j}\left\lfloor\sqrt{a_{ij}p_{ij}p_{ji}}\right\rfloor.
```

If the right side exceeds $DU$, discard the whole region. The program searches iteratively for weights and accepts only inequalities verified by integer row sums and comparisons of squares.

**Forcing equality.** Given a candidate $q_i/\sqrt d$ of sum $U$, first consider only edges with positive integer product whose lower bound is at least $q_iq_j/d$. For each position write $q_i$ tokens on both the left and right. If the two sides admit a perfect matching along these edges, every matched pair satisfies

```math
\frac{x_i}{q_i}+\frac{x_j}{q_j}\ge\frac2{\sqrt d}.
```

Adding gives exactly $2\sum_i x_i$ on the left and $2U$ on the right. Feasibility also requires $\sum_i x_i\le U$. Thus every pair attains equality and all $x_i=q_i/\sqrt d$. For rational numerators, scale them together and multiply the radicand in the denominator by the square of the scale factor. The candidate search tries only finitely many denominators. If a matching fails to prove equality, we must continue branching or report an unresolved case. Failure alone cannot exclude the region.

**Further branching.** If the upper bounds sum to just $M+h$, then the total shortfall of the floors from their upper bounds is at most $h$. If one cell decreases, every cell southeast of it must be no larger. Compute the minimum loss from this change. If it exceeds $h$, raise the lower bound of that cell. Once the bounds suffice, finish with either test above. Otherwise choose a cell, branch into values at most $v$ or at least $v+1$, and propagate the constraints southeast or northwest, respectively. These branches cover all possibilities. Identical lower-bound tables can reuse a single test.

## Step 3. Recovering all solutions before merging

Within a plateau every intermediate vector obtained by reversing merges still satisfies $T(x)=g(M)$ and $\Phi(x)\ge M$. Each positive coordinate must have a neighbor with which its product is a positive integer. Otherwise a slight reduction would preserve feasibility and contradict optimality. Split a merged entry $w/\sqrt d$ into $u/\sqrt d,v/\sqrt d$ with $u\le v,\ uv<d$. Their mutual contribution is zero, so the smaller entry must have some external numerator $z$ satisfying

```math
u=dh/z,\qquad h\in\mathbb Z,\quad 1\le h\le wz/(2d).
```

Enumerate entries and neighbors, set $v=w-u$ and recompute $\Phi(x)$. Retain vectors with $\Phi(x)\ge M$ and continue splitting, removing duplicates. New rational numerators are allowed, as are decreases in $\Phi(x)$. For instance, $(6,6,4,4,4)/\sqrt{12}$ has objective 18. Splitting one 6 into two threes preserves the sum $4\sqrt3$ but reduces the objective to 17. Keeping only splits that preserve the objective would miss this solution. Each positive coordinate is at least $1/U$, so recursion terminates. The solution at $M=381$ involves two radicals, and reverse splits have been ruled out separately by hand.

## Verification results

| Object | Count |
|---|---:|
| Plateaus for $1\le M\le381$ | 91 |
| Initial combinations of square intervals | 38,589,958 |
| Interval nodes visited | 434,285,315 |
| Distinct region tables submitted to the integer tests | 101,890 |
| Intervals transferred to hand verification at $M=213,381$ | 713, 200 respectively |
| Total merged solutions across plateaus | 1,027 |
| Total exact optimizers after reverse splitting | 1,454 |
| Unresolved regions | 0 |

For $1\le M\le380$ there are 1,453 exact optimizers, the positive coordinates of each lying in a single square class. Every optimizer is exact for some target on its own plateau, so this also holds for all optimizers. At $M=381$ the unique optimizer involves two square classes. Thus 381 is both the first target admitting an optimizer with mixed square classes and the first requiring them. The counts 713 and 200 refer to intervals checked by hand. Each target has only one optimizer.

Open PowerShell 7 at the project root and paste one of the lines below. The first checks only the complete plateaus containing the four targets. The second checks them all. Python 3.10 or later is required, and all computations run in memory. If a check fails, record the target and the first error message.

~~~powershell
python -B lab/math_ai/theory/verify_unrestricted.py 59 213 216 381 --vectors
python -B lab/math_ai/theory/verify_unrestricted.py
~~~

[Unified formula](../../01-minimum-sum/minimum-sum-formula.md) · [Proofs for the corresponding critical values](five-critical-values.md)
