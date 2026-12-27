# Minimum sums and exact optimizers for $1\le M\le30$

Let $x$ have any finite number of nonnegative real entries and put $T(x)=\sum_i x_i$, $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$, and $g(M)=\min_{\Phi(x)\ge M}T(x)$. For $1\le M\le30$ there is always an exact optimizer, satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Here we prove minimality using [results for at most six entries](../../02-fixed-dimension/dimensions-5-to-7.md), some of which rely on earlier computer-assisted proofs. An independent [real interval proof covering M ≤ 381](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) enumerates all optimizers without the earlier data.

[Query by target](../../reader.html#score/17) · [Table for M ≤ 381](../../04-computations/exact-results-through-381.md) · [Analysis of M = 31](targets-31-to-36.md)

## Three consecutive targets with minimum sum 7

Seven 1s give objective 21. Taking $(2,2,1,1,1)$ gives $\Phi=19$, while $(2,1,1,1,1,1)$ gives $\Phi=20$. All three vectors satisfy $T=7$.

If $T<7$, the [merging lemma](../../00-problem-and-methods.md) reduces the number of positive entries to at most six without decreasing $\Phi$. The six-dimensional results show that the sum is at least 7 for $M=19,20$. For the triangular number 21 the general lower bound applies directly. Likewise, each proposed minimum for $1\le M\le20$ is at most 7, so the [six-dimensional table of minimum sums](../../02-fixed-dimension/dimensions-5-to-7.md) suffices to exclude vectors of smaller sum.

## Constructing exact optimizers from optimizers for $\Phi\ge M$

When $g(M)$ is an integer, start with all 1s. Merging $j$ entries into one $j$ reduces $\Phi$ by $\binom j2$. Using 2s and 3s suffices for the required deficit, as in the [proof for an integer bound](../../01-bounds/bounds-in-unrestricted-dimension.md). In the range $M\le30$ we must also treat the following five targets with nonintegral minimum sums.

| Target $M$ | Exact optimizer | $g(M)$ |
|---:|---|---|
| 11 | $(3,2,2,1)/\sqrt2$ | $4\sqrt2$ |
| 17 | $(4,3,3,2)/\sqrt3$ | $4\sqrt3$ |
| 23 | $(3,2,2,2,1,1)/\sqrt2$ | $11/\sqrt2$ |
| 24 | $(3,2,2,2,2)/\sqrt2$ | $11/\sqrt2$ |
| 29 | $(3,2,2,2,2,1)/\sqrt2$ | $6\sqrt2$ |

Each row is directly verifiable. For numerators $q_i$ with common denominator $\sqrt D$ we have $\Phi(x)=\sum_{i<j}\lfloor q_iq_j/D\rfloor$. We now exclude feasible vectors of smaller sum.

## Lower bounds for $22\le M\le30$

The [six-dimensional table of minimum sums](../../02-fixed-dimension/dimensions-5-to-7.md) already gives lower bounds for at most six entries. Consider only vectors with at least seven positive entries after merging. Each pair has product at least 1, so any $s\ge2$ positive entries have sum at least $s$. Take their indices as vertices, joining $i,j$ by an edge if $x_ix_j\ge2$.

**$22\le M\le25$.** For $M=22$ the known upper bound is $13/\sqrt3$, and for $M=23,24,25$ it is $11/\sqrt2$. Suppose the sum is strictly below the corresponding bound. At most seven positive entries remain after merging. Seven entries give only 21 pairs, so there must be at least one edge. The sum is therefore at least $5+2\sqrt2>11/\sqrt2$.

**$26\le M\le28$.** If $T<8$, the seven entries admit neither a product of at least 3 nor two disjoint edges, since these would force sums of at least $5+2\sqrt3$ and $3+4\sqrt2$ respectively. To have $\Phi\ge26$ we need at least five edges. Distinct pairwise intersecting edges without a common vertex can only form a triangle. Thus all edges share a vertex. Denote its entry by $a$. The other six sum to at least 6, so $a<2$. Choose any five entries whose products with $a$ are at least 2. Denote the least by $b\ge2/a>1$. The remaining entry has product at least 1 with this least entry, so it is at least $1/b$. Hence

```math
T\ge a+5b+1/b\ge 3a/2+10/a\ge8.
```

Here $5b+1/b$ increases for $b>1$, while $3a/2+10/a$ decreases for $0<a\le2$.

**$29\le M\le30$.** If $T<6\sqrt2$, at most eight positive entries remain. With eight there must be an edge, so $T\ge6+2\sqrt2$. With seven, a pair of product at least 4 implies $T\ge5+4$. Two disjoint edges imply $T\ge3+4\sqrt2$. Two edges sharing a vertex and both of product at least 3 imply $T\ge4+2\sqrt6$, since their common entry $a$ and its two neighbors sum to at least $a+6/a$. Each of these lower bounds exceeds $6\sqrt2$. Hence at most six edges are present, at most one with product reaching 3, so $\Phi\le21+6+1=28$.

## Why counting requires reversing the merges

Use the [complete classification for at most six entries](../../02-fixed-dimension/dimensions-5-to-7.md) and the lower bounds above. On each maximal interval of constancy (plateau) of $g$, take the left endpoint as target, initially allowing $\Phi>M$. For more than six positive entries after merging, we need add only seven 1s, eight 1s, and a 2 with six 1s. The first two arise from equality in the sum bound. For the last, extend the proof for $26\le M\le28$ to $T=8$. A pair of product at least 3 or two disjoint edges would still force $T>8$. Thus $a\le2$ and $b\ge1$, and the same monotonicity holds at the endpoints. Equality forces $a=2$ and six remaining entries all equal to 1. For $22\le M\le25$ and $29\le M\le30$ the respective lower bounds for seven or eight entries above strictly exceed the proposed minima.

None of the three additional vectors admits further splitting. Splitting a 1 among seven or eight 1s loses every contribution involving that 1. In the vector with one 2 and six 1s, splitting a 1 decreases $\Phi$ by at least 5. When splitting the 2, only $1+1$ preserves all contributions with the six 1s. But the two new entries have product 1, whereas reversing a merge requires a product strictly below 1.

To split an entry $p$ into $a+b$, require $0<a\le b$ and $ab<1$. If the result is still optimal, each of $a,b$ must have a positive integer product with some remaining entry. Otherwise we could slightly decrease the corresponding entry without changing $\Phi$. Hence for each remaining entry $z$ we need test only $a=j/z$ with integer $1\le j\le pz/2$, then check $b$. Since all solutions with at most six entries are known, we need continue only from those with exactly six positive entries.

| Left endpoint | Optimizers with exactly six positive entries | Values of $\Phi$ after splits satisfying the necessary conditions |
|---:|---:|---|
| 13 | 1 | None |
| 17 | 2 | 13, 15, 15 |
| 19 | 1 | 16 |
| 23 | 2 | 19, 20, 24 |
| 26 | 1 | 22, 23 |
| 29 | 2 | 25, 27, 30 |

No other plateau has an optimizer with exactly six positive entries. For each original vector identify duplicate splits by the entry split and the smaller resulting part. This gives 12 splits, only two of which yield new vectors with $\Phi$ still at least the left endpoint. Divide all numerators below by $\sqrt2$. Superscripts indicate multiplicities.

| Original vector | New vector | $\Phi$ before and after splitting |
|---|---|---|
| $(2^5,1)$ | $(2^4,1^3)$ | $25\to24$ |
| $(2^6)$ | $(2^5,1^2)$ | $30\to30$ |

Both new vectors use only numerators 1 and 2. Splitting a 1 loses all contributions from its pairs with 2s. Splitting a 2 necessarily loses all contributions from its pairs with 1s, and the split $1+1$ loses only these. After further splitting, $\Phi$ is at most 21 and 28 respectively. Thus 24 and 30 each gain one exact optimizer. The computational check used the complete six-entry graph enumeration in the [lab archive](../../lab/README.md) and the equal-sum partition records for $1\le M\le100$. The latter provide constructions only and do not exhaust arbitrary real vectors.

Thus for at most six entries, $M=24,30$ each have one exact optimizer. Without the restriction, each has two. Merging suffices to prove minimality, but exact counting must account for every way of reversing a merge.

## Which targets have multiple exact optimizers?

| Number $N(M)$ of exact optimizers | Corresponding $M\in[1,30]$ |
|---:|---|
| 4 | 17, 18 |
| 2 | 2, 7, 12, 22, 23, 24, 30 |
| 1 | The remaining 21 targets |

[Eight vectors for M = 17,18 and the unboundedness of counts](../02-counts-and-inverse-questions/counting-exact-optimizers.md) · [Direct proof of uniqueness at M = 8](../04-structure/positive-coordinate-values.md) · [Project home](../../README.md)
