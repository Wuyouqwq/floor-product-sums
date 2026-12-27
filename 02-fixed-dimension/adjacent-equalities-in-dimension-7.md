# Adjacent equalities of minimum sums and equality conditions in dimension seven

**In dimension seven, $g_7(83)=g_7(84)=14$.** At sum 14, only the vector of seven twos has sum of floored pairwise products 84. To obtain 83, keep five twos and replace the other two with $3/2,5/2$ or $1,3$. Their contribution with the remaining five entries is unchanged, while the floor of their mutual product falls from 4 to 3. We prove below that these are precisely the two exact optimizers at 83. Including the vector of seven twos gives three optimizers in all.

## Results

Take a nonnegative vector $y$ of at most seven entries, padded with zeros to length seven. Write $s=T(y)=\sum_i y_i$ and $K=\Phi(y)=\sum_{i<j}\lfloor y_i y_j\rfloor$. For a positive integer target $M$, $g_7(M)$ is the minimum sum subject to $K\ge M$. A feasible vector attaining the minimum is an optimizer. It is exact if its sum of floored pairwise products equals the target.

**Theorem.** If $K\equiv2\pmod3$, then
```math
\boxed{\quad 3s^2\ge 7(K+1).\quad}
```
Equality holds precisely when there exist positive integers $m,h$ with $h^2\le m$ such that the seven entries are, up to permutation,
```math
\left(\sqrt m,\sqrt m,\sqrt m,\sqrt m,\sqrt m,\,
\frac{m-h}{\sqrt m},\,\frac{m+h}{\sqrt m}\right).
```
In this case $K=21m-1$. For instance, when $m=h=1$ one entry is zero, as our convention allows.

**Corollary.** For every positive integer $m$,
```math
g_7(21m-1)=g_7(21m)=7\sqrt m.
```
Up to permutation and zero padding, targets $21m-1$ and $21m$ have $\lfloor\sqrt m\rfloor$ and 1 exact optimizers, respectively. Under the constraint $K\ge21m-1$ both types are optimal and their counts add.

**Proof of the corollary.** For $K=21m-1$ the theorem gives $s^2\ge49m$. For $K\ge21m$ use the continuous upper bound
```math
K\le\sum_{i \lt j}y_i y_j
=\frac{s^2-\sum_i y_i^2}{2}\le\frac{3s^2}{7}.
```
With $s\le7\sqrt m$ and $K\ge21m$ the only possibility is $K=21m$ with all seven entries equal. Conversely, seven copies of $\sqrt m$ give $K=21m$, and every admissible $h$ in the theorem gives $K=21m-1$. Different $h$ yield different largest entries, so there is no double counting.

Thus infinitely many targets $M$ in the class $M\equiv2\pmod3$ satisfy $g_7(M)=g_7(M+1)$. Together with [strict increase in residue classes 0 and 1](when-dimension-matters.md), this shows that at sufficiently large targets every plateau (maximal interval of constancy) of $g_7$ contains at most two integers, and infinitely many contain exactly two.

## Step 1. From the continuous bound to a four-point condition

Write $a_{ij}=\lfloor y_i y_j\rfloor$ for the edge weights and $E=\sum_{i<j}(y_i y_j-a_{ij})$ for the sum of fractional parts. Set $\mu=s/7$ and $V=\sum_i(y_i-\mu)^2$. The gap between the continuous upper bound and $K$ is
```math
\frac{3s^2}{7}-K=E+\frac{V}{2}.
```

Assume $K\equiv2\pmod3$ throughout. If $E+V/2>1$, the theorem's inequality is already strict. It remains to consider $E+V/2\le1$, where we shall prove that only equality is possible.

Choose four distinct positions and compare two pairings. Before flooring we have $(y_i y_j+y_k y_l)-(y_i y_k+y_j y_l)=(y_i-y_l)(y_j-y_k)$, with absolute difference bounded by
```math
\left|(y_i-y_l)(y_j-y_k)\right|
\le\frac{(y_i-y_l)^2+(y_j-y_k)^2}{2}\le V.
```
When flooring, the four distinct edges have total fractional part at most $E$. Hence the absolute difference between the two pairing weights is at most $V+E\le2-E$.

An absolute difference of 2 would require $E=0,V=2$ and equality at every step above. Then $|y_i-y_l|=|y_j-y_k|$, the two pairs are each symmetric about $\mu$ and the other three entries all equal $\mu$. Thus the four entries consist of two copies each of $\mu+1/\sqrt2$ and $\mu-1/\sqrt2$. Since $E=0$, both $\mu^2$ and $\mu^2-1/2$ would have to be integers, a contradiction.

We obtain the **four-point condition**. Among the three pairings of any four distinct indices, any two sums of edge weights differ by at most 1. Adding a common constant to all edges incident to one vertex leaves all pairing differences unchanged.

## Step 2. Decomposing edge weights into vertex contributions and six binary parameters

First we prove a graph lemma. Suppose no four vertices admit one pairing consisting of two edges and another consisting of two nonedges. Then the vertices can be ordered so that each new vertex is adjacent to **all or none of its predecessors**.

**Proof.** Choose the last vertex recursively. If there is an isolated vertex, take it. Otherwise choose a vertex $x$ of maximum degree. If $x$ is not adjacent to $y$, take a neighbor $z$ of $y$. For every neighbor $w\ne z$ of $x$, $w$ must be adjacent to $z$. Otherwise $xw,yz$ would both be edges while $xy,wz$ were both nonedges. If $z$ is not adjacent to $x$, then $z$ is adjacent to every neighbor of $x$ and also to $y$. If they are adjacent, replacing $z$ by $x$ in the neighborhood of $x$ and adjoining $y$ still yields a subset of the neighborhood of $z$. Both cases contradict maximality of the degree of $x$. Thus $x$ is adjacent to every other vertex. Deleting the chosen vertex preserves the hypothesis.

Using the lemma, decompose the integer edge weights as
```math
a_{ij}=p_i+p_j+b_{ij},\qquad 2p_i\in\mathbb Z,\qquad b_{ij}\in\{0,1\}.
```

1. Use the seventh vertex as reference. On edges among the first six put $c_{ij}=a_{ij}-a_{i7}-a_{j7}$. The difference $c_{ij}-c_{ik}=(a_{ij}+a_{k7})-(a_{ik}+a_{j7})$ between two entries in a row is a four-point pairing difference, hence has magnitude at most 1. Two disjoint edges can be compared through an edge meeting both, so the range of all $c_{ij}$ has width at most 2.
2. Let $t=1+\min c_{ij}$ and initially set $q_i=a_{i7}+t/2$ for $i\le6$ and $q_7=-t/2$. The residuals $a_{ij}-q_i-q_j$ equal $`c_{ij}-t\in\{-1,0,1\}`$ among the first six vertices and vanish on edges to the seventh. Since entries in a row differ by at most 1, no vertex can meet both a negative and a positive edge.
3. Form the graph of edges with residual $-1$. Replacing two negative edges on four vertices by two nonnegative edges on the same vertices would violate the four-point condition. Order the vertices by the lemma. Mark each vertex adjacent to all its predecessors, leaving the first unmarked. Every negative edge has at least one marked endpoint, any two marked vertices form a negative edge, and no marked vertex meets a positive edge.
4. For each marked vertex add 1 to every incident residual. Edges with both endpoints marked receive two increments and go from $-1$ to 1. Edges with exactly one endpoint marked go from $-1$ or 0 to 0 or 1. All remaining edges were already 0 or 1. Decreasing $q_i$ by 1 at marked vertices gives $p_i$ and the desired decomposition.

Finally form the graph of edges with $b_{ij}=1$. The four-point condition still holds. Apply the lemma again to order all seven vertices. Denote by $b_i$ the common value on edges from vertex $i+1$ to its $i$ predecessors. Count the edges $k=\sum_{i<j}b_{ij}$ by the later endpoint. Each $p_i$ also occurs exactly six times, so
```math
k=\sum_{i=1}^6 i b_i,\qquad K-k=3\sum_i (2p_i),\qquad k\equiv K\equiv2\pmod3.
```
Relabeling permutes the original seven numbers as well. This order need not be increasing.

## Step 3. Improving the bound with weighted sums of products

Assign nonnegative weights to the 21 edges so that flooring cannot increase the weighted sum. Require weighted degree 6 at each vertex, so that the $p_i$ terms cancel on subtracting the original edge sum. We also require the weighted sum of products to remain at most $3s^2/7$.

Take seven planar unit vectors $z_i$ with $\sum_i z_i=0$. Set
```math
w_{ij}=\frac67(1-z_i\cdot z_j).
```
The weights are nonnegative and $\sum_{j\ne i}w_{ij}=6$. Expanding the square gives
```math
\sum_{i \lt j} w_{ij}a_{ij}
\le\sum_{i \lt j}w_{ij} y_i y_j
=\frac37\left(s^2-\left\|\sum_i y_i z_i\right\|^2\right)
\le\frac{3s^2}{7}.
```
Thus it suffices to make the weighted sum of integer edge weights at least $K+1$.

Set $`r_i=\|z_1+\cdots+z_i\|`$ and $r_0=r_7=0$. If consecutive lengths satisfy $|r_{i+1}-r_i|\le1\le r_i+r_{i+1}$, then a planar unit vector can be added to partial sum number $i$ so that the next partial sum has length $r_{i+1}$. Degenerate triangles are allowed. Continuing recursively gives a final vector sum of zero.

Compute the difference made by weighting. Since the total weight at each vertex is unchanged, the $p_i+p_j$ contributions cancel. Also,
```math
2 z_{i+1}\cdot\sum_{j=1}^i z_j=r_{i+1}^2-r_i^2-1.
```
Consequently,
```math
G:=7\left(\sum_{i \lt j}w_{ij}a_{ij}-K\right)
=\sum_{i=1}^6 b_i\left[3(r_i^2+1-r_{i+1}^2)-i\right].
```

Only the two sets of lengths below are needed. The first column gives $r_0,\ldots,r_7$ and the second gives the six coefficients obtained by substitution in the brackets.

| Lengths | Coefficients of $b_1$ through $b_6$ | $G$ |
|---|---|---|
| $0,1,2,1,1,2,1,0$ | $(-7,10,0,-10,7,0)$ | $-7x+10y$ |
| $0,1,1,2,2,1,1,0$ | $(2,-8,0,8,-2,0)$ | $2x-8y$ |

Here $x=b_1-b_5$ and $y=b_2-b_4$. Both belong to $`\{-1,0,1\}`$, and $x-y\equiv k\equiv2\pmod3$ leaves just three possibilities.

- For $(x,y)=(-1,0)$ or $(0,1)$, the first row gives $G=7$ or $10$, respectively.
- For $(x,y)=(1,-1)$, the second row gives $G=10$.

We can always achieve $G\ge7$. Hence $K+1\le\sum w_{ij}a_{ij}\le3s^2/7$, proving the inequality.

## Step 4. Classifying all equality cases

In an equality case $G$ cannot exceed 7, leaving only $(x,y)=(-1,0)$, i.e. $b_1=0,b_5=1,b_2=b_4$.

If $b_3=1,b_2=0$, increase $r_3$ in the first row from 1 to 2. Consecutive lengths still satisfy the triangle inequalities and $G$ increases by $9(b_3-b_2)=9$. If $b_3=0,b_4=1$, instead increase $r_4$ from 1 to 2, raising $G$ by $9(b_4-b_3)=9$. Both cases contradict equality, so $b_2=b_3=b_4$.

We can now adjust $p_i$ once more to leave just one exceptional edge in the weight matrix,
```math
a_{ij}=\begin{cases}
p_i+p_j-1 & \text{on the exceptional edge }uv,\\[0pt]
p_i+p_j & \text{on every other edge}.
\end{cases}
```
Specifically, when the first five bits are $00001$, add 1 to $p_6$ and $b_6$ to $p_7$. Only the edge between vertices 6 and 7 needs a subtraction of 1. When the first five bits are $01111$, add $1/2$ to each of the first six $p_i$ and $b_6-1/2$ to $p_7$. Only the edge between vertices 1 and 2 needs a subtraction of 1.

Hereafter $p_i$ denotes the adjusted values. Let $X$ be the set of five vertices outside the exceptional edge. To recover the original vector, assign weight 0 to that edge, 4 to edges with exactly one endpoint in $X$ and 3 to edges within $X$. Write $W_{ij}$ for these weights. Every vertex has weighted degree 20. Since $K+1=6\sum p_i=3s^2/7$, we have
```math
\sum_{i \lt j}W_{ij}a_{ij}=20\sum_i p_i=70\mu^2.
```

Set $d_i=y_i-\mu$ and $L=\sum_{i\in X}d_i$. The linear terms sum to zero, the quadratic terms across the cut give $-4L^2$ and the internal quadratic terms give $3(L^2-\sum_{i\in X}d_i^2)/2$. Thus
```math
70\mu^2\le\sum_{i \lt j}W_{ij}y_i y_j
=70\mu^2-\frac52L^2-\frac32\sum_{i\in X}d_i^2.
```
This forces all five entries in $X$ to equal $\mu$ and all products on positive-weight edges to be integers. Write the remaining entries as $\mu\pm t$ with $t\ge0$. The internal and crossing products show that $m=\mu^2$ and $h=\mu t$ are integers. Since the seven entries are nonnegative and $K>0$, we have $\mu>0$.

The last pair contributes $\lfloor m-t^2\rfloor$, so $K=21m-\lceil t^2\rceil$. Equality requires $K+1=21m$, equivalent to $0<t^2\le1$, i.e. $1\le h^2\le m$. Conversely, substituting any such integers $m,h$ yields a nonnegative vector attaining equality. This completes the proof.

## Scope and targets still unclassified

Earlier work expressed the seven coordinates as a common baseline plus shifts and checked the sum $K=2,5,\ldots,41$ of the floored products of shifts case by case. The theorem applies directly to seven nonnegative real numbers, covering these cases and all subsequent $K\equiv2\pmod3$. If negative shifts are allowed and some pair has $y_i y_j<0$, then
```math
V/2\ge(y_i-y_j)^2/4\ge-y_i y_j,
\qquad E+V/2\ge-\lfloor y_i y_j\rfloor\ge1.
```
In the absence of negative products, reverse all signs if necessary to reduce to the nonnegative case. The equality classification above concerns only nonnegative vectors.

We have proved that infinitely many $M$ satisfy $g_7(M)=g_7(M+1)$ in dimension seven and listed all optimizers for the family $M=21m-1$. It remains to decide which other targets $M\equiv2\pmod3$ also give adjacent equalities.

[Effects of dimension constraints](when-dimension-matters.md) · [Computations in dimensions five and six](dimensions-5-to-7.md) · [Conjectures and progress](../conjectures-and-results.md) · [Earlier computational records](../lab/historical-data.md)
