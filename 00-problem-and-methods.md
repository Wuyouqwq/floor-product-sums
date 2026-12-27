# The problem and basic methods

Given $n\ge 2$ and $t\ge 0$, let $x_1,\ldots,x_n$ be nonnegative real numbers satisfying

```math
x_1+\cdots+x_n=t.
```

**Estimate the sum of the pairwise products, each rounded down separately.**

```math
\Phi(x)=\sum_{1\le i \lt j\le n}\lfloor x_i x_j\rfloor.
```

We seek the least upper bound $F_n(t)$ and the vectors attaining it. The lower bound $0$ is always attained by $(t,0,\ldots,0)$. Each unordered pair of distinct indices contributes once, even when its two coordinates are equal.

**First compare three vectors of sum 4.** Padding a shorter vector with zeros to obtain four entries leaves $\Phi$ unchanged.

| Vector $x$ | Products of nonzero coordinates | Sum after flooring each product |
|---|---|---:|
| $(4/3,4/3,4/3)$ | Three copies of $16/9$ | $1+1+1=3$ |
| $(2,1,1)$ | $2,2,1$ | $2+2+1=5$ |
| $(1,1,1,1)$ | Six copies of $1$ | $6$ |

Why does taking equal coordinates hurt in dimension three? Write $\bar x=t/n$ and denote the fractional part by $`\{u\}=u-\lfloor u\rfloor`$. From $2\sum_{i<j}x_ix_j=t^2-\sum_i x_i^2$ we obtain the identity

```math
\frac{n-1}{2n}t^2-\Phi(x)
=\frac12\sum_{i=1}^n(x_i-\bar x)^2
+\sum_{i \lt j}\{x_ix_j\}.
```

The first term on the right measures the deviation of the coordinates from their mean. The second is the total loss from flooring the individual products. Equal coordinates make the first term zero but can make the second large. The loss from flooring is $7/3$ in the first row of the table and zero in the second.

Both terms are nonnegative and $\Phi$ is an integer, so

```math
F_n(t)\le\left\lfloor\frac{n-1}{2n}t^2\right\rfloor.
```

When $t=4$, the integer upper bounds in dimensions three and four are $5$ and $6$, respectively. The last two rows attain them. For general $n,t$, **attaining the bound before rounding down** requires both losses to vanish, so the coordinates must be equal and $(t/n)^2$ must be an integer. **Attaining the rounded bound** requires only that the two losses sum to less than $1$.

## The original problem and two inverse problems

Write $T(x)=\sum_i x_i$. In fixed dimension $n$, zero coordinates are allowed, so we can also regard $n$ as an upper bound on the number of positive entries. For a nonnegative integer $M$, consider the following three quantities.

| Notation | Definition | Constraint |
|---|---|---|
| $F_n(t)$ | $`\max\{\Phi(x):T(x)=t\}`$ | Fixed sum |
| $g_n(M)$ | $`\min\{T(x):\Phi(x)\ge M\}`$ | Prescribed lower bound on $\Phi$ |
| $e_n(M)$ | $`\inf\{T(x):\Phi(x)=M\}`$ | Prescribed exact value of $\Phi$ |

All three require $x_i\ge0$. If the dimension may vary, each vector still has finitely many coordinates. We denote the corresponding quantities by $F_\infty(t),g(M),e(M)$ and often abbreviate $F_\infty$ to $F$. When $M=0$, the last two quantities are zero. For $M>0$ and $n\ge2$, the vector $(\sqrt M,\sqrt M,0,\ldots,0)$ satisfies both constraints. If we allow $n=1$, then $F_1(t)=0$, and for positive integers $M$ we set $g_1(M)=e_1(M)=+\infty$.

**Why can we relax $T(x)=t$ to $T(x)\le t$?** If $T(x)<t$, adding the difference to any coordinate cannot decrease any product. Thus both constraints give the same maximum of $\Phi$. Since $0\le 2\Phi(x)\le t^2$ and $\Phi(x)$ is an integer, the maximum exists even in unrestricted dimension. When asking whether a particular value is attained exactly, we cannot simply increase a coordinate.

The final section uses integer edge weights to show that the minimum sum is attained. Thus the original problem and the first inverse problem satisfy

```math
F_n(t)\ge M\quad\Longleftrightarrow\quad g_n(M)\le t.
```

In unrestricted dimension we likewise have $F(t)\ge M\Longleftrightarrow g(M)\le t$. If all values of $g(M)$ are known, $F(t)$ is the largest nonnegative integer $M$ satisfying $g(M)\le t$.

**Why use an infimum in the second inverse problem?** For every target we have

```math
e_n(M)=g_n(M),\qquad e(M)=g(M).
```

The two extremal values coincide, but their attainment can differ. In unrestricted dimension the first exception is [M = 58,324](03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md). The minimum sum is $233\sqrt2+6\sqrt5$ and the unique optimizer has $`\Phi=58\,325`$. Vectors with $`\Phi=58\,324`$ can have sums arbitrarily close to this value, but their sums are always strictly larger.

**Proof of $e_n(M)=g_n(M)$.** Inclusion of the feasible sets gives $e_n(M)\ge g_n(M)$. Conversely, take any $t>g_n(M)$ and choose a vector satisfying $T(x)<t$ and $\Phi(x)\ge M$. Increase its positive coordinates slightly to obtain $y$, still with $T(y)<t$. Let $s$ increase continuously from $0$ to $1$ and track $\Phi(sy)$. Provided no two products cross positive integers simultaneously, the function starts at zero and jumps by $1$ at a time, so it must attain $M$.

To ensure distinct jump times, set $y_i=x_i q^{2^i}$ with $q>1$ sufficiently close to $1$. For $y_i y_j>0$, the time at which this product reaches a positive integer $m$ satisfies $s^2=m/(y_i y_j)$. Uniqueness of binary expansion makes the exponent sums $2^i+2^j$ distinct for different index pairs. Given two pairs and their respective integers, at most one value of $q$ makes the jumps simultaneous. All relevant integers are at most $t^2$, so only finitely many values of $q$ must be avoided.

We obtain a vector with $\Phi(sy)=M$ and $T(sy)<t$. Letting $t$ decrease to $g_n(M)$ gives $e_n(M)\le g_n(M)$. The argument does not increase the number of entries and applies equally in unrestricted dimension.

## Why equality and inequality matter for counting

Ignore permutations and the insertion or deletion of zeros. For now the dimension is unrestricted. An optimizer is a vector satisfying $T(x)=g(M)$ and $\Phi(x)\ge M$. Those with $\Phi(x)=M$ are **exact optimizers**, and their number is denoted by $N(M)$. For example, $N(0)=1$, represented by the empty vector. In the exception above, $`N(58\,324)=0`$, yet the inequality constraint still has one optimizer.

A **plateau** is a maximal interval of consecutive integers on which $g$ is constant. It may be a singleton. The right endpoint of the plateau containing $M$ is $S=F(g(M))$. Indeed, when $M\le m\le S$, monotonicity gives $g(M)\le g(m)$, while the definition of $S$ gives $g(m)\le g(M)$. If $m>S$, then $g(m)>g(M)$.

Classifying optimizers by the actual value of $\Phi(x)$ gives the following total number under the constraint $\Phi(x)\ge M$.

```math
\sum_{m=M}^S N(m).
```

In particular, $M$ is a right endpoint precisely when $g(M)<g(M+1)$. Every optimizer then satisfies $\Phi=M$.

- On the [plateau [17,18]](reader.html#score/17) the minimum sum is $4\sqrt3$. Both targets have four exact optimizers, so $N(17)=4$, while the constraint $\Phi\ge17$ has eight optimizers.
- On the [plateau [214,216]](reader.html#score/214) the minimum sum is $49/\sqrt5$. The three targets have 11, 11 and 6 exact optimizers, respectively, so the constraint $\Phi\ge214$ has $11+11+6=28$ optimizers in all.

In the early computational tables, $U(M)$ denotes the sum of a known feasible vector. The construction alone gives only $g(M)\le U(M)$. Determining when equality holds also requires a lower bound. See the [unified formula for the minimum sum](03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md).

## The merging lemma and recovery of optimizers

**Merging lemma.** If two positive coordinates $a,b$ satisfy $ab<1$, replacing them by $a+b$ preserves the sum and does not decrease $\Phi$. Indeed, $\lfloor ab\rfloor=0$, and for every other coordinate $z$ we have

```math
\lfloor az\rfloor+\lfloor bz\rfloor\le\lfloor(a+b)z\rfloor.
```

Each merge removes one positive entry. Eventually the product of any two positive entries is at least $1$. If $r\ge2$ positive entries remain, multiplying all pairwise products gives $(\prod_{i=1}^r x_i)^{r-1}\ge1$. The arithmetic–geometric mean inequality yields $T/r\ge1$. Thus when $T\le t$, at most $\max(1,\lfloor t\rfloor)$ positive entries remain after merging. As soon as $n$ reaches this bound, $F_n(t)=F(t)$.

**Example 1. Why is $g(5)=g(6)=4$?** The opening examples give $g(5)\le g(6)\le4$. If $T<4$, at most three entries remain after merging. Pad with zeros and call the entries $x,y,z$. The two terms involving $z$ satisfy

```math
\lfloor xz\rfloor+\lfloor yz\rfloor\le z(T-z)\le T^2/4<4.
```

The left side is an integer, hence at most $3$. Cycle through $x,y,z$ and add. Each pair of indices occurs twice, so $2\Phi\le9$, or $\Phi\le4$. Therefore $g(5)\ge4$, as required.

**Example 2. Merging preserves the extremal value but can lose optimizers.** Take $t=2\sqrt2<3$. At most two positive entries remain after merging, with product at most $t^2/4=2$. At any smaller sum their product is strictly less than $2$. Hence $g(2)=2\sqrt2$. Both $(\sqrt2,\sqrt2)$ and $(\sqrt2,1/\sqrt2,1/\sqrt2)$ have $\Phi$ equal to $2$, but considering only two entries misses the latter.

To recover all optimizers we must reverse the merges. The two new entries must have product less than $1$, and the resulting vector must still satisfy $\Phi\ge M$. **Splitting can decrease $\Phi$.** For instance, $(6,6,4,4,4)/\sqrt{12}$ has $\Phi$ equal to $18$. Splitting one numerator $6$ into two copies of $3$ gives $(6,4,4,4,3,3)/\sqrt{12}$. The sum is unchanged and $\Phi$ drops to $17$. Restricting attention to splits that preserve $\Phi$ would miss this exact optimizer.

The [proof for the first 30 targets](03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md) gives an explicit procedure for recovering optimizers from merged vectors.

## Separating discrete constraints from continuous optimization by integer edge weights

Use the coordinate indices as vertices. To each pair $i<j$ assign a nonnegative integer $a_{ij}$ such that $\sum_{i<j}a_{ij}=M$. Call $a_{ij}$ the demand of this edge and the resulting data a **demand graph**. Since $a_{ij}$ is an integer, $\lfloor x_ix_j\rfloor\ge a_{ij}$ is equivalent to $x_ix_j\ge a_{ij}$.

If $\Phi(x)\ge M$, subtract a total of $\Phi(x)-M$ units from the values $\lfloor x_ix_j\rfloor$, keeping each nonnegative. This gives a demand graph satisfying the conditions above. Conversely, satisfying any such graph implies $\Phi(x)\ge M$. Thus

```math
g_n(M)=\min_{\substack{a_{ij}\in\mathbb Z_{\ge0}\\\sum_{i \lt j}a_{ij}=M}}
\ \min_{\substack{x_i\ge0\\x_ix_j\ge a_{ij}}}\sum_i x_i.
```

In fixed dimension there are only finitely many demand graphs. In unrestricted dimension at most $M$ edges have positive demand, involving at most $2M$ vertices. The remaining coordinates may be set to zero, so again only finitely many graphs need be considered.

**Existence of a minimum.** For $M>0$, taking two entries equal to $\sqrt M$ gives a sum at most $2\sqrt M$. Adding the constraint $\sum_i x_i\le2\sqrt M$ to each graph makes its feasible set closed and bounded. Discard the empty sets. On each remaining set the continuous function $T$ attains its minimum. Minimizing over the finitely many graphs proves that $g_n(M)$ and $g(M)$ are attained whenever feasible.

**Lower bounds from graphs.** Divide the vertices into two sets with coordinate sums $A,B$. The total demand across the cut is at most $AB\le T^2/4$. One can also choose disjoint edges. For instance, on four vertices, if five edges have demand $1$ and the remaining edge has demand $0$, two disjoint positive-demand edges can always be found. The coordinates at the ends of each sum to at least $2$, hence $T\ge4$. The vector $(1,1,1,1)$ attains equality, yet $\Phi=6$. It works for any choice of the five edges, so in counting we must remove duplicate vectors and then compute $\Phi$.

### Optimality criterion for a fixed demand graph

Retain only edges of positive demand and omit isolated vertices. The remaining coordinates are positive. An edge is **tight** if $x_ix_j=a_{ij}$. For a given feasible vector $x$, ask whether the edges admit nonnegative weights $\lambda_{ij}=\lambda_{ji}$ such that the weights incident to each vertex sum to its coordinate and only tight edges may have positive weight.

```math
\sum_{j\ne i}\lambda_{ij}=x_i,\qquad
\lambda_{ij}>0\ \Longrightarrow\ x_ix_j=a_{ij}.
```

**Sufficiency.** Take any other feasible vector $z$ on the same graph. By $u-1\ge\log u$,

```math
\sum_i(z_i-x_i)\ge\sum_i x_i\log(z_i/x_i)
=\sum_{i \lt j:\lambda_{ij}>0}\lambda_{ij}\log\frac{z_i z_j}{x_i x_j}\ge0.
```

The last step uses $z_i z_j\ge a_{ij}=x_i x_j$ on every edge of positive weight. Hence $x$ minimizes $T$ on this graph.

**Necessity.** Set $y_i=\log x_i$. The objective becomes the strictly convex function $\sum_i e^{y_i}$, and positive demands become linear constraints $y_i+y_j\ge\log a_{ij}$. Taking all coordinates sufficiently large makes these constraints strict, so the Lagrange multiplier conditions for convex optimization apply. Differentiating with respect to each $y_i$ gives the weight sums above, with zero multipliers for slack constraints. Strict convexity also gives a unique minimizing vector on each graph.

Any feasible vector minimizing $T$ is optimal on every graph of total demand $M$ that it satisfies. Otherwise a feasible vector of smaller sum on the same graph would contradict optimality. Since there are only finitely many graphs, each fixed $M$ has $N(M)<\infty$. To pass from optimality on one graph to global optimality, however, we must also rule out smaller sums on other graphs.

**Example with two positive values.** Let $r$ coordinates equal $\sqrt a$ and another $s$ equal $c/\sqrt a$, where $r,s,a,c$ are positive integers. Set $a_{ij}=\lfloor x_ix_j\rfloor$. Permuting within either group preserves the constraints, so we may average the edge weights over all such permutations. Divide the weights within the first group, across the groups and within the second group by $\sqrt a$ and denote the results by $u,v,w$, respectively. The weight sums at one vertex of each group give

```math
(r-1)u+sv=1,\qquad rv+(s-1)w=c/a.
```

If $a$ does not divide $c^2$, products within the second group are nonintegral, so we also require $w=0$. The system has a nonnegative solution precisely when the vector is optimal on its demand graph. For example, if $r,s\ge2$ and $a$ does not divide $c^2$, the second equation gives $v=c/(ar)$. Substituting in the first, $u\ge0$ is equivalent to $ra\ge sc$.

### Why each component of the positive-weight graph involves only one square class

Fix a minimizing vector on a graph. The weights need not be unique. Their feasible set is closed and bounded. Choose an extreme point and consider only the positive-weight edges. Form the unsigned incidence matrix with one column per edge, putting 1 in the rows of its endpoints and 0 elsewhere. The columns must be linearly independent. Otherwise a small perturbation of the positive weights in either direction along a dependence would preserve every incident weight sum. The original weights would then be the midpoint of two distinct feasible weight vectors, contradicting extremality.

A connected component on $v$ vertices has at least $v-1$ edges and, by column independence, at most $v$. It is therefore a tree or has exactly one cycle. If the cycle were even, the component would be bipartite. Summing the rows on either side would give the same vector, leaving at most $v-1$ independent columns, a contradiction. Thus any cycle is odd.

Starting with one coordinate $z$, propagate along tight edges by $x_j=a_{ij}/x_i$. At each step the coordinates alternate between the forms $r_i z$ and $s_i/z$ with positive rational coefficients.

- On an odd cycle, start at a vertex and go once around to get $z=s/z$, so $z^2=s$ is rational.
- In a tree, separate the vertices by parity of their distance from the starting point. The coordinate sums on both sides equal the total edge weight. Thus $z\sum r_i=(\sum s_i)/z$ and again $z^2$ is rational.

Consequently all coordinates in a component are rational multiples of a single square root. Different components may involve different square roots. For example, $(\sqrt3,\sqrt3,\sqrt2,\sqrt2)$ has $\Phi=3+2+4\cdot2=13$. The two edges within the equal-value pairs already force a sum of at least $2\sqrt3+2\sqrt2$, so the vector is optimal on the corresponding graph. The vector $(2,2,1,1)$ also has $\Phi=13$ but its sum is $6<2\sqrt3+2\sqrt2$. In the unrestricted inverse problem, [M = 381](03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md) is the first target for which every optimizer must involve two distinct square classes.

Extract square factors from the radicand, as in $\sqrt{12}=2\sqrt3$. Each positive coordinate can then be written as $c\sqrt d$, with $c$ a positive rational number and $d$ a positive integer having no square divisor greater than 1, called a squarefree integer. A common $d$ defines a **square class**.

The square roots of distinct squarefree integers are linearly independent over the rationals. Hence **if two graphs have the same minimum sum, the total coefficient of each radical agrees**. For instance, if the minimum sum is $6\sqrt5+233\sqrt2$, every optimizer involves exactly these two square classes. Optimality is essential here. Equality of sums of arbitrary vectors alone does not determine the square classes of their entries.

### Classifying graphs by fractional matching number

Sometimes we need only know which edges can occur. Fix a graph $G$ on $r$ vertices. Delete a vertex set $A$ and all edges incident to it, and write $i(G-A)$ for the number of remaining isolated vertices. Set $\delta(G)=\max_A(i(G-A)-|A|)$. For a nonnegative integer $d$, the condition $\delta(G)\ge d$ is equivalent to the existence of disjoint vertex sets $A,R$ satisfying

```math
2|A|+|R|\le r-d,
```

such that every edge either meets $A$ or has both endpoints in $R$. For the forward direction, choose $A$ attaining the maximum and put the remaining nonisolated vertices in $R$. Then $|R|=r-|A|-i(G-A)$. Conversely, the vertices outside $A,R$ are isolated after deleting $A$, and there are at least $|A|+d$ of them.

Thus by enumerating the choices of $A,R$ we can specify the allowed edges for whole families of graphs at once. The earlier work used this to classify graphs by the fractional matching number $(r-\delta(G))/2$. This is the maximum total nonnegative real edge weight subject to the weights incident to each vertex summing to at most 1.

[Home](README.md) · [Bounds in unrestricted dimension](01-bounds/bounds-in-unrestricted-dimension.md) · [Bounds in fixed dimension](01-bounds/upper-bounds-and-equality.md) · [An example with M = 31](03-unrestricted-dimension/01-minimum-sum/targets-31-to-36.md)
