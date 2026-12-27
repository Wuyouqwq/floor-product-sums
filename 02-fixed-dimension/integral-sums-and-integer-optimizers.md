# At an integer sum, can an integer vector maximize the sum of floored pairwise products?

**In dimension twelve at sum 17, allowing nonnegative real coordinates in place of nonnegative integers increases the maximum by 1.** Among nonnegative integer vectors an optimizer consists of 5 twos and 7 ones. Its objective is

```math
4\binom52+2\cdot5\cdot7+\binom72=40+70+21=131.
```

If all twelve entries equal $17/12$, every pairwise product equals $289/144=2+1/144$, giving objective $2\binom{12}2=132$. The continuous upper bound is $132+11/24$. Since the objective is integral, **132 is the maximum over all nonnegative real vectors**.

Fix a nonnegative integer $k$. Consider nonnegative vectors $x$ with at most $n$ entries, padded with zeros when needed. Require $T(x)=\sum_i x_i=k$ and denote the maximum of $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$ by $F_n(k)$. When the entries are further restricted to integers denote the maximum by $P$. We determine when $F_n(k)>P$. [Minimizing the sum for a given target](../00-problem-and-methods.md) is a separate question.

## The least dimension in which real vectors give a strict improvement

**Theorem.** For $1\le n\le11$ and every nonnegative integer $k$ we have $F_n(k)=P$. At a given sum $k$, nonnegative integers differing by at most 1 maximize $\Phi$ over all nonnegative real vectors. The example $(n,k)=(12,17)$ gives both the least dimension in which $F_n(k)>P$ and the smallest such sum over all dimensions.

For $n=12$, we have $F_{12}(k)=P+1$ precisely when $k\ge17$, $k\ne19$ and $k$ has residue 5 or 7 modulo 12. Otherwise $F_{12}(k)=P$. We first prove minimality of the dimension and sum, then give the full criterion for dimension twelve.

### Step 1. The integer maximum and the continuous bound

Write $k=nq+r$ with $0\le r<n$. If the constraint is relaxed to $T(x)\le k$, add $k-T(x)$ to any entry without decreasing $\Phi$. For integer vectors this difference is also integral. Thus both maxima remain unchanged. We take $T(x)=k$ throughout. The balanced integer vector of $r$ copies of $q+1$ and $n-r$ copies of $q$ satisfies

```math
P=\binom n2 q^2+(n-1)qr+\binom r2.
```

This vector is optimal among integer vectors. Since all products are integers, maximizing $\Phi$ amounts to minimizing the sum of squares. If two entries differ by at least 2, decreasing the larger by 1 and increasing the smaller by 1 strictly decreases the sum of squares. Iterating yields the balanced vector above.

Now consider real vectors. Following the [decomposition into deviation and loss from flooring](../01-bounds/upper-bounds-and-equality.md), write

```math
\mu=k/n,\quad V=\sum_i(x_i-\mu)^2,\quad E=\sum_{i \lt j}\{x_i x_j\},
\qquad U=\frac{n-1}{2n}k^2.
```

Braces denote fractional parts. Expanding $k^2$ gives

```math
\Phi=U-\frac V2-E,\qquad U-P=\frac{r(n-r)}{2n}=:\delta .
```

The left identity decomposes the gap between the continuous upper bound and $\Phi$ into the effect of deviations from the mean and the loss from flooring. Substitution of the balanced integer vector gives the right identity.

- If $\delta<1$, integrality of $\Phi$ gives $\Phi\le P$.
- If $\delta=1$, obtaining $\Phi>P$ would require $V=E=0$. Every entry would then equal $k/n$. But $r\ne0$ and a nonintegral rational cannot have integral square, a contradiction.
- Since $\delta\le n/8$, these cases cover $n\le8$. In particular, for $n=1$ the objective $\Phi$ vanishes identically.

### Step 2. A four-point identity for gaps below 1/2

Suppose $n\ge4$ and a real vector satisfies $U-\Phi<1/2$. Write $a_{ij}=\lfloor x_ix_j\rfloor$ for the edge weights. Choose two pairings of four distinct indices $i,j,h,l$ and compare the corresponding weight sums. Since

```math
x_ix_j+x_hx_l-x_ix_h-x_jx_l=(x_i-x_l)(x_j-x_h),
```

we have

```math
\begin{aligned}
|a_{ij}+a_{hl}-a_{ih}-a_{jl}|
&\le |(x_i-x_l)(x_j-x_h)|+E\\[0pt]
&\le \tfrac12\big((x_i-x_l)^2+(x_j-x_h)^2\big)+E\\[0pt]
&\le V+E\le2(U-\Phi)<1.
\end{aligned}
```

The penultimate step uses $(x_i-x_l)^2\le2(x_i-\mu)^2+2(x_l-\mu)^2$ and the distinctness of the four indices. The left side is an integer and must vanish. **All three pairings on any four vertices have equal weight sums.**

Fix a vertex $i$, choose two others $j,h$ and set $d_i=a_{ij}+a_{ih}-a_{jh}$. By the four-point identity, replacing either of $j,h$ by a new vertex leaves $d_i$ unchanged. Any two choices are connected by single replacements, so $d_i$ depends only on $i$. Using the same third vertex gives $d_i+d_j=2a_{ij}$. Summing over edges,

```math
2\Phi=(n-1)\sum_i d_i.
```

All $d_i$ have the same parity. In even dimension their sum must be even. Hence $\Phi$ must be divisible by the following integer,

```math
D_n=\begin{cases}
n-1,&n\text{ even},\\[0pt]
(n-1)/2,&n\text{ odd}.
\end{cases}
```

### Step 3. Divisibility in dimensions nine to eleven

Only residues with $\delta>1$ need consideration. Here $\delta\le11/8$, so if $\Phi>P$ then $\Phi=P+1$ and the gap to the continuous upper bound is at most $3/8$. Step 2 applies. Since $D_n$ divides both $\binom n2$ and $n-1$, it suffices to compute $\binom r2+1$ modulo $D_n$.

| Dimension | Values of $r$ to check, in increasing order | $D_n$ | Residues of $P+1$ modulo $D_n$ |
|---:|---|---:|---|
| 9 | 4, 5 | 4 | 3, 3 |
| 10 | 3, 4, 5, 6, 7 | 9 | 4, 7, 2, 7, 4 |
| 11 | 3, 4, 5, 6, 7, 8 | 5 | 4, 2, 1, 1, 2, 4 |

No residue in the table is zero. Thus $F_n(k)=P$ in all three dimensions. For example, $F_9(58)=1494$ and $F_9(59)=1546$.

### Remaining dimensions for sums below 17

It remains to consider $n\ge12$ and $k\le16$. If $k\le n$, take $k$ ones. The [merging lemma](../00-problem-and-methods.md) shows that this attains the maximum $\binom k2$. If $k>n$ then $q=1$. For $r\le2$ we have $\delta<1$. Only three further cases remain.

| $(n,k)$ | $\delta$ | $D_n$ | $P+1$ modulo $D_n$ |
|---|---:|---:|---:|
| $(12,15)$ | $9/8$ | 11 | 4 |
| $(12,16)$ | $4/3$ | 11 | 7 |
| $(13,16)$ | $15/13$ | 6 | 4 |

All three also fail the divisibility test, so 17 is indeed the least sum.

## Difference between real and integer maxima in dimension twelve

For example, the difference is 1 at $k=17,29,31$ and 0 at $k=19$. In general,

```math
F_{12}(k)-P=
\begin{cases}
1,& k\bmod12\in\{5,7\},\ k\ge17,\ k\ne19,\\[0pt]
0,&\text{otherwise}.
\end{cases}
```

For instance, both families of integer sums $72t+17$ and $72t+55$ (with $t$ a nonnegative integer) satisfy $k^2\equiv1\pmod{144}$. Taking equal coordinates yields $\Phi=P+1$. In general some coordinates need adjusting.

### Excluding the remaining residue classes

Here $\delta\le3/2$, so $\Phi\le P+1$. We need only consider $r=3,\ldots,9$. Except at $r=6$, if $\Phi=P+1$ then the gap to the continuous upper bound is less than $1/2$. The four-point identity requires $P+1$ to be divisible by 11. Substitution of $\binom r2+1$ leaves only $r=5,7$.

For $r=6$, if $\Phi=P+1$ then $V+2E=1$. If $E>0$ we still have $V+E<1$, so the four-point identity holds, yet $P+1\equiv16\not\equiv0\pmod{11}$. If $E=0$, every product is integral. Here $V=1$ and $k\ge6$. At least three entries are positive, since otherwise $V\ge k^2/2-k^2/12>1$. For each positive entry choose two other positive entries. We have

```math
x_i^2=\frac{(x_ix_j)(x_ix_h)}{x_jx_h},\qquad
kx_i=x_i^2+\sum_{j\ne i}x_ix_j.
```

The first identity shows that the square is rational, and the second that $x_i$ is rational as well. By the second identity $x_i$ is a rational root of a monic quadratic with integer coefficients, hence integral. Thus the original vector is integral and $\Phi$ cannot exceed $P$.

### Constructions attaining the upper bound for residues 5 and 7

Both residues give $k^2\equiv1\pmod{24}$. On dividing $(k^2-1)/24$ by 6 choose the remainder $m$ in $-2,\ldots,3$, i.e.

```math
k^2=144a+24m+1,\qquad -2\le m\le3.
```

Provided $a\ge m^2$ and $a>0$, start with twelve copies of $\sqrt a$. If $m>0$, increase $m$ of them by $1/\sqrt a$ each. If $m<0$, decrease $-m$ of them by $1/\sqrt a$ each. The resulting squared sum is

```math
(12a+m)^2/a=k^2-1+m^2/a\le k^2.
```

Each modified coordinate pairs with the other eleven. Its linear contribution changes all eleven products by 1 in the same direction. If both endpoints of an edge are modified, the product also gains a nonnegative quadratic term $1/a$. Thus $\Phi\ge66a+11m$. Since $U=66a+11m+11/24$ and $\delta=35/24$, the right side is precisely $P+1$. If the sum is less than $k$ we can add the difference to any entry.

For $k\ge37$ we have $a\ge9\ge m^2$. The smaller values $17,29,31$ give $(a,m)=(2,0),(6,-1),(7,-2)$, respectively, also satisfying the conditions. Minimality of the sum already excludes $5,7$, leaving only $19$.

### The exception at sum 19

Suppose a nonnegative twelve-dimensional vector satisfies $T=19$ and $\Phi=165$, while the balanced integer vector gives $P=164$. Then $V+2E=11/12$, so the four-point identity applies. Write $u_i=d_i/2$. Then

```math
a_{ij}=u_i+u_j,\qquad \sum_i u_i=15.
```

The $u_i$ are all integers or all strict half-integers. We first show that their range has width at most 1, then treat the two cases separately.

Set $z_i=x_i-\mu$ and $\mu=19/12$. Let $E_i$ be the sum of the fractional parts on the eleven edges incident to entry $i$. From $x_i(19-x_i)=10u_i+15+E_i$ we get

```math
10\left(u_i-\frac{\mu^2}{2}-\mu z_i\right)=\frac1{24}-z_i^2-E_i.
```

Choose the largest deviation $z_i=p$ and the smallest $z_j=-q$. Since $x_ix_j\ge u_i+u_j$, substitution above gives

```math
10pq\le p^2+q^2+E_i+E_j-\frac1{12}\le\frac56.
```

Thus $(p+q)^2\le V+2pq\le13/12$. Also $0\le z_i^2+E_i\le V+E$, so any two $u_i$ differ in absolute value by at most $\mu\sqrt{13/12}+(V+E)/10<2$. Their difference is integral and hence at most 1 in magnitude.

The $u_i$ sum to 15 and have mean $5/4$, leaving only the two distributions below. Let $X$ be the sum of the nine entries $x_i$ corresponding to the nine equal $u_i$.

| Distribution of $u_i$ | Lower bound on each edge weight within the nine | Lower bound on $X$ | Lower bound $C$ on the cut weight |
|---|---:|---:|---:|
| Nine ones, three twos | 2 | $9\sqrt2$ | $9\cdot3\cdot3=81$ |
| Nine copies of $3/2$, three of $1/2$ | 3 | $9\sqrt3$ | $9\cdot3\cdot2=54$ |

Summing lower bounds on each pair of coordinates gives the third column. In both rows $X>\sqrt C$, while $T\ge X+C/X$ with increasing right side in this range. Substitution gives $27/\sqrt2$ and $11\sqrt3$, respectively, both greater than 19, a contradiction.

## Higher dimensions and a combinatorial question in dimension nine

**Maxima in higher dimensions.** From dimension thirteen onward, which residues permit $\Phi>P$? For instance, in dimension seventeen at residue 8, $\delta=36/17>2$, so the continuous upper bound permits $\Phi=P+2$. The gap is then just $2/17$, and the four-point identity requires $P+2$ to be divisible by 8. But $\binom82+2=30$ is not divisible by 8, hence $\Phi\le P+1$. Whether $P+1$ is attainable requires further analysis.

**A combinatorial question in dimension nine.** The general proof through dimension eleven removes the need for a large enumeration to compute $F_9(58)$ and $F_9(59)$. Earlier calculations also asked whether the same partition method could exclude every integer demand matrix passing an initial screen. For each partition into four and five vertices, first check whether the total crossing demand exceeds $k^2/4$. For surviving matrices, partition the nine vertices into groups of sizes $1+4+4$. There are $9\binom84/2=315$ such partitions. If any partition's between-group demands force the sum to exceed $k$, the matrix is excluded.

The original tables for the [earlier enumeration check](../lab/math_ai/certificates/fixed_n9_one_four_four_universal_audit.py) and the [three-group partition statistics](../lab/math_ai/certificates/fixed_n9_three_block_template_atlas.py) are available only in the [local historical archive](../lab/README.md). The earlier computations recorded this exclusion phenomenon at the eight values $k=22,23,31,32,40,41,49,50$. The four-point identity constrains only matrices arising from actual vectors, so it cannot establish this combinatorial property for all screened matrices at arbitrary $k$.

[Effects of dimension constraints](when-dimension-matters.md) · [Bounds in fixed dimension](../01-bounds/upper-bounds-and-equality.md) · [Conjectures and progress](../conjectures-and-results.md)
