# Lower bounds over the reals and all optimizers at five critical targets

The [global proof](52-families-and-endpoint-optimizers.md) reduces the lower bound on the minimum sum to six targets. The case [M = 381](uniqueness-at-213-and-381.md) has a separate proof. The other five are the left endpoints of the intervals below. For a nonnegative real vector $x$ of any finite dimension, write $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<j}\lfloor x_i x_j\rfloor$. Let $g(M)$ be the minimum sum subject to $\Phi(x)\ge M$. We identify vectors up to permutation and zero padding.

| Target range | Minimum sum $g(M)$ | Vector attaining the right endpoint of the interval |
|---|---|---|
| 382–392 | $50/\sqrt3$ | 16 copies of $\sqrt3$ and one $2/\sqrt3$ |
| 444–465 | $31$ | 31 ones |
| 535–552 | $48/\sqrt2$ | 24 copies of $\sqrt2$ |
| 786 | $22\sqrt2+22/\sqrt5$ | 22 copies of $\sqrt2$, 4 of $\sqrt5$ and one $2/\sqrt5$ |
| 787–805 | $71/\sqrt3$ | 23 copies of $\sqrt3$ and one $2/\sqrt3$ |

**The optimizer is unique at $M=786$.** The other four plateaus have a total of 972 optimizers after merging and 1,879 after reversing the merges. On the plateaus beginning at 382 and 787, every coordinate is an integer multiple of $1/\sqrt3$. On those beginning at 444 and 535, the corresponding lattice spacings are $1/2$ and $1/\sqrt2$, respectively.

The proof proceeds in two steps. [PivotEqual.cs](../../../lab/native/PivotEqual.cs) chooses one coordinate, enumerates the floors of its products with all other coordinates, and covers the corresponding continuous regions to prove the minimum sum and list the merged optimizers. Starting from this list, [verify_unrestricted.py](../../../lab/math_ai/theory/verify_unrestricted.py) reverses the merges using rational arithmetic and independently checks that all original optimizers remain on the stated lattices. Neither step relies on any earlier table of candidates.

## 1. Why it suffices to enumerate vectors at the upper bound on the sum

In each row, let $M$ be the left endpoint and $T$ the proposed minimum sum. Consider only vectors satisfying $T(x)\le T$ and $\Phi(x)\ge M$. Remove zero entries and repeatedly merge two entries whose product is less than 1. This preserves $T(x)$ and never decreases $\Phi(x)$. In the resulting vector, every pairwise product is at least 1. Summing the arithmetic–geometric mean inequality over all pairs gives $n\le T$ for the number of positive coordinates.

It suffices to list all merged feasible vectors with $T(x)=T$ and prove that the list is finite. This rules out $T(x)<T$. Indeed, given a vector with smaller sum, we could first merge its coordinates and then distribute the difference $T-T(x)$ arbitrarily between two positive coordinates. This would yield infinitely many feasible vectors of sum $T$, even up to permutation. Each construction in the table attains the right endpoint of its interval, so monotonicity of $g$ gives the minimum sum throughout the row.

Choose a bound $T^2\le B^2=C/F$. Except at 786, take equality with $(C,F)=(2500,3),(961,1),(2304,2),(5041,3)$, respectively. At 786 take $(1678,1)$ and also use
$40951397<10^6 T<40951398$, which follows by squaring and using $T^2=(5324+968\sqrt{10})/5$.

Set $A=2M$ and write $K_i=\sum_{j\ne i}\lfloor x_ix_j\rfloor$. Choose a pivot maximizing $K_i/x_i$, denote its coordinate by $t$ and the sum of the floors in its row by $K$. Taking a weighted average with weights proportional to the coordinates gives
```math
\frac Kt\ge\sum_i\frac{x_i}{T}\frac{K_i}{x_i}
=\frac{2\Phi}{T}\ge\frac AT.
```
We also have $K\le t(T-t)$, so $t\le T-A/T<T/2$, where the last inequality follows from $B^2<2A$ in all five cases. On this interval $t(T-t)$ is increasing, so $K\le A(1-A/T^2)\le A(C-AF)/C$. Using $\sum x_i^2\ge T^2/n$ as well gives

```math
\left\lceil\frac C{C-AF}\right\rceil\le n\le\lfloor B\rfloor,\qquad
n-1\le K\le\left\lfloor\frac{A(C-AF)}C\right\rfloor.
```

## 2. Enumerating integer partitions of the pivot row sum

Write $y_i$ for the remaining entries and $k_i\ge1$ for the floors of their products with the pivot. Thus $\sum k_i=K$. The routine `Gen` enumerates the multiplicities of the distinct integers. If $K>2(B-2)$, then $t>2$. At most one entry satisfies $y_i<1$, so $k_i=1$ occurs at most once.

Writing $Y=\sum y_i$, we have

```math
y_i\ge k_i/t\ge A k_i/(KB),\qquad
Y\le (B+\sqrt{B^2-4K})/2.
```

For $p\ge p_0$, put $`f=\{p_0\}`$. For any $\alpha\ge0$, the flooring loss $p-\lfloor p\rfloor$ is at least

```math
\min(f,\alpha(1-f))-\alpha(p-p_0).
```

Before the next integer the loss is at least $f$, and from that integer onward the right-hand side is nonpositive. Apply this bound to $p=y_i y_j$. Put $D=FA^2,\ Z=CK^2,\ p_0=D k_i k_j/Z$ and $`f_{ij}=\{p_0\}`$. Choose $V$ greater than the square of the upper bound on $Y$ above multiplied by $Z$. Since $Zy_i^2\ge Dk_i^2$ and $\sum k_i=K$,
```math
2Z\sum_{i \lt j}(y_i y_j-Dk_i k_j/Z)
=ZY^2-DK^2-\sum_i(Zy_i^2-Dk_i^2)\le V-DK^2.
```
The pairs not involving the pivot contribute at least $M-K$ in total. Substituting the lower bounds on the sum of squares and the edgewise losses into the expansion of $ZY^2$ gives the necessary condition

```math
D\sum k_i^2+2Z\sum_{i \lt j}\min(f_{ij},\alpha(1-f_{ij}))
\le V-2Z(M-K)+\alpha(V-DK^2).
```

Use $\alpha=1,1/4,4$ in turn. During enumeration, bound the sum of squares of the undetermined entries from below by the value for equal entries, and use 0 as the lower bound for undetermined flooring losses. The program takes an integer square root and then allows one extra unit in $V$. All comparisons use integers.

## 3. Covering the continuous region for each partition

Multiply every coordinate by $S\sqrt F$, where $S=10^6$, and put $H=FS^2$. The scaled sum belongs to $[U-c,U]$, with $c=1,U=40951398$ at 786 and $c=0,U=S\sqrt C$ otherwise. Write $z$ for the scaled pivot. The inequalities $z(U-z)\ge HK$ and $z\le UK/A$ give an initial interval $(a,b]$. If an entry has floored product $k$ with the pivot, its scaled value must lie in

```math
\left(\left\lfloor (Hk-1)/b\right\rfloor,\ 
\left\lceil H(k+1)/a\right\rceil\right].
```

The routine `Init` groups entries with the same interval and the same floored product with the pivot. The routine `Visit` narrows the pivot interval using the sum and pairwise constraints. If $r$ is a lower bound on the sum of the floors in the row of an entry, the choice of pivot also implies that the scaled entry exceeds $ar/K$. For $r$ one can use either the sum of the edgewise lower bounds or the sum of the row's upper bounds minus the total shortfall allowed over the entire table.

If the entries lie in $(l_i,u_i]$, the floored product on each edge is at most $\lfloor(u_i u_j)/H\rfloor$. Reject the region if the sum of these bounds is too small. If the test is inconclusive, divide one group's interval into two half-open subintervals and enumerate every distribution of multiplicities between them, allowing either side to be empty. If no further step is possible, the program records an unresolved case and reports an error on termination.

### A lower bound on the flooring loss

The routine `Reject` relaxes the sum constraint outside the pivot to $P=\min(U-a,\sum u_i)$. Since entries can be increased within their intervals to make up any shortfall, it suffices to rule out sum $P$. Write the scaled entries as $l_i+\delta_i$ and use $\delta_i\le P-\sum l_j$ to lower the upper endpoints further. The square of the sum minus $2H$ times the sum of the floored products among these entries equals the sum of their squares plus twice the sum of the scaled edgewise losses.

- For each square, keep $l_i^2+2l_i\delta_i$, omitting the strictly positive term $\delta_i^2$.
- If the floored product on an edge is fixed, keep the constant and linear terms of the product. Otherwise use the loss bound from Section 2 with $p_0=l_i l_j/H$. In the term with negative slope, use $2\delta_i\delta_j\le(u_j-l_j)\delta_i+(u_i-l_i)\delta_j$ to obtain a linear lower bound. The program chooses slopes in increments of $1/16$ and rounds the linear coefficients down.
- Allocate $P-\sum l_i$ first to the entries with the smallest linear coefficients, respecting each entry's capacity. If the resulting lower bound already reaches $P^2-2H(M-K)$, the strictly positive squares omitted above rule out $\Phi(x)\ge M$.

### A lower bound near equality on the number of edges falling short of their upper bounds

The routine `Anchor` tries a reference vector with entries $q_i/\sqrt d$ and sum at least $B$. Join indices $i,j$ precisely when the upper bound on their floored product is at least $q_i q_j/d$. Let $r_i$ be the ratio of the actual entry to the reference entry. **Suppose that the real vector differs from the reference vector.** Then there exists $h>0$ such that

```math
I=\{i:r_i\le1-h\}\ne\varnothing,\quad J=\{j:r_j>1+h\},\quad
\sum_I q_i\ge\sum_J q_j.
```

Integrating the two weights in $h$ from zero to infinity gives $`\sum q_i(1-r_i)_+`$ and $`\sum q_i(r_i-1)_+`$, respectively. The first integral is at least the second, and the first is positive. Otherwise every $r_i$ would be at least 1 and the sum constraint relative to the reference vector would force equality entry by entry. Hence throughout the interval of positive length on which $I$ is nonempty, it is impossible for $J$ always to have greater weight.

On each edge from $I$ to a vertex outside $J$, the actual product is at most $1-h^2$ times the reference product. It is **strictly below** the upper bound on the floored product, so the floor falls short by at least 1. Count edges internal to the set only once.

Try each $s=|I|$ in turn. Bound the weight of $J$ by the sum of the $s$ largest weights to obtain $|J|\le b$. Rule out this size if the total allowed shortfall $e$ is smaller than a lower bound on the number of edges falling short. The code uses three elementary estimates.

1. The number of edges incident to $I$ is bounded below both by the sum of the $s$ smallest degrees minus $\binom s2$ and by the total number of edges minus $\binom{n-s}2$. Subtract at most $sb$ more.
2. If $I$ contains a universal vertex, the shortfall is at least $n-1-b$. Otherwise the weight of $I$ is at most the total weight of the nonuniversal vertices, which limits the number of universal vertices in $J$. Each universal vertex outside $J$ contributes $s$ edges falling short.
3. If the total shortfall is at most $e$, every vertex in $I$ has degree at most $b+e$. Moreover, the size of $J$ is at least the $s$-th smallest degree minus $e$. Compare the minimum possible weight of that many vertices with the total weight available to $I$.

If these three bounds together rule out $s=1,\ldots,n$, the two vectors must coincide. If the reference sum exceeds $T$, the entire region is infeasible. If it equals $T$, only the reference vector itself can be feasible.

This is also how the lattice arises. Let $1/\sqrt g$ be the desired lattice spacing. For a reference vector of sum $T$, the routine `Save` checks whether $g q_i^2/d$ is the square of an integer for every coordinate. It accepts the certificate only if all checks pass, in which case the square roots give the numerators. Otherwise it abandons this test and continues with other certificates or finer subdivisions. **No restriction on the denominators of optimizers was imposed at the outset.** For each vector recorded, the program separately verifies the sum, the product of the two smallest entries and the sum of the floored pairwise products. Thus even a reference vector outside the region in which it was tried cannot introduce a spurious optimizer.

## 4. The sole remaining table of floored products at $M=786$

The 183 regions retained by the program all have 27 entries and pivot row sum 55. Among the remaining entries, 1, 21 and 4 have floored products 1, 2 and 3 with the pivot, respectively. Include the pivot in the middle group. The upper bounds on the floored products for small–middle, small–large and middle–large pairs are 1, 2 and 3, respectively. The bounds within the middle and large groups are 2 and 5, respectively. They sum to exactly 786, so every edge must attain its bound.

The 22 middle entries sum to at least $22\sqrt2$. Let $z$ be the smallest large entry. It constrains the other large entries and the small entry. Their combined sum, including the smallest large entry, is at least $z+17/z$ if $z\le\sqrt5$ and at least $4z+2/z$ if $z\ge\sqrt5$. Both bounds attain their minimum $22/\sqrt5$ only at $z=\sqrt5$. Thus the construction in the table is the unique merged vector attaining equality, and scaling it down strictly decreases the objective.

Reversing the last merge would have to preserve the contribution of every edge with integer product. An entry $\sqrt2$ could only be split equally, but this would reduce its total contribution against an entry $\sqrt5$ by 1. Splitting $\sqrt5$ would have to preserve the contributions 5 and 2 against another large entry and the small entry simultaneously. Their coprimality makes this impossible. The small entry could only be split equally, reducing its total contribution against a middle entry from 1 to 0. No other optimizer exists.

## 5. Independent verification

To verify just the merged optimizers, open PowerShell 7 in the project's `lab/native` directory and paste the entire block. All five output rows should report `exceptions=0`. On failure, retain the first error message, the target and the preceding result line. To include the reverse splits, use the command at the end of this article directly.

~~~powershell
$ErrorActionPreference = 'Stop'
Add-Type -Path ./PivotEqual.cs -CompilerOptions '/checked','/optimize+'
foreach ($m in 382,444,535,786,787) { [PivotEqual]::Run($m) }
~~~

| Left endpoint $M$ | Range of pivot row sums $K$ | Partitions passing the initial test | Nodes in the interval recursion | Lattice parameter $g$ | Merged optimizers |
|---:|---|---:|---:|---:|---:|
| 382 | 12–63 | 15,343 | 1,017,533 | 3 | 83 |
| 444 | 13–67 | 11,119 | 1,128,481 | 4 | 269 |
| 535 | 14–76 | 22,852 | 1,931,345 | 2 | 177 |
| 786 | 15–99 | 147,128 | 26,339,371 | Mixed radicals | 1 |
| 787 | 15–99 | 156,628 | 29,046,298 | 3 | 443 |

At $M=786$, the output `mixed=183` means that the same equality argument in Section 4 handles all 183 regions. There is no table of single-radical numerators in this case, and both `grid` and `roots` show 0. In the other four cases one can call `[PivotEqual]::Roots()` immediately after each successful `Run`. Each line lists comma-separated integer numerators in descending order, to be divided by $\sqrt g$. Calling `Run` again replaces the previous list.

For example, running the next two lines in the same window first verifies $M=444$ and then lists the 269 merged numerator vectors, all with denominator 2.

~~~powershell
[PivotEqual]::Run(444)
[PivotEqual]::Roots()
~~~

To recover the original vectors, split a numerator $w$ into $u,v$, trying only $0<u\le v$ with $uv<g$. Every positive coordinate of an optimizer must have a positive integer product with some other coordinate, since otherwise a slight decrease would preserve $\Phi(x)\ge M$. The two new entries cannot serve as such neighbors for one another, so there must be an unsplit numerator $z$ and a positive integer $k$ with $u=gk/z$. Enumerate $1\le k\le wz/(2g)$, retain every vector still satisfying $\Phi(x)\ge M$ after the split, and recurse, removing duplicates by rational arithmetic. Here $\Phi(x)$ may decrease. Every positive coordinate is at least $1/T$, so the recursion has finite depth.


## Counts by target after reversing the merges

At each plateau's left endpoint, apply the same reverse splitting procedure as for [1 ≤ M ≤ 381](real-interval-proof-through-381.md). The program uses rational numerators, allows the denominator to change after each split, and finally checks that every resulting numerator is an integer. The table gives the results.

| Target interval | Total optimizers after splitting | Counts of exact optimizers in increasing order of target | Lattice containing all positive coordinates |
|---|---:|---|---|
| 382–392 | 174 | 42, 33, 26, 20, 15, 14, 8, 6, 5, 3, 2 | $1/\sqrt3$ |
| 444–465 | 343 | 74, 55, 42, 34, 28, 20, 17, 11, 11, 10, 7, 7, 6, 4, 4, 4, 2, 2, 2, 1, 1, 1 | $1/2$ |
| 535–552 | 354 | 50, 60, 36, 46, 25, 34, 17, 22, 11, 16, 7, 11, 4, 6, 2, 4, 1, 2 | $1/\sqrt2$ |
| 787–805 | 1,008 | 176, 147, 127, 109, 90, 73, 63, 49, 42, 33, 26, 20, 15, 14, 8, 6, 5, 3, 2 | $1/\sqrt3$ |

Paste the following line into PowerShell 7 at the project root. All five rows should show zero unresolved cases, and the four intervals without mixed radicals should give 1,879 optimizers in total after splitting. These four plateaus are precisely the exceptions requiring direct verification in the [proof of lattice membership within a plateau](reduction-to-integer-partitions.md).

~~~powershell
python -B lab/math_ai/theory/verify_unrestricted.py --critical
~~~

[Back to the global proof](52-families-and-endpoint-optimizers.md) · [Unified formula](../../01-minimum-sum/minimum-sum-formula.md)
