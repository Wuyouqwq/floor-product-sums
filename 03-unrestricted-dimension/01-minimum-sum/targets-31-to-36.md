# Minimum sums and all optimizers for $31\le M\le36$

Let $x$ have any finite number of nonnegative real entries and put $T(x)=\sum_i x_i$, $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$, and $g(M)=\min_{\Phi(x)\ge M}T(x)$. **We have $g(31)=4\sqrt5$ and exactly two optimizers.** Both satisfy $\Phi(x)=31$, so both are exact, and $g(32)>g(31)$.

The first has only five positive entries and largest coordinate greater than 2. The second has seven positive entries, all less than 2. Restricting the analysis to at most six entries would miss the second solution.

**$g(32)=g(33)=g(34)=g(35)=g(36)=9$.** The numbers of exact optimizers for these five targets are 4, 2, 1, 1, and 1 respectively. Under the sole requirement $\Phi(x)\ge32$, all nine solutions are optimal. The second half of this article proves the list complete.

For $M=31$ the computer-assisted proof reduces all vectors with $T(x)\le4\sqrt5$ and $\Phi(x)\ge31$ to 9,956 candidate tables and checks them individually. The verification program at the end uses only integer arithmetic and requires no earlier enumeration data.

## Structure of the two exact optimizers

```math
A=(5,5,5,3,2)/\sqrt5,\qquad B=(8,8,5,5,5,5,4)/\sqrt{20}.
```

| Vector | $T(x)$ | Contributions to $\Phi(x)$ grouped by numerator | Largest coordinate |
|---|---|---|---|
| $A$ | $20/\sqrt5=4\sqrt5$ | 5 with 5 contributes 15, 5 with 3 gives 9, 5 with 2 gives 6, and 3 with 2 gives 1, totaling 31 | $\sqrt5>2$ |
| $B$ | $40/\sqrt{20}=4\sqrt5$ | 8 with 8 contributes 3, 8 with 5 gives 16, 8 with 4 gives 2, 5 with 5 gives 6, and 5 with 4 gives 4, totaling 31 | $4/\sqrt5<2$ |

Since $A$ has five positive entries and $B$ seven, permutation and padding with zeros cannot transform one into the other. Only $A$ lies on the lattice $(\sum q_i,d)=(20,5)$. Doubling the numerators and quadrupling the denominator parameter gives $(40,20)$. Both vectors lie on this lattice and exhaust its solutions of $\Phi=31$. Moreover, $B$ shows that even if each entry is bounded above by 2, the minimum sum at $M=31$ remains $4\sqrt5$.

[Check individual pairs](../../reader.html#score/31) · [Complete table for at most six entries](../../02-fixed-dimension/dimensions-5-to-7.md)

## Proving minimality with fixed integer lower bounds on the products

Fixing the integer edge weights of a vector $`x^*`$ means requiring a new vector to satisfy $`x_ix_j\ge\lfloor x_i^*x_j^*\rfloor`$ for each pair. For the graph of $A$ the first two large coordinates have product at least 5, hence sum at least $2\sqrt5$. The third large coordinate times the sum of the last two is at least $3+2=5$, so these three also sum to at least $2\sqrt5$. For the graph of $B$ put the four entries originally having numerator 5 in one group and the other three in another. Each entry in the first group times the sum of the second is at least $2+2+1=5$, so the product of the group sums is at least 20 and the total at least $2\sqrt{20}=4\sqrt5$. Both vectors in the table attain their respective bounds.

For comparison, the earlier exhaustive six-dimensional enumeration also gave $g_6(31)=4\sqrt5$, with $A$ padded by a zero as the unique optimizer. Full graph enumeration covered 166,871,334,960 labeled demand assignments. Pruning and removing isomorphic copies left 459 graphs, of which 458 had minimum sums strictly above the candidate. The seven positive entries of $B$ put it outside this range. [Independent six-dimensional audit for M = 31,32](../../lab/math_ai/certificates/fixed_n6_full_enum_31_32_audit.py)

On a fixed graph each pair has a prescribed integer lower bound. The original problem constrains only $\Phi$, so we need a lower bound valid simultaneously for all graphs.

## Reduction from arbitrary finite dimension to finitely many tables

Suppose the sum satisfies $T\le4\sqrt5$ and the objective satisfies $W=\Phi(x)\ge31$. Delete zeros and repeatedly [merge two entries of product less than 1](../../00-problem-and-methods.md). The sum stays fixed and $\Phi$ cannot decrease. Once merging ends, every pair has product at least 1 and the number $r$ of positive entries satisfies $r\le\lfloor4\sqrt5\rfloor=8$. On the other hand,

```math
31\le W\le\frac{r-1}{2r}T^2\le40\frac{r-1}r.
```

With four entries $W\le30$, so only $r=5,6,7,8$ need checking. We must include tables with $W>31$ since merging can increase the objective of a vector originally satisfying $\Phi=31$.

Arrange the positive entries in decreasing order, writing $a_{ij}=\lfloor x_i x_j\rfloor$ for the integer edge weight of a pair. Fill only the upper triangle $i<j$. All entries are at least 1, weakly decreasing along rows and down columns, and sum to $W$. Fill the tables subject to these necessary conditions first. We will later test realizability by real vectors.

| Positive entries | $W=31$ | $W=32$ | $W=33$ | $W=34$ | $W=35$ | Total |
|---:|---:|---:|---:|---:|---:|---:|
| 5 | 2,074 | 2,625 | — | — | — | 4,699 |
| 6 | 972 | 1,338 | 1,830 | — | — | 4,140 |
| 7 | 128 | 193 | 291 | 427 | — | 1,039 |
| 8 | 4 | 7 | 12 | 21 | 34 | 78 |

### Step 1. Determining the entries from products across a cut

For any bipartition with group sums $U,V$, the total weight of edges across the cut satisfies

```math
C\le UV\le T^2/4\le20.
```

For each table enumerate all bipartitions and let $C_{\max}$ be the maximum cut weight. A value above 20 contradicts the bound on the sum. A value of exactly 20 forces equality throughout. Both groups sum to $\sqrt{20}$ and every product across the cut is an integer.

Summing the incident weights from a vertex to the other group gives the integer $q_i=x_i\sqrt{20}$, determining every coordinate. Check $\lfloor q_iq_j/20\rfloor=a_{ij}$ for all pairs, including pairs in the same group. Among 588 tables, only the following two numerator sequences recover the original tables.

```math
(10,10,10,6,4),\qquad(8,8,5,5,5,5,4).
```

Dividing by $\sqrt{20}$ gives exactly $A,B$. This argument leaves the coordinates undetermined in the 48 tables of the penultimate column below.

| Positive entries | Passing every cut test | $C_{\max}=20$ | $C_{\max}<20$ | Successful reconstructions |
|---:|---:|---:|---:|---|
| 5 | 112 | 111 | 1 | $A$ |
| 6 | 321 | 309 | 12 | None |
| 7 | 181 | 152 | 29 | $B$ |
| 8 | 22 | 16 | 6 | None |
| Total | 636 | 588 | 48 | Two |

The earlier argument needed only the $181+22=203$ additional tables for seven and eight entries. Here we include five and six entries, independently checking the earlier six-dimensional result at this step.

### Step 2. Strict lower bounds for the remaining 48 tables

Distribute each $x_i$ among its incident edges with nonnegative weights. On each edge apply the arithmetic–geometric mean inequality to the contributions from its endpoints, then sum over all edges.

Specifically, take $D=10^6$ and assign a nonnegative integer $p_{ij}$ to each orientation, requiring $\sum_{j\ne i}p_{ij}\le D$ in each row. Since $x_ix_j\ge a_{ij}$, we have

```math
DT\ \ge\sum_{i \lt j}(p_{ij}x_i+p_{ji}x_j)
\ \ge\ 2\sum_{i \lt j}\sqrt{a_{ij}p_{ij}p_{ji}}
\ \ge\ 2\sum_{i \lt j}\left\lfloor\sqrt{a_{ij}p_{ij}p_{ji}}\right\rfloor=:H.
```

Any weights with $H^2>80D^2$ prove $T>4\sqrt5$. Starting from uniform weights, the program updates one row at a time in proportion to $a_{ij}p_{ji}$, rounding down and leaving an all-zero row unchanged. After 16 sequential sweeps the smallest $H$ among the 48 tables is **8,948,824**, strictly above the required threshold.

Only the final row sums being at most $D$ and the computed integer lower bound enter the proof. The weight selection method need not guarantee optimal weights. If a table gave an insufficient lower bound, the program could not exclude it on this basis.

## Can reversing the merges yield other optimizers?

If the last merge gave $A$ or $B$, reversing it must still leave $\Phi=31$. Split numerator $p$ into $s,p-s$ with $0<s\le p/2$, allowing arbitrary real $s$. The new internal edge has weight $\lfloor s(p-s)/d\rfloor$. The combined weight of the two edges to each remaining coordinate drops by 0 or 1. In particular, if the original product was integral, a noninteger product of either part with the neighbor causes a loss of 1.

- In $A$, splitting $p=5$ gives internal edge weight at most 1. If $s$ is nonintegral, both edges to the other 5s lose 1. If $s$ is integral it can only be 1 or 2, and the edges to 3 and 2 each lose 1. Splitting $p=3$ or $2$ gives internal weight 0. Preserving the weights to the 5s requires integral $s$, leaving only $s=1$, and the original weight between $3$ and $2$ drops from 1 to 0.
- In $B$ every coordinate is below 2, so the internal weight is always 0. Splitting 5 or 4 loses a $5$–$`4`$ edge whose product was exactly 1. When splitting 8, the tight edges to 5 require integral $s/4$, forcing $4+4$. The edge to the other 8 then drops from 3 to $1+1=2$.

Neither vector admits a split into two positive parts preserving $\Phi=31$. The only feasible vectors after merging are $A,B$, and neither can result from a last merge. Up to permutation and padding with zeros, these are exactly the two optimizers under either the inequality or equality constraint.

## Two vectors satisfying $\Phi=31$ without minimizing the sum

Another graph in the six-dimensional archive has minimum sum very close to $4\sqrt5$. Take

```math
C=(15,10,6,6,6,6)/\sqrt{30}.
```

It has $\Phi=5+4\cdot3+4\cdot2+\binom42=31$ and sum $49/\sqrt{30}$. We can verify the minimum for its fixed graph exactly. In logarithmic coordinates the KKT conditions allow nonnegative weights on tight edges whose incident sums equal the corresponding coordinates. Scale coordinates and weights by $\sqrt{30}$. Give edge $(15,10)$ weight $1/2$, each of the four $(15,6)$ edges weight $29/8$, and each of the four $(10,6)$ edges weight $19/8$. The incident sums are precisely $15,10,6,6,6,6$, and the unscaled products on the edges used are the integers 5, 3, and 2 respectively. This certifies optimality on the fixed graph. The squares of the two minimum sums differ by only

```math
\frac{49^2}{30}-(4\sqrt5)^2=\frac1{30},\qquad
\frac{49}{\sqrt{30}}-4\sqrt5\approx0.001863196 .
```

Here we compare **minimum sums for two different graphs**. The archived vector $(18,18,11,11,11,11,9)/\sqrt{99}$ also satisfies $\Phi=31$ and has squared sum only $80+1/99$. All its integer edge weights coincide with those of $B$. Minimizing the sum on this graph yields $B$.

## Why the minimum sum is 9 throughout $32\le M\le36$

Nine 1s give objective 36. To prove a minimum sum of 9 for all five targets and list all optimizers, it suffices to study $T\le9,\ W\ge32$. After merging we still have $W\le81(r-1)/(2r)$, leaving 5 to 9 positive entries. Even when the product of the group sums reaches $81/4$, the integer cut weight is at most 20.

Apply the table enumeration, cut tests, and integer lower bounds above to the five targets in turn. Every table with $H>9D$ contradicts $T\le9$.

| Positive entries | Monotone tables | All cut weights at most 20 | Not excluded by lower bound | Reconstructed |
|---:|---:|---:|---:|---:|
| 5 | 2,625 | 14 | 2 | 2 |
| 6 | 3,168 | 78 | 4 | 2 |
| 7 | 911 | 100 | 9 | 2 |
| 8 | 74 | 18 | 4 | 1 |
| 9 | 1 | 1 | 1 | 1 |
| Total | 6,779 | 211 | 20 | 8 |

### Nine pair inequalities for the last 20 tables

Each digit string below represents a numerator sequence with denominator 2. For example, 44433 means $(2,2,2,3/2,3/2)$. Initially these numerators are integer parameters for inequalities. We make no denominator assumption on the original real solutions.

| $\Phi$ | Numerators after merging | Numerators added by reversing merges | Exact optimizers | Optimizers subject to $\Phi\ge M$ |
|---|---|---|---:|---:|
| 32 | 44433, 44442, 642222 | 444411 | 4 | 9 |
| 33 | 444222, 6222222 | None | 2 | 5 |
| 34 | 4422222 | None | 1 | 3 |
| 35 | 42222222 | None | 1 | 2 |
| 36 | 222222222 | None | 1 | 1 |

Given a table, choose a string $q$ of the appropriate length from the second column. Place $q_i$ marks at position $i$, making 18 marks in total. Pair only marks at distinct positions satisfying $q_iq_j=4a_{ij}$, allowing repeated use of the same edge. If all marks can be paired, each pair satisfies

```math
\frac{x_i}{q_i}+\frac{x_j}{q_j}\ge2\sqrt{\frac{a_{ij}}{q_iq_j}}=1.
```

Adding the nine inequalities counts each coordinate exactly once, so $T\ge9$. If $T=9$, each pair must attain equality, with the ratios at both ends equal to $1/2$. Hence every coordinate is forced to be $x_i=q_i/2$.

For 44433, for instance, pair one mark from each of the first three positions with a mark at the fourth and another with one at the fifth. Each of the first three positions has two marks left, so use each pair of positions once. All twenty tables admit such pairings. Checking $\lfloor q_i q_j/4\rfloor$ for every pair against the original table leaves only eight matches, the strings in the second column. Even for the other twelve tables, which fail reconstruction, the pair inequalities still give a sum of at least 9.

### Reversing the merges adds just one solution

Each reversed merge gives two entries of product less than 1, so the new internal edge weight is zero. To preserve $\Phi\ge32$, the loss from splitting must be at most the original $\Phi-32$.

- Seven vectors in the second column are integral. When splitting a positive integer, neither new entry can be integral, since then both would be and their product would be at least 1. For each retained 1, the combined contribution of its pairs with the new entries decreases by 1. Apart from 44442, the vectors with original objectives 32, 33, 33, 34, 35, 36 retain at least 3, 2, 5, 4, 6, 8 ones respectively. Thus $\Phi$ always falls below 32.
- For 44442, namely $(2,2,2,2,1)$, splitting 2 loses the edge of weight 1 to the 1. Splitting 1 while preserving all edges to the 2s forces two copies of $1/2$, yielding 444411. Further splitting a 2 loses an edge to $1/2$, and splitting $1/2$ loses an edge to 2.
- For 44433, preserving integer edge weights to the other 2s requires both parts to be multiples of $1/2$. The only split of $3/2$ is $1/2+1$, and the only split of 2 is $1/2+3/2$. Either operation decreases the weight to another $3/2$ by 1.

Thus the plateau $g(M)=9$ extends from 32 to 36. For $M=37$ the upper bound $T(T-1)/2$ alone proves $g(37)>9$.

## Appendix. A common verification program for three results

The following program checks the results here and [the six-dimensional case M = 36](../../02-fixed-dimension/dimensions-5-to-7.md). All three checks share table enumeration, cut tests, and integer lower bounds. In unrestricted dimension fill tables for positive entries in decreasing order, allowing $\Phi>M$. For the six-dimensional case $M=36$ also allow zeros. First use cuts to exclude $\Phi>36$, then fill each cell with at most 6. To avoid double counting, enumerate only the side of each cut that omits the last vertex.

Run the entire block in Python 3.11 or later. The first four rows give the number of positive entries, total tables, tables with maximum cut weight 20, tables with maximum cut weight below 20, smallest integer lower bound in the latter class, and recovered numerators. The next five rows correspond to the table for $32\le M\le36$, with objective values and numerators in the last column. The final row gives total tables, number excluded by lower bounds, smallest excluding bound, and three surviving tables for $M=36$ in six dimensions. Each digit string lists the upper triangle by rows.

~~~python
from itertools import combinations
from math import isqrt

D = 10**6
def matrices(n, total, lo, hi):
    edges = list(combinations(range(n), 2))
    a = {}
    def fill(k, rest):
        if k == len(edges):
            if rest == 0:
                yield a.copy()
            return
        i, j = edges[k]
        top = min(hi, rest - lo*(len(edges)-k-1))
        if i: top = min(top, a[i-1,j])
        if j > i+1: top = min(top, a[i,j-1])
        for v in range(lo, top+1):
            a[i,j] = v
            yield from fill(k+1, rest-v)
    yield from fill(0, total)

def max_cut(n, a):
    def cut(mask):
        return [e for e in a if ((mask >> e[0]) ^ (mask >> e[1])) & 1]
    return max((sum(a[e] for e in c), c)
               for c in map(cut, range(1, 1 << (n-1))))

def bound(n, a):
    p = [[0 if i==j else D//(n-1) for j in range(n)] for i in range(n)]
    for _ in range(16):
        for i in range(n):
            w = [0 if i==j else a[min(i,j),max(i,j)]*p[j][i] for j in range(n)]
            den = max(1, sum(w))
            p[i] = [D*t//den for t in w]
    return 2*sum(isqrt(v*p[i][j]*p[j][i]) for (i,j), v in a.items())

def check31():
    for n in range(5,9):
        total = full = 0
        lower, found = [], []
        for s in range(31, 40*(n-1)//n+1):
            for a in matrices(n,s,1,s):
                total += 1
                c, edges = max_cut(n,a)
                if c > 20: continue
                if c == 20:
                    full += 1
                    q = tuple(sum(a[e] for e in edges if i in e) for i in range(n))
                    if all(q[i]*q[j]//20 == v for (i,j),v in a.items()):
                        found.append(q)
                else:
                    lower.append(bound(n,a))
        print(n,total,full,len(lower),min(lower),found)
        assert min(lower)**2 > 80*D**2

def can_pair(a,q,left):
    if not any(left): return True
    i = next(k for k,x in enumerate(left) if x)
    for j in range(i+1,len(q)):
        if left[j] and q[i]*q[j] == 4*a[i,j]:
            rest = list(left)
            rest[i] -= 1
            rest[j] -= 1
            if can_pair(a,q,rest): return True
    return False

def check32():
    labels = "44433 44442 642222 444222 6222222 4422222 42222222 222222222"
    candidates = [tuple(map(int,t)) for t in labels.split()]
    for n in range(5,10):
        total = kept = rest = 0
        found = []
        for s in range(32,81*(n-1)//(2*n)+1):
            for a in matrices(n,s,1,s):
                total += 1
                if max_cut(n,a)[0] > 20: continue
                kept += 1
                if bound(n,a) > 9*D: continue
                rest += 1
                q = next(q for q in candidates if len(q)==n and sum(q)==18
                         and all(q[i]*q[j] >= 4*v for (i,j),v in a.items())
                         and can_pair(a,q,q))
                if all(q[i]*q[j]//4 == v for (i,j),v in a.items()):
                    found.append((s,''.join(map(str,q))))
        print(n,total,kept,rest,found)

def check36():
    total = 0
    lower, found = [], []
    for a in matrices(6,36,0,6):
        total += 1
        if max_cut(6,a)[0] > 22: continue
        b = bound(6,a)
        if 2*b > 19*D:
            lower.append(b)
        else:
            found.append(''.join(map(str, a.values())))
    print(total,len(lower),min(lower),found)

check31()
check32()
check36()
~~~

[Project home](../../README.md) · [Lower bounds for M ≤ 30](targets-1-to-30.md) · [Conjectures and progress](../../conjectures-and-results.md)
