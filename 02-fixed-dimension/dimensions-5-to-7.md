# Known results in dimensions five to seven

Let $x$ be a nonnegative vector with at most $n$ entries, padded to $n$ with zeros. Write $T=T(x)=\sum_i x_i$ and $\Phi=\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$, with edge weights $w_{ij}=\lfloor x_ix_j\rfloor$. For a positive integer target $M$, let $g_n(M)$ be the minimum sum subject to $\Phi\ge M$. A vector with $T=g_n(M)$ and $\Phi\ge M$ is an **optimizer**. Those with $\Phi=M$ are **exact optimizers**. The others have objective strictly above the target and are called inexact optimizers. Ignore permutations and zero padding when counting.

| Dimension | Main results | Scope of the proof |
|---|---|---|
| Five | Exactly 45 adjacent equalities of minimum sums. Every target has an exact optimizer. | The full classification relies on earlier finite enumeration. All optimizers for the pairs 49, 50 and 357, 358 are verified separately below. |
| Six | Minimum sums, counts of exact optimizers and total optimizer counts for targets 1 to 36 | Targets 1 to 33 use earlier enumeration. Targets 34 and 35 have an analytic proof, and 36 can be checked with a short program. |
| Seven | For every positive integer $m$, $g_7(21m-1)=g_7(21m)$ | The [analytic proof](adjacent-equalities-in-dimension-7.md) also lists all optimizers at these targets. |

The [verification notes](../lab/README.md) describe the programs and data coverage. The early graph-by-graph records, summary tables and preliminary screening data mentioned below are local historical materials only. The two five-dimensional targets 49 and 357 share one short program. The six-dimensional target 36 can also be checked independently.

## The 45 adjacent equalities in dimension five

Exactly the following 45 positive integers $M$ satisfy $g_5(M)=g_5(M+1)$. No two are consecutive. Thus each plateau (maximal interval of constancy) of $g_5$ contains at most two targets, and exactly 45 contain two.

~~~text
  5   11   13   17   23   27   29   35   39
 43   45   49   53   55   59   61   63   65
 69   75   79   85   89   95   97  107  111
113  117  121  123  127  131  133  143  153
189  199  205  209  215  219  229  239  357
~~~

Therefore **$g_5$ is strictly increasing from $M=358$ onward**. The last two adjacent equalities occur at 239 and 240, and at 357 and 358. Strict increase cannot start at 357 because $g_5(357)=g_5(358)$. This classification does not yet give a formula for $g_5(M)$ valid for arbitrary $M$.

### Two optimizer counts for target 49

**Target 49 has three optimizers, two of them exact.** We have $g_5(49)=g_5(50)=5\sqrt5$. Divide all numerators in each row by $\sqrt5$.

| Numerators | $\Phi(x)$ | Satisfies $\Phi=49$ | Satisfies $\Phi\ge49$ |
|---|---:|:---:|:---:|
| $(3,5,5,5,7)$ | 49 | Yes | Yes |
| $(4,5,5,5,6)$ | 49 | Yes | Yes |
| $(5,5,5,5,5)$ | 50 | No | Yes |

Write the three rows as $(5-j,5,5,5,5+j)/\sqrt5$ with $j=2,1,0$, respectively. All numerator sums equal 25. The middle three entries have internal edge weight 15 and total weight $3\cdot10=30$ to the first and last entries. The outer pair has product $5-j^2/5$, with floors 4, 4 and 5, respectively. Only the last vector is also an exact optimizer for target 50.

This verifies $T$ and $\Phi$ for the three vectors. Minimality and completeness will be proved together with target 357 below. For comparison, the earlier [exhaustive five-dimensional graph check](../lab/math_ai/certificates/fixed_n5_full_enum_audit.py) at $M=49$ retained 13 nonisomorphic demand graphs. Three attained equality and the other 10 had strictly larger minima. The early summary stopped at $M=48$, but row 49 of the original table records the three vectors above with $\Phi$ equal to 49, 49 and 50.

Eleven earlier plateaus each contain two targets. Their left endpoints are $5,11,13,17,23,27,29,35,39,43,45$. At those endpoints the **total numbers of optimizers** are $2,3,2,6,2,3,2,2,3,2,2$, respectively, including solutions with $\Phi>M$.

### Five exact and two inexact optimizers for target 357

**$g_5(357)=g_5(358)=177/\sqrt{35}$.** The table lists all vectors satisfying $T=177/\sqrt{35}$ and $\Phi\ge357$. The first row gives the five exact optimizers for target 357 and the last two rows give its two inexact optimizers. Divide all numerators by $\sqrt{35}$.

| Numerators | Product of last two entries | $\Phi(x)$ | Number of optimizers |
|---|---:|---:|---:|
| $(35,35,35,35-j,37+j)$, integer $1\le j\le5$ | $37-j(j+2)/35$ | 357 | 5 |
| $(35,35,35,35,37)$ | $37$ | 358 | 1 |
| $(35,35,35,36,36)$ | $37+1/35$ | 358 | 1 |

The first three entries have internal edge weight $3\cdot35=105$ and total weight $3\cdot72=216$ to the last two. The last pair contributes 36 or 37. Both vectors in the last two rows satisfy $\Phi=358$ and together exhaust the exact optimizers for target 358. Restricting the search to vectors with four equal entries would miss the last row.

#### Five graph types common to both targets

For $M=49,357$, respectively, write the sums given by the tables as $P/\sqrt Q$ and put $U=P^2/Q$. Any optimizer must have $T^2\le U$. By the [continuous lower bound and deviation identity](../01-bounds/upper-bounds-and-equality.md), writing $\mu=T/5$ gives

```math
M/10\le \mu^2\le U/25,\qquad
|x_i-\mu|^2\le \tfrac45\sum_j(x_j-\mu)^2
\le \tfrac85\bigl(\tfrac25U-M\bigr)=:B .
```

The first deviation inequality uses the fact that the other four deviations sum to $-(x_i-\mu)$. Taking $\sqrt{M/10}-\sqrt B$ and $\sqrt U/5+\sqrt B$ as lower and upper bounds on the coordinates, respectively, gives the integers $L,H$ below such that $\sqrt L<x_i<\sqrt H$. Thus all five entries are positive, and the weights of edges with integral products range only from $L+1$ to $H-1$.

| $M$ | $P$ | $Q$ | $U$ | $B$ | $L$ | $H$ | Integral product weights |
|---:|---:|---:|---:|---:|---:|---:|:---:|
| 49 | 25 | 5 | 125 | $8/5$ | 0 | 13 | 1 to 12 |
| 357 | 177 | 35 | $31329/35$ | $1464/875$ | 21 | 53 | 22 to 52 |

Use each edge weight $w_{ij}$ as its demand. Any vector of smaller sum satisfying this graph would also satisfy $\Phi\ge M$, contradicting optimality. Thus we can apply the [multiplier criterion for a fixed demand graph](../00-problem-and-methods.md), take an extreme point of the multiplier set and keep only edges with positive multipliers. Every vertex is incident to an edge and every retained product is integral. Each component is a tree or has a unique cycle of odd length.

**If every component is a tree,** the two sides of each tree have equal coordinate sums. Place one side of each tree in the first group and all remaining vertices in the second. Each group has sum $T/2$. The weight across the cut is at most $\lfloor U/4\rfloor$, and the internal weights are bounded by the respective continuous bounds.

- A split into one and four entries gives $\Phi\le U/4+3U/32$, implying $\Phi<M$ for both targets.
- For a split into two and three, apply integer upper bounds within each group and across the cut to get $\Phi\le\lfloor U/16\rfloor+\lfloor U/12\rfloor+\lfloor U/4\rfloor$. At $M=49$ this is at most $7+10+31=48$, and at $M=357$ at most $55+74+223=352$, both contradictions.

The remaining graphs are a 5-cycle or a triangle with two further vertices. There are four ways to attach the latter. They can form a separate edge, each join the same triangle vertex, join two different triangle vertices, or form a path of length two starting at the triangle.

#### Checking all optimizers from the edge weights

We generate candidates using only necessary conditions, allowing weight assignments for which nonnegative multipliers may not exist. Direct checks of $T$ and $\Phi$ decide feasibility in the original problem.

- For a triangle with successive weights $a,b,c$ the coordinates are $(ac,ab,bc)/\sqrt{abc}$. An edge of weight $d$ from the first vertex gives a new coordinate with numerator $bd$. A further edge of weight $e$ from this new vertex gives numerator $ace/d$, after which we clear denominators. If the other two vertices form a separate edge of weight $r$, both endpoints equal $\sqrt r$ by the equality condition for trees.
- For a 5-cycle with successive weights $a,b,c,d,e$ the coordinates are $(ace,abd,bce,acd,bde)/\sqrt{abcde}$. By rotation and reversal we can require $a$ to be smallest and $b\le e$.

The program represents the component with an odd cycle by $v/\sqrt D$. A separate edge adds two entries $\sqrt r$, and otherwise $r=0$. Write $s=\sum v_i$, so $T=s/\sqrt D+2\sqrt r$. Isolating the cross term gives

```math
u=P^2D-Q(s^2+4rD),\qquad
T^2\le U\iff u\ge0\ \text{and}\ u^2\ge(4Qs)^2rD .
```

In the connected case, if $s^2-\sum v_i^2<2MD$ then even the sum of unrounded products is below $M$. For all remaining candidates we compute each edge weight by integer division and integer square roots. The program checks that every candidate with $T^2\le U$ and $\Phi\ge M$ has $T^2=U$, then multiplies each coordinate by $\sqrt Q$ and verifies that the numerator vectors and $\Phi$ agree exactly with the two tables. This proves minimality and completeness.

Only the Python standard library is needed. Run with assertions enabled. The two lines, for $M=49$ and $M=357$ respectively, should read `OK 2 3` and `OK 5 7`. The numbers on each line are the exact optimizer count and the total optimizer count.

~~~python
from itertools import product, combinations
from math import isqrt

def verify(M, P, Q, L, H, expected):
    R = range(L+1, H)
    found = set()

    def check(D, v, r=0):
        s = sum(v)
        u = P*P*D - Q*(s*s + 4*r*D)
        if u < 0 or u*u < (4*Q*s)**2*r*D:
            return
        if r == 0 and s*s - sum(t*t for t in v) < 2*M*D:
            return
        w = sum(t*z//D for t,z in combinations(v, 2))
        if r:
            w += r + 2*sum(isqrt(r*t*t//D) for t in v)
        if w < M:
            return
        assert u*u == (4*Q*s)**2*r*D
        z = [Q*t*t for t in v] + [Q*r*D]*(2 if r else 0)
        a = [isqrt(t//D) for t in z]
        assert all(t == D*k*k for t,k in zip(z,a))
        found.add((w,tuple(sorted(a))))

    for a,b,c in product(R, repeat=3):
        D = a*b*c
        v = (a*c, a*b, b*c)
        if min(v)**2 <= L*D or max(v)**2 >= H*D:
            continue
        for d in R:
            check(D, v, d)
            if not L*D < (b*d)**2 < H*D:
                continue
            for e in R:
                check(D, v+(b*d,b*e))
                check(D, v+(b*d,c*e))
                check(D*d*d, (a*c*d,a*b*d,b*c*d,b*d*d,a*c*e))

    for a in R:
        for b,c,d in product(range(a, H), repeat=3):
            for e in range(b, H):
                check(a*b*c*d*e, (a*c*e,a*b*d,b*c*e,a*c*d,b*d*e))
    assert found == expected
    print("OK", sum(w == M for w,v in found), len(found))

low = {(49, (5-j,5,5,5,5+j)) for j in (1,2)}
low.add((50, (5,5,5,5,5)))
verify(49, 25, 5, 0, 13, low)

high = {(357, (35-j,35,35,35,37+j)) for j in range(1,6)}
high |= {(358, (35,35,35,35,37)), (358, (35,35,35,36,36))}
verify(357, 177, 35, 21, 53, high)
~~~

Earlier calculations at $M=357$ checked [nine graph types](../lab/math_ai/theory/fixed_n5_basic_kkt_topology_atlas_audit.py). Each of the three five-vertex tree types had $31^4$ weight assignments and each of the four connected odd-cycle types had $31^5$. The two disconnected types required separate comparisons of quadratic radicals. The [verification script](../lab/math_ai/certificates/fixed_n5_m357_platform_audit.py) checks only the absence of feasible vectors with smaller sum and uses data available only in the local historical archive. The program above requires none of these data.

### Completeness of the 45 adjacent equalities

To prove $g_5(M)<g_5(M+1)$, it suffices to give a vector satisfying $\Phi\ge M$ whose sum is strictly below some lower bound for $g_5(M+1)$. To establish equality we give a common upper bound and prove that $g_5(M)$ is at least that large. We treat even and odd targets separately.

If $g_5(M)<g_5(M+1)$, all optimizers have $\Phi=M$. The remaining 45 targets are left endpoints of plateaus and each also has an exact optimizer. For $M\le49$ this follows from the full enumeration. In the other cases start from a right-endpoint optimizer with four equal entries and adjust one of them together with the fifth entry. See the [construction decreasing the objective by 1 at fixed sum](when-dimension-matters.md).

#### Positive even targets via four equal entries

Write $M=2N$. Choose a positive integer $a\equiv N\pmod2$ and let $c=(N-3a)/2\ge0$. Four entries equal to $\sqrt a$ and one equal to $c/\sqrt a$ give $\Phi=M$ and

```math
T^2=5N+\frac{(N-5a)^2}{4a}.
```

For $N\ge14$ choose the integer $a$ of the same parity as $N$ nearest to $N/5$. Then $a\ge2$, $|N-5a|\le4$ and $c\ge0$, so $T^2<5N+5/2\le g_5(M+1)^2$. Substituting $N=1,\ldots,13$ individually, the same criterion covers every positive even target except $M=2,4,8,18$. The four exceptions are handled by exhaustive enumeration of demand graphs.

#### Sufficiently large odd targets via three equal entries

Take the vector $(a,a,a,a+u,a+v)/\sqrt a$ and set $s=u+v$ and $k=\lfloor uv/a\rfloor$. Expansion edge by edge gives

```math
M=10a+4s+k,\qquad T^2-\tfrac52M=s^2/a-\tfrac52k.
```

For $4a\le s^2<5a$ choose integers $u,v$ as nearly equal as possible, requiring nonnegative entries, i.e. $a+u,a+v\ge0$. Then $uv=\lfloor s^2/4\rfloor$, so $a\le uv<2a$, $k=1$ and $T^2<\tfrac52(M+1)$.

First take $s>0$. For $a\ge466$ we have $\sqrt{5a}-2\sqrt{a+2}\ge5$ with increasing left side. Replacing $a$ by $a+2$ raises $10a$ by 20, equivalent to increasing $s$ by 5. By the inequality above, the first allowed $s$ in the next interval plus 5 exceeds the last allowed $s$ in the previous interval by at most 1. Thus values of $a$ of a given parity cover targets consecutively within their residue class. For $a=466,467$ the starting points are 4837 and 4847, covering the two odd classes modulo 4. This handles all odd $M\ge4847$.

Enumerating both signs of $s$ extends the result to all odd $M\ge4049$. Only the 399 intermediate odd numbers need checking below, with no historical data required.

~~~python
from math import isqrt
covered = set()
for a in range(1,505):
    h = isqrt(5*a-1)
    for s in range(-h,h+1):
        if s*s >= 4*a and a+s//2 >= 0:
            covered.add(10*a+4*s+1)
assert set(range(4049,4847,2)) <= covered
~~~

#### The other odd targets require several constructions and finite enumeration

Earlier calculations first tried vectors with a common denominator, 5-cycles, triangles with tails and other constructions, then compared them with a lower bound on $g_5(M+1)$. For example, at $M=4047$ take $(369,369,369,387,388)/\sqrt{350}$. Its squared sum $1882^2/350<10120$ is strictly below the continuous lower bound on $g_5(4048)^2$.

Resolving the remaining 87 odd numbers individually gives 42 strict increases and 45 adjacent equalities. For equality at smaller targets, enumerate all integer demands on the ten edges. For larger targets use the deviation bound to confine the weights of integral-product edges to a finite interval and enumerate all possible graphs of positive multipliers on five vertices. The case $M=357$ above illustrates this.

**Order of verification.** First check [coverage of the odd intervals](../lab/math_ai/theory/fixed_n5_eventual_all_steps_audit.py), then the [5-cycle construction](../lab/math_ai/certificates/fixed_n5_odd_cycle_batch_audit.py) and individual proofs, and finally the [classification summary](../lab/math_ai/certificates/fixed_n5_complete_step_classification_audit.py) for the partition of the remaining 87 targets. The summary reads earlier results of full, connected and disconnected graph enumerations and cannot by itself verify the minimum sum at each target.

## Minimum sums and optimizer counts for the first 36 targets in dimension six

The second column gives **the square of the minimum sum**. For example, $g_6(17)^2=48$, so $g_6(17)=\sqrt{48}=4\sqrt3$. This target has eight optimizers, four satisfying $\Phi=17$.

| Target $M$ | $g_6(M)^2$ | Exact optimizers | All optimizers |
|---:|---:|---:|---:|
| 1 | 4 | 1 | 1 |
| 2 | 8 | 2 | 2 |
| 3 | 9 | 1 | 1 |
| 4 | $25/2$ | 1 | 1 |
| 5 | 16 | 1 | 2 |
| 6 | 16 | 1 | 1 |
| 7 | $64/3$ | 2 | 2 |
| 8 | 24 | 1 | 1 |
| 9 | $49/2$ | 1 | 1 |
| 10 | 25 | 1 | 1 |
| 11 | 32 | 1 | 3 |
| 12 | 32 | 2 | 2 |
| 13 | 36 | 1 | 3 |
| 14 | 36 | 1 | 2 |
| 15 | 36 | 1 | 1 |
| 16 | $81/2$ | 1 | 1 |
| 17 | 48 | 4 | 8 |
| 18 | 48 | 4 | 4 |
| 19 | 49 | 1 | 2 |
| 20 | 49 | 1 | 1 |
| 21 | $225/4$ | 6 | 6 |
| 22 | $169/3$ | 2 | 2 |
| 23 | $121/2$ | 2 | 4 |
| 24 | $121/2$ | 1 | 2 |
| 25 | $121/2$ | 1 | 1 |
| 26 | 64 | 1 | 1 |
| 27 | $841/12$ | 1 | 1 |
| 28 | 72 | 3 | 5 |
| 29 | 72 | 1 | 2 |
| 30 | 72 | 1 | 1 |
| 31 | 80 | 1 | 1 |
| 32 | 81 | 4 | 5 |
| 33 | 81 | 1 | 1 |
| 34 | $169/2$ | 1 | 2 |
| 35 | $169/2$ | 1 | 1 |
| 36 | $361/4$ | 3 | 3 |

If $g_6(M)=g_6(M+1)$, the optimizers for the next target are exactly the inexact optimizers for the current one. Thus subtracting the next row's total optimizer count from this row's gives the current exact optimizer count. If $g_6(M)<g_6(M+1)$, the two counts in this row agree. For example, $g_6(28)=g_6(29)=g_6(30)=6\sqrt2$, and the totals are 5, 2 and 1, giving exact counts 3, 1 and 1.

Take $M=30$. In dimension six the unique optimizer consists of six copies of $\sqrt2$. In [unrestricted dimension](../03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md) one entry can be split into two copies of $1/\sqrt2$. The minimum sum and the objective are unchanged, but the exact optimizer count rises from 1 to 2.

### Which table entries depend on enumeration?

For $M=1,\ldots,29$ and $31,32$, enumerate all nonnegative integer demands of total $M$ on the fifteen edges of six vertices. Lower bounds from partitions reduce the $`636\,660\,496\,020`$ labeled weak compositions to $`3\,720`$ nonisomorphic graphs requiring solution. For graphs attaining the bound, verification uses exact vectors of radicals and nonnegative multipliers. For the others, dual lower bounds and logarithmic computations with error bounds prove that their minima strictly exceed the candidate. Different demand graphs can give the same sorted vector, so remove duplicates before counting.

Results for targets 30 and 33 can be recovered from all optimizers for smaller targets. Among the five optimizers at $M=28$, three have $\Phi=28$, one has $\Phi=29$ and one has $\Phi=30$. The last vector consists of six copies of $\sqrt2$. Hence $g_6(30)^2=72$ and the vector attaining equality is unique. At $M=32$ four optimizers have $\Phi=32$, including $(0,1,2,2,2,2)$. The fifth optimizer $(1,1,1,2,2,2)$ satisfies $\Phi=33$, hence $g_6(32)=g_6(33)=9$, and it is the unique optimizer at 33.

**A correction to the old table.** For each graph strictly excluded, the verification program records the excess of its lower bound over the candidate. The smallest excess for [targets 1–29](../lab/math_ai/certificates/fixed_n6_full_enum_1_29_audit.py) is about 0.00555. Among [targets 31 and 32](../lab/math_ai/certificates/fixed_n6_full_enum_31_32_audit.py) the excess at $M=31$ is about 0.00186, smaller but still positive. Both ranges use exact comparisons in the original table. The approximations are for display only.

### Equal-sum constructions for targets 23, 24 and 25 and a generalization

Take an integer $a\ge2$ and set $M_a=15a-5$ and $T_a=(6a-1)/\sqrt a$. Divide the six numerators in each row by $\sqrt a$. All three vectors have sum $T_a$.

| Numerators | $\Phi(x)$ |
|---|---:|
| $(a-1,a,a,a,a,a)$ | $M_a$ |
| $(a+1,a-2,a,a,a,a)$ | $M_a-1$ |
| $(a+1,a-1,a-1,a,a,a)$ | $M_a-2$ |

Write each numerator as $a+d_i$. In every row $\sum d_i=-1$, so $\Phi=M_a+\sum_{i<j}\lfloor d_id_j/a\rfloor$. The final corrections in the three rows are 0, $-1$ and $-2$, respectively. For $a=2$ the rows give exact optimizers for targets 25, 24 and 23 in that order.

**The first row is optimal for all $a\ge2$.** If $T\le T_a$ and $\Phi\ge M_a$, every balanced cut into triples has weight at most $\lfloor T_a^2/4\rfloor=9a-3$, while their average is at least $3M_a/5=9a-3$. Hence $\Phi=M_a$ and every such cut has weight $9a-3$.

The average internal weight over all triples is $M_a/5=3a-1$. Suppose every triple had the same internal weight. Fix two vertices $i,j$ and append either $i$ or $j$ to the same pair of other vertices. Then $w_{iu}-w_{ju}+w_{iv}-w_{jv}=0$, where $w_{ij}=\lfloor x_ix_j\rfloor$ and $u,v$ are any two distinct remaining vertices. The four differences $w_{iu}-w_{ju}$ thus have all pairwise sums zero, so all vanish. Repeating for every pair $i,j$ makes all edge weights equal, contradicting $15\nmid M_a$.

Some triple therefore has internal weight at least $3a$. By the continuous three-dimensional bound its coordinate sum satisfies $A\ge3\sqrt a$. The weight across the cut to the remaining triple is $9a-3$, so

```math
T\ge A+\frac{9a-3}{A}\ge3\sqrt a+\frac{9a-3}{3\sqrt a}=T_a .
```

This proves $g_6(M_a)=T_a$. The last two rows give vectors with $T=T_a$ satisfying $\Phi=M_a-1$ and $\Phi=M_a-2$, respectively. Equality of the three adjacent minimum sums for general $a$ still requires excluding $g_6(M_a-2)<T_a$.

## Equal minimum sums at targets 34 and 35 in dimension six

We give an analytic proof. The table lists both optimizers for target 34 up to permutation. The first is exact, and the second is also an exact optimizer for target 35.

| Numerators, all divided by $\sqrt2$ | $\Phi(x)$ | $T(x)$ |
|---|---:|---|
| $(2,2,2,1,2,4)$ | 34 | $13/\sqrt2$ |
| $(2,2,2,2,2,3)$ | 35 | $13/\sqrt2$ |

For minimality and completeness it suffices to prove that every six-tuple satisfying $T\le13/\sqrt2$ and $\Phi\ge34$ agrees up to permutation with some row of the table.

### Balanced cut bound and total crossing weight

Split the six coordinates into triples of sums $A,B$. A given edge crosses a uniformly random balanced cut with probability $3/5$, so for some cut the nine crossing edges have total weight at least $\lceil34\cdot3/5\rceil=21$. On the other hand,

```math
21\le AB\le T^2/4\le169/8=21+1/8.
```

Thus the cut weight is exactly 21 and the nine products have total fractional part at most $1/8$. From $A+B\le13/\sqrt2$ and $AB\ge21$ both $A,B$ belong to $[3\sqrt2,7/\sqrt2]$.

### The crossing weight matrix has identical rows or identical columns

First we show that every pairwise product is below 8. Write $V=\sum_i(x_i-T/6)^2$. Since the sum of unrounded products is at least 34,

```math
V\le 5T^2/6-68\le29/12.
```

For any two entries let $z$ be the sum of their deviations. The other four deviations sum to $-z$, so $V\ge z^2/2+z^2/4$. The two entries sum to at most $13/(3\sqrt2)+\sqrt{29}/3<5$ and have product at most $25/4<8$.

Denote the two triples by $x_1,x_2,x_3$ and $y_1,y_2,y_3$. Every second-order minor of the real matrix $(x_i y_j)$ vanishes. Floor the four selected entries one at a time. Each changes the minor by at most its fractional part times the diagonally opposite entry. Hence the total change is strictly less than $8\cdot(1/8)=1$. The resulting minor is integral, so it is still zero.

The integer matrix has no zero row. Otherwise $x_i B\le1/8$ for that row and thus $x_i\le1/(24\sqrt2)$. Its product with any entry would be below 1, so $\Phi$ would come entirely from the other five entries and be at most $(2/5)T^2\le169/5<34$, a contradiction. The argument for a zero column is identical.

Hence the matrix has rank 1 and all its entries are positive. Divide a row by its greatest common divisor to obtain a primitive positive integer triple $b$. Every row is a positive integer multiple of this triple, since the denominator of a reduced rational multiplier giving integral entries must divide the greatest common divisor of all three entries. Thus the matrix has entries $a_i b_j$ and

```math
\left(\sum_i a_i\right)\left(\sum_j b_j\right)=21.
```

Both factors are at least 3, so they must be 3 and 7. Interchanging sides if needed, take $a=(1,1,1)$ and $b_1+b_2+b_3=7$.

### Equality conditions and all optimizers

Set $t=\min_i x_i$. Since $y_j\ge b_j/t$ gives $B\ge7/t$, we have $t\ge\sqrt2$. Each row of the crossing weights sums to 7, so $x_i B\le7+1/8$. From $B\ge3\sqrt2$ we obtain $x_i<\sqrt3$. Hence the internal weight of the $x$ group is at most 6, and that of the $y$ group is at least $34-21-6=7$.

If every pair satisfied $y_jy_h<b_jb_h/2$, each floor would be at most $(b_jb_h-1)/2$. Among partitions of 7 into three positive integers, $\sum_{j<h}b_jb_h$ has maximum 16 at $(2,2,3)$. The internal weight would be at most $(16-3)/2<7$, a contradiction. Thus at least one pair satisfies

```math
y_j/b_j+y_h/b_h\ge2\sqrt{\frac{y_jy_h}{b_jb_h}}\ge\sqrt2 .
```

Every term $y_i/b_i-1/t$ is nonnegative and $b_i\ge1$. Including the excess of this pair in $B$ gives $B\ge7/t+\sqrt2-2/t$. Hence

```math
T\ge 3t+5/t+\sqrt2\ge13/\sqrt2 .
```

The last expression increases strictly for $t\ge\sqrt2$. Equality requires $t=\sqrt2$, every $x_i=\sqrt2$ and every $y_j=b_j/\sqrt2$. The only partitions of 7 into three positive integers are $(1,1,5),(1,2,4),(1,3,3),(2,2,3)$. The corresponding internal weights are 4, 7, 6 and 8, respectively. Only the second and fourth satisfy $\Phi\ge34$, giving precisely the two rows above.

Thus $g_6(34)=g_6(35)=13/\sqrt2$. Both targets have one exact optimizer and their total counts are 2 and 1, respectively. The cut bound $g_6(36)^2\ge88$ gives $g_6(36)>g_6(35)$.

## The three optimizers for target 36 in dimension six

**$g_6(36)=19/2$.** The table lists all three exact optimizers in descending coordinate order. Divide all six numerators of each row by 2.

| Numerators | Internal weight of first triple | Crossing weight | Internal weight of last triple |
|---|---:|---:|---:|
| $(4,4,4,4,3,0)$ | 12 | 21 | 3 |
| $(4,4,4,4,2,1)$ | 12 | 21 | 3 |
| $(4,4,4,3,2,2)$ | 12 | 21 | 3 |

Here is a small computer-assisted proof. The first row has only five positive entries, so the enumeration must allow zero edge weights.

### Screening edge weight matrices to obtain three candidates

Suppose $T\le19/2$ and $\Phi\ge36$. Every cut has weight at most $\lfloor T^2/4\rfloor\le22$. If $\Phi\ge37$, averaging over all balanced cuts into triples yields a cut of weight at least $\lceil 3\cdot37/5\rceil=23$, a contradiction. Thus $\Phi=36$.

The previous deviation calculation gives $V\le5T^2/6-72\le77/24$. Any two entries sum to at most $T/3+\sqrt{4V/3}\le19/6+\sqrt{77/18}<2\sqrt7$. Thus every pairwise product is less than 7. Arrange the six entries in descending order and put the edge weights in the strictly upper triangular part of a matrix. Each row and column is nonincreasing.

1. Fill the fifteen cells with values from 0 to 6 totaling 36. This gives 17,596 tables.
2. Check every partition, requiring cut weight at most 22. This leaves 40 tables.
3. Apply the [integer lower bound and verification program in the proof for target 31](../03-unrestricted-dimension/01-minimum-sum/targets-31-to-36.md) with $D=10^6$. For 37 tables the lower bound for $DT$ is at least 9,566,542, strictly above 9,500,000.
4. The remaining tables read by rows are `44430 4430 430 30 0`, `44421 4421 421 21 0` and `44322 4322 322 11 1`. The first group of digits gives the weights between the first coordinate and the last five, the second those between the second coordinate and the last four, and so on.

### Each candidate table determines a unique vector

In each table all edges within the first triple have weight at least 4. Thus each pair of coordinates there sums to at least 4, and adding gives $B\ge6$ for the sum of the first three entries. The cut weight to the other triple is 21, so

```math
T\ge B+\frac{21}{B}\ge6+\frac{21}6=\frac{19}2.
```

The function on the right is strictly increasing for $B\ge6$. Equality requires the first three entries all to be 2 and the nine crossing products all to be integral. Thus the last three entries equal the corresponding crossing weights divided by 2, giving row by row the three solutions above. Each satisfies $\Phi=36$, so the exact and total optimizer counts both equal 3.

## Infinitely many adjacent equalities in dimension seven

In dimension seven, if $M$ is sufficiently large and has residue 0 or 1 modulo 3, then $g_7(M)<g_7(M+1)$. Residue 2 behaves differently. For every positive integer $m$ we have

```math
g_7(21m-1)=g_7(21m)=7\sqrt m.
```

Seven copies of $\sqrt m$ give $\Phi=21m$. Replace two entries by $(m-h)/\sqrt m,(m+h)/\sqrt m$ with $h$ a positive integer and $h^2\le m$. Then $\Phi=21m-1$. These are all the exact optimizers at $21m-1$, numbering $\lfloor\sqrt m\rfloor$. Including the equal-coordinate vector adds 1 to the total optimizer count. For example, $g_7(83)=g_7(84)=14$, with exact counts 2 and 1 and total counts 3 and 1, respectively.

[Adjacent equalities and equality conditions in dimension seven](adjacent-equalities-in-dimension-7.md) proves that for any seven nonnegative real numbers, if the sum $K$ of floored pairwise products has residue 2 modulo 3, the square of the sum of the coordinates is at least $7(K+1)/3$. Earlier work checked only $K=2,5,\ldots,41$. Pairings on four vertices and two sets of planar vectors now give a unified proof for all cases.

[Strict increase criteria by residue class](when-dimension-matters.md) · [Maxima for real and integer vectors compared](integral-sums-and-integer-optimizers.md) · [Earlier computational records](../lab/historical-data.md) · [Conjectures and progress](../conjectures-and-results.md)
