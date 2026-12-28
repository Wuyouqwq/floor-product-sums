# How many coordinates does an optimizer use?

Fix $0\lt c\lt1$. Write $C(k)=k(k-1)/2$ and choose $C(k)\lt M\le C(k+1)$.
Minimize the sum of a finite list $x$ of nonnegative reals under
$`\sum_{i\lt j}\lfloor x_ix_j+c\rfloor\ge M`$. Ignore zeros and order.
Write $n(x)$ for its number of positive entries and $v(x)$ for the
number of **distinct** positive entries. We use the
[all-target classification](../all-targets.md), including its
computer-assisted parts.

At $M=38$ and $c=10^{-6}$ the unique optimizer has six coordinates,
four values and only two multiplicities that can vary in its family.
In actual coordinates it is
```math
\frac{1}{\sqrt{6-c}}(6-c,6-c,4-c,3-c,3-c,2-c).
```
At $M=15263$ and the same shift, nine optimizers all have 76 entries.
With $u_i=(i-c)/\sqrt{6-c}$ two examples are
```math
(u_6^{[71]},u_1^{[5]})\quad\text{and}\quad
(u_6^{[69]},u_4,u_3^{[2]},u_2^{[3]},u_1).
```
Both cost $(431-76c)/\sqrt{6-c}$. The first scores 15265 and the
second scores 15263. Keeping one representative can therefore hide
an optimizer using five values.

### What a positive shift reveals about the original problem

The minimum can vary continuously while most of the optimizers
disappear. Take $M=623063=C(1117)-223$. At zero shift the minimum
is 1117. The [triangular-number classification](../../../03-unrestricted-dimension/01-minimum-sum/near-triangular-numbers.md)
gives **30,487,224** minimizers up to permutation and zeros.
Of these, **1,023,968** score exactly 623063. To reproduce the two
counts, let $P(j)$ count partitions of $j$ into the positive
triangular numbers $1,3,6,\ldots$. They are $\sum_{j=0}^{223}P(j)$
and $P(223)$, respectively. For **every** $0\lt c\lt1$ the
[integer-minimum theorem](../stability/infinitesimal-one.md) leaves
only 1117 copies of $\sqrt{1-c}$. They score 623286.

At zero shift the number of distinct values among all optimizers is
itself unbounded. Pick any $r\ge2$, set $D=\binom{r+1}3$, and take
$K\ge5D+2$. Use one copy of each of $2,\ldots,r$ and enough ones
to sum to $K$. This scores $C(K)-D$ since
$\sum_{j=2}^r C(j)=D$. The [near-triangular count](../../../03-unrestricted-dimension/02-counts-and-inverse-questions/counting-exact-optimizers.md)
shows it minimizes the sum at this target. Once $`c>0`$ the unique
optimizer for the same target again has just one value.

There is a second way a tie can break. In an integer test with fixed
label sum $p$, a list of length $n$ costs $(p-cn)/\sqrt{d-c}$.
The score of a digit pair stays fixed for sufficiently small shifts.
At zero all qualifying lengths have the same price. For positive
$c$ only the longest qualifying partitions can win at this index.
Different partitions of that same length can still tie, as at 15263.

## 1. Inside the 36 families

Use the [displayed cover](two-multiplicities.md) in the range
$0\lt c\lt c_{30}$ where [all 36 are necessary](../closure.md).
A family has the form $`Y\cup u^{[m]}\cup v^{[r]}`$, with fixed
$Y,u,v$ once $c$ is given. The two integers $m,r$ may vary.
For [an example from every family](#4-one-exact-example-from-each-of-the-36-families)
see Section 4. The following table counts the largest number of
distinct entries available in the indicated parametrization.
The six isolated lists are counted as given. Neither free value
has to occur in a particular representative.

| Part of the cover | Two values | Three values | Four values | Total |
|:---|---:|---:|---:|---:|
| Integer rows $2,3,5,6,7$ | 5 | 5 | 9 | 19 |
| Stable and fixed tails | 2 | 8 | 1 | 11 |
| Exceptional targets $2,8,11,17,31,213$ | 1 | 5 | 0 | 6 |
| Total | **8** | **18** | **10** | **36** |

For example an integer row with free digits $6,4$ and fixed word
$233$ gives $n=m+r+3$ and at most four values. For the first 30
families the number of fixed entries $`|Y|=0,1,2,3,4,5`$ occurs
respectively $7,7,8,5,2,1$ times. The six isolated lists have lengths
$3,4,5,6,7,12$, respectively. This distribution describes one
optimal cover. Different covers may group tied representatives differently.
The [first target forcing all 36](first-thirty-six.md) involves a list
of length asymptotic to $0.3922935329\ldots/c$.

## 2. Distinct values, with and without a choice among ties

For each $c$, define
```math
D(c)=\max_{M\ge1}\min_{x\ {\rm optimal\ at}\ M} v(x),\qquad
A(c)=\max_{M\ge1}\max_{x\ {\rm optimal\ at}\ M} v(x).
```
Here are the sharp answers. Let $\gamma,\alpha,\beta$ be the smallest
positive roots of the indicated polynomials, in increasing order.

| Root | Polynomial | Approximate value | Witness $M$ |
|---|:---|---:|---:|
| $\gamma$ | $357-186233c+94531c^2-10575c^3$ | .001918821996555 | 21334 |
| $\alpha$ | $45c^3-396c^2+685c-6$ | .008803887051508 | 38 |
| $\beta$ | $-86+7967c-1320c^2$ | .010813902528432 | 785 |

| Shift | $D(c)$, enough for one optimizer | $A(c)$, maximum among all optimizers |
|:---|---:|---:|
| $0\lt c\le\gamma$ | 4 | 5 |
| $\gamma\lt c\lt\alpha$ | 4 | 4 |
| $\alpha\le c\le\beta$ | 3 | 4 |
| $\beta\lt c\lt1/3$ | 3 | 3 |
| $c=1/3$ | 2 | 3 |
| $1/3\lt c\lt1$ | 2 | 2 |

**The lower bounds.** The [small lists](../nearcritical/small-ties.md)
at 2 and 11 force two values throughout and three values below $1/3$,
respectively. At $1/3$ the three-value list at 11 ties six equal terms.
For [38](../plusone/ninth-row.md) the switch from four values to two
occurs when
```math
(24-6c)/\sqrt{6-c}=(17-9c)/\sqrt{3-c},
```
giving $\alpha$. At 785 two lists with label counts
$(0,1,2,2,0,14)$ and $(0,2,2,0,0,15)$ in row 6 have price
$(100-19c)/\sqrt{6-c}$. They tie 41 copies of $\sqrt{1-c}$ at $\beta$.
At 21334 the five-value list has counts $(1,3,2,1,0,82)$ in row 6.
Its price $(509-89c)/\sqrt{6-c}$ meets $(360-136c)/\sqrt{3-c}$
at $\gamma$. The comparisons to all other tests are below.

**The upper bounds.** The [36-family construction](one-table.md)
always supplies a representative with at most four values. Its
exchange for larger shifts preserves that bound. Through 66 the
[small tables](../all-targets.md#3-the-first-66-targets) give at most
four values, with four possible only at 38. For $c\ge1/3$ those tables
give at most two apart from the tie at 11 just described. For $`M>66`$
and $c\ge1/3$ only equal entries minimize, by the
[large-shift classification](../nearcritical/finite-window.md) and
[endpoint ties](../tailopt/exact-targets.md).

For $`M>66`$ all minimizers use at most three values when $ck\ge1.91$
or $c\ge1/20$ by [Section 4 of the theorem](../all-targets.md#4-proof-of-completeness-for-m66).
In the remaining region the only four-value possibilities are the
mixed tail $G$ and integer rows $5,6,7$, including any five-value
possibilities in those rows. For $c\ge0.0088$ it suffices to check
$k\le217$. The following exact comparison on the entire closed
interval $`[0.0088,1/20]`$ leaves only the tied row at 785. Its
comparison against every other nonconstant test holds from zero to
$0.011$. Use the [polynomial sign test](count_below.py) from the
parent directory. The final comparison with 41 equal entries is just
the quadratic for $\beta$.

~~~python
from sharp.all_paths import early
from sharp.count_below import C, less, S
from sharp.longest import longest

a, b = 88*S//10000, S//20
exceptions = []
for M in range(67, C(218)+1):
    tests = early(M)
    for y in tests:
        d, p, w, n = y
        if w == "G":
            sizes = (4,)
        elif w == "I" and d >= 5:
            sizes = tuple(sum(t > 0 for t in v) for v in longest(d,p,M))
        else:
            continue
        if max(sizes) >= 4 and not any(
            x != y and less(x,y,a,b) for x in tests
        ):
            exceptions.append((M,y,min(sizes),max(sizes)))
y = (6,100,"I",19)
assert exceptions == [(785,y,3,4)]
assert all(less(y,x,0,11*S//1000) for x in early(785)
           if x != y and x[0] != 1)
print(exceptions)
~~~

### When a fifth value can appear

The [longest partitions](longest-ties.md) in rows 5 and 7 use at most
two different internal digits, and in row 6 only $2,3,4$. The two other
possible digits are 1 and $d$. Thus five values require row 6 and
all of $1,2,3,4,6$. There are just two candidate forms. A form is
optimal precisely if its row attains the minimum in the full comparison.

| Target $M$ | Index $p$ | Length | Counts at digits $1,\ldots,6$ |
|:---|:---|:---|:---|
| $3R^2-1$ | $6R+3$ | $R+4$ | $(1,2,2,1,0,R-2)$ |
| $3R^2+2R-2$ | $6R+5$ | $R+5$ | $(1,3,2,1,0,R-2)$ |

Both score exactly $M$. Here $R\ge5$ since smaller possibilities
are excluded by the first 66 targets. To see exhaustiveness use the
[finite reduction](longest-ties.md#2-finite-reduction-in-all-three-parameters)
with $p=6r+U$. For $r\ge6$ the internal profiles and positivity of
the main count stabilize, since the number of displaced main entries
is at most five. For $U\ge13$ the explicit large-$U$ table has no
three distinct internal digits. At smaller $U$ the winning bonus
satisfies $1-U\le b\le3$. In the two sets below put $R=r+1$ and $R=r$,
respectively.

~~~python
from sharp.longest import longest
from sharp.count_below import C
hits=set()
for r in range(7):
    for U in range(14):
        p=6*r+U
        for b in range(1-U,4):
            M=6*C(r)+r*U+b
            if M <= 0:
                continue
            for v in longest(6,p,M):
                h=p-sum(v)-5*r
                if 0<=h<5 and sum(t>0 for t in v)==5:
                    hits.add((r,U,h,b,v))
assert hits=={(r,9,4,2,(1,2,2,1,0,r-1)) for r in range(2,7)} | \
             {(r,5,0,-2,(1,3,2,1,0,r-2)) for r in range(3,7)}
print(sorted(hits))
~~~

The first five-value optimizer occurs at **15263**, the example at
the start. It wins at $c=10^{-6}$ by the next check. At
$c\ge0.00191$ a five-value optimizer must have $k\le999$ by the
moving boundary. All smaller targets than 15263 can be tested on
the whole interval $`[0,1/20]`$. The two forms through $C(1000)$
have $R\le409$. The only survivor of the stated exclusions is 21334.
At this target the cubic comparison gives the endpoint $\gamma$.
It has only one root in $`[0,1/20]`$ by differentiation.

~~~python
from sharp.all_paths import early
from sharp.count_below import C, less, S
from sharp.longest import longest
miss = []
for R in range(5,410):
    for M,p,N in ((3*R*R-1,6*R+3,R+4),
                  (3*R*R+2*R-2,6*R+5,R+5)):
        if M > C(1000):
            continue
        y = (6,p,"I",N)
        tests = early(M)
        assert y in tests
        a = 0 if M < 15263 else 191*S//100000
        if not any(x != y and less(x,y,a,S//20) for x in tests):
            miss.append((M,y))
assert miss == [(21334,(6,509,"I",89))]
y=(6,509,"I",89)
for x in early(21334):
    if x not in (y,(3,360,"I",136)):
        assert less(y,x,0,S//500), x
from sharp.all_paths import point
y=(6,431,"I",76)
assert y in early(15263)
assert all(point(y,x,1,10**6)<0 for x in early(15263) if x!=y)
~~~

### Which of these lists also maximize the score?

The [forward problem](../../forward/19-main.md) fixes a sum bound $t$
and asks for the maximum $F_c(t)$. At a jump write $B=F_c(t)$, so
$F_c(t^-)\lt B$. Then $`S_c(B)=t\lt S_c(B+1)`$. Thus the forward
maximizers at the jump are exactly the inverse minimizers for **$B$**.
For a target $M$ skipped by the jump, keep only those minimizers
at $S_c(M)=t$ that actually score $B$. At $c=10^{-6}$ the nine lists
for 15263 split into five scoring 15263, three scoring 15264 and one
scoring 15265. Only the last maximizes the score at that sum.

In fact **no five-value inverse minimizer can maximize the forward
score at its own sum**. In both forms above replace the unique
digit pair $(1,4)$ by $(2,3)$. This preserves the sum and length.
Against each remaining digit $2,3,6$ the two contributions still
sum to $1,2,5$, respectively. The pair itself now scores one instead
of zero. These ordinary digit scores remain valid throughout the
five-value range by the [pair calculation](one-table.md#2-two-index-choices-really-suffice).

Consequently the **maximum** number of distinct positive values in
any forward maximizer at any jump, for fixed $c$, is
```math
\begin{cases}
4 & 0\lt c\lt\beta,\\
3 & \beta\le c\lt1/3,\\
2 & 1/3\le c\lt1 .
\end{cases}
```
The witnesses are 785, 11 and 2. Below $\beta$ both lists at 785
score 785. At $\beta$ their sum also buys 820, and the exclusion
above leaves no other four-value candidate. At $1/3$ the three-value
list at 11 ties a list scoring 15. The small tables show that this
is the only three-value possibility there. If we may select **one**
forward maximizer per jump, the sharp bound is $D(c)$, since its
witnesses 38, 11 and 2 are right endpoints in the respective ranges.

Fixing an entire graph changes this question. The [58,323 example](../../results.md#five-values-between-two-jumps)
gives a graph whose unique minimum-sum realization uses five values.
Its sum lies strictly between the jump to 58,323 and the next jump
to 58,325. The first list attaining 58,323 uses only three values.

At a jump the number of optimal weighted graphs, with edge weights
$`\lfloor x_i x_j+c\rfloor`$ and isolated vertices discarded, is also
the number of optimal lists up to permutation and zeros. Indeed, an
isolated positive entry could be removed to lower the sum. If two
distinct realizations of the same graph are aligned vertex by vertex,
their coordinatewise geometric mean still satisfies every positive
edge threshold and has strictly smaller sum by AM–GM. This contradicts
$S_c(B)=t$. The [right-endpoint theorem](../ties.md) therefore gives a
sharp maximum of **six graphs at a jump**.

Inside a plateau this restriction on the number of values disappears.
For any fixed positive shift and sufficiently large $k$, use normalized
sum $k+1/10$ and entries $y_i=1+i/(5k(k+1))$ for $1\le i\le k$.
All pairs score one. The [stable formula](../stable-formula.md) shows
that $C(k)$ is optimal. These $k$ distinct entries and the equal list
give the same graph. A plateau can also admit further graphs as the
sum bound increases, as in the [graph-stabilization problem](../../forward/03-graphs.md).

### One extra point eliminates 741,335 graphs

Set $c=10^{-6}$ and $`k=4\,000\,000`$. Write the total sum as
$`\sqrt{1-c}\,(k+u)`$. Count two graphs as the same if they agree after
relabeling vertices and deleting isolated vertices.

| $u$ | Maximum score | Optimal graphs |
|---:|---:|---:|
| $0$ | $`7\,999\,998\,000\,000`$ | 1 |
| $0.81377888$ | $`7\,999\,998\,000\,000`$ | 741,335 |
| $0.81377889$ | $`7\,999\,998\,000\,001`$ | 1 |

Here $ck=4$, so the [stable component tables](../tailopt/stable-components.md)
apply. Put $d=1/999999$, $a=2+d$, $b=3+2d$ and $p=5+4d$.
The first extra point costs $J=2\sqrt p+b/\sqrt p-5$, strictly
between the last two displayed fractions. To check this, compare
$p(5+u)^2$ with $(2p+b)^2$.

At $u=0.81377888$ the empty tail and the triangle both fit. The three
[remaining types](../../forward/01-zero.md) contribute one graph for
each positive integer $r$ satisfying $F+rd\le u$. Substituting
$`F=1/a,\ 1-1/a,\ p/a+ab/p-3`$ in $\lfloor(u-F)/d\rfloor$ gives
313,778, 313,778 and 113,777 graphs, respectively. Adding the two
fixed graphs gives 741,335.

At $u=0.81377889$ a single graph attains the new maximum. Its
least-sum realization in normalized coordinates consists of
$(\sqrt p,\sqrt p,b/\sqrt p)$ and $k-5$ ones. All previous graphs
are still feasible. Each now falls one point short.

## 3. The actual number of coordinates

**Theorem.** Put $K=k+1$, the least integer with $C(K)\ge M$.
One can always attain the minimum with $n\le K$ positive coordinates.
Every minimizer satisfies the same bound with one exception. At $M=4$
and $c\ge(2\sqrt2-1)/(2\sqrt2+1)$ the list
$`\sqrt{1-c}\,(2,1/2,1/2,1/2,1/2)`$ has length five and ties four equal
entries. The bound $K$ is sharp at every triangular target.

**Proof.** Use normalized entries $`y_i=x_i/\sqrt{1-c}`$ and set
$a_i=(i-c)/(1-c)$, $`Q_i=\sqrt{a_i}`$. The sum of the $y_i$ is at most
$K$ since $K$ ones suffice. For $K\le12$ the result follows by counting
the entries of the small tables, including the endpoint lists.
Assume $K\ge13$.

The four stable tails and every fixed tail in the all-target formula
have average at least one. For $B,D$ and label 4 use
$h+1/h\ge2$ with $h\ge1$ and at least as many high as low entries.
For $A,E$ the only possible shortfall is one $`a_2/Q_5`$, already
compensated by the other entries. For $G$ pair the reciprocals.
The list at 213 has length 12. Thus only integer tests need proof.

Write $`d\in\{2,3,5,6,7\}`$, $s=\sqrt d$, $Q=Q_d$.
For the chosen partition of index $p$ and length $n$ the ordinary
digit score $`B=\sum_{i\lt j}\lfloor b_i b_j/d\rfloor`$ is at least $M$
by the selection rule. Suppose $n\ge K$. Put
```math
V=(p-n)/(d-1),\quad r=\lfloor V\rfloor,\quad
L=(d-1)(V-r),\quad U=p-dr,\quad z=1/(s+1).
```
The normalized price is $n/Q+(Q-1/Q)V\le K$. Hence
$V\le K/(Q+1)\le zK$ and $U\ge n-V\ge Ks/(s+1)$.

We first claim $B\le F_p(V)$, where $F_p(t)=pt-dt(t+1)/2$.
The [integer score table](../cert/integer-menu.md) gives $B\le F_p(r)$
for $d=2,3$ in this range, and $B\le F_p(r)+3L/4$ for $d=5,6,7$
since then $U\ge9$. Equivalently read the maximum bonus at slack $L$
from the [longest-word calculation](longest-ties.md). Here the
allowance in the table is exactly $L$ since
$`dn-p=(d-1)U-dL>0`$. The score bound concerns the ordinary digit
score and is independent of the actual shift. Now
```math
F_p(V)-F_p(r)\ge (n-V-d/2)L/(d-1).
```
This is nonnegative, and for $d\ge5$ the coefficient of $L$ is
at least $3/4$ because $`n-V>8`$ and $d\le7$. This proves the claim.

Substitution of $n\le QK-(Q^2-1)V$ gives
```math
2B\le(d-2)V^2+(2n-d)V
\le K^2/2+dV(V-1)-2(QV-K/2)^2 .
```
If $V\le K/(2s)$ this is at most $3K^2/4$. Otherwise replace $Q$ by
$s$ in the negative square to get an upper bound
$(2sK-d)V-dV^2$. It increases up to $V=zK$ on the interval in use,
giving $K^2(1-z^2)-dzK$. Both bounds are strictly below
$2M\ge K^2-3K+4$. For the second, the gap satisfies
```math
K^2z^2+(dz-3)K+4\ge(Kz-4)^2+K-12\gt 0
```
since $dz=1/z-2+z\ge4-8z$. This contradiction proves $n\lt K$ for
the integer tests.

Finally a normalized pair contributes at most its product, since
products below one contribute zero. Thus at $M=C(K)$, any $n\lt K$
would give $B_c(x)\le K^2(1-1/n)/2\lt C(K)$. Equality for $n=K$
forces all normalized entries to be one. In particular no fixed
finite dimension suffices for all targets.

## 4. One exact example from each of the 36 families

Here $c=10^{-6}$. Read $m,r$ as the multiplicities of the two free
values, in order. Every example minimizes the sum and scores its
target exactly. These are examples for the displayed parametrization.
They need not be the first targets using their rows, and their
lengths do not bound the lengths of other members. A tied representative
is permitted. To recover all minimizers in the original units, run the
[exact query](../queries.md) with the indicated target and shift.

### The integer rows

Write $s_d=\sqrt{d-c}$ and $`u_{d,i}=(i-c)/s_d`$. In row $(d,b,W)$
the free values are $`s_d,u_{d,b}`$. A fixed digit $i$ in $W$ adds one
$u_{d,i}$. Thus $`n=m+r+|W|`$. Row 10 is the six-entry example at 38.

| No. | $d$ | $b$ | $W$ | Example $M$ | $m$ | $r$ | Length $n$ | Distinct $v$ |
|---:|---:|---:|:---|---:|---:|---:|---:|---:|
| 1 | 2 | 1 | – | 4 | 2 | 1 | 3 | 2 |
| 2 | 3 | 1 | – | 7 | 2 | 2 | 4 | 2 |
| 3 | 5 | 1 | – | 4,100 | 40 | 5 | 45 | 2 |
| 4 | 5 | 1 | $23$ | 469 | 13 | 1 | 16 | 4 |
| 5 | 6 | 1 | – | 1,896 | 24 | 10 | 34 | 2 |
| 6 | 6 | 1 | $23$ | 1,897 | 24 | 5 | 31 | 4 |
| 7 | 6 | 1 | $223$ | 15,764 | 71 | 5 | 79 | 4 |
| 8 | 6 | 2 | $33334$ | 1,899 | 22 | 3 | 30 | 4 |
| 9 | 6 | 2 | $3334$ | 534 | 11 | 2 | 17 | 4 |
| 10 | 6 | 4 | $233$ | 38 | 2 | 1 | 6 | 4 |
| 11 | 6 | 2 | $333$ | 15,264 | 69 | 4 | 76 | 3 |
| 12 | 6 | 4 | $2233$ | 4,295 | 36 | 1 | 41 | 4 |
| 13 | 7 | 1 | – | 193,167 | 234 | 10 | 244 | 2 |
| 14 | 7 | 1 | $24$ | 193,168 | 234 | 4 | 240 | 4 |
| 15 | 7 | 1 | $224$ | 3,446,640 | 988 | 26 | 1,017 | 4 |
| 16 | 7 | 4 | $22$ | 193,170 | 232 | 5 | 239 | 3 |
| 17 | 7 | 3 | $5$ | 193,171 | 233 | 4 | 238 | 3 |
| 18 | 7 | 4 | $222$ | 9,721,944 | 1,664 | 4 | 1,671 | 3 |
| 19 | 7 | 4 | $2$ | 1,483,630 | 649 | 4 | 654 | 3 |

### Stable and fixed tails

Use $`h_d=u_{d,d-1}`$ and $`l_d=(1-c)/h_d`$. The fixed entries occur
once per appearance in the third column. Row 21 gives the first
prefix that needs the complete cover.

| No. | Free values | Fixed entries | Example $M$ | $m$ | $r$ | Length $n$ | Distinct $v$ |
|---:|:---|:---|---:|---:|---:|---:|---:|
| 20 | $`s_1,s_5`$ | – | 43,797,492,632 | 295,957 | 4 | 295,961 | 2 |
| 21 | $`s_1,s_5`$ | $u_{5,3}$ | 76,952,194,972 | 392,302 | 2 | 392,305 | 3 |
| 22 | $`s_2,s_5`$ | – | 13,226 | 108 | 5 | 113 | 2 |
| 23 | $`s_2,s_5`$ | $u_{5,2}$ | 381 | 15 | 3 | 19 | 3 |
| 24 | $`s_3,h_3`$ | $l_3$ | 58 | 5 | 2 | 8 | 3 |
| 25 | $`s_3,s_1s_3/s_2`$ | $`s_1s_2/s_3,s_2s_3/s_1`$ | 19,325 | 111 | 2 | 115 | 4 |
| 26 | $`s_4,h_4`$ | $l_4$ | 37 | 3 | 2 | 6 | 3 |
| 27 | $`s_4,h_4`$ | $`l_4,l_4`$ | 212 | 8 | 3 | 13 | 3 |
| 28 | $`s_5,h_5`$ | $l_5$ | 157 | 5 | 4 | 10 | 3 |
| 29 | $`s_5,h_5`$ | $`l_5,l_5`$ | 2,088,035 | 910 | 5 | 917 | 3 |
| 30 | $`s_6,h_6`$ | $`l_6,l_6`$ | 211,470,054 | 8,391 | 6 | 8,399 | 3 |

### Six exceptional lists

These six targets each need only one fixed list in the construction.
At 2 the values in order are $`\sqrt2\,s_1,s_1/\sqrt2`$.
For 8, 11, 17 and 31 write the three multiplicities as $p,r,l$
and put $z^2=(p(2-c)+l(1-c))/r$. The three values are
$(2-c)/z,z,(1-c)/z$. At 213 they are
$`s_3s_5/s_7,s_3s_7/s_5,s_5s_7/s_3`$.

| No. | $M$ | Multiplicities | Length $n$ | Distinct $v$ |
|---:|---:|:---|---:|---:|
| 31 | 2 | $1,2$ | 3 | 2 |
| 32 | 8 | $1,2,1$ | 4 | 3 |
| 33 | 11 | $1,2,2$ | 5 | 3 |
| 34 | 17 | $1,3,2$ | 6 | 3 |
| 35 | 31 | $2,4,1$ | 7 | 3 |
| 36 | 213 | $7,4,1$ | 12 | 3 |
