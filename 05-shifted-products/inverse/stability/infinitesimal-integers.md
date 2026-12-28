# Continuing the ordinary lattice plateaus to small positive shifts

Use original coordinates, with score $`\Phi_c(x)=\sum_{i<j}\lfloor x_ix_j+c\rfloor`$
and minimum sum $S_c(M)$ for score **at least** $M$. Write $g=S_0$.
Count positive entries only, up to permutation.

**Theorem.** Fix a positive integer $M$ with
```math
g(M)=p/\sqrt d,\qquad d\in\{2,3,5,6,7\},\qquad p\in\mathbb Z.
```
Exclude $M=2,8,11,17,31$. Let $`n_*`$ be the largest length of a partition $b$ of $p$ into
parts $1,\ldots,d$ with $`\sum_{i<j}\lfloor b_i b_j/d\rfloor\ge M`$.
Then for every sufficiently small $`c>0`$,
```math
\boxed{\displaystyle S_c(M)=\frac{p-cn_*}{\sqrt{d-c}}.}
```
All minimizing vectors are exactly
```math
x_i=\frac{b_i-c}{\sqrt{d-c}}                \tag{1}
```
from such partitions of length $`n_*`$. One can choose a witness from
the nineteen integer families in the [thirty-family table](../sharp/two-multiplicities.md).
This covers interior targets and right endpoints alike. The neighborhood
of zero may depend on $M$.

The five exceptions have the separate unique solutions in
[Section 5 of the same table](../sharp/two-multiplicities.md), by the
[small intervals](../nearcritical/small-budgets.md) and
[the next two intervals](../plusone/early-jumps.md).

## 1. What may happen to a demand graph at zero

Suppose $c\downarrow0$ along a sequence of counterexamples and take a
minimizer at each shift. The [finite-record argument](../finite-method.md)
allows a subsequence with a fixed record of positive integer demands
totaling $M$, with no isolated vertices, and a positive limit vector $v$.
Indeed the costs are bounded, each positive demand keeps both endpoints
away from zero, and $S_c(M)\to g(M)$. The limit is an ordinary minimizer.
It also minimizes the sum for the chosen record at zero.

By [the full lattice classification](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md),
write $`v_i=b_i/\sqrt d`$ with positive integers $b_i$, apart from
the fine-lattice cases treated below. Let $n$ be its length and
$h=\Phi_0(v)-M$. Retain the old tight edges $ij$ on which the record
still demands $`b_i b_j/d\in\mathbb Z`$. At most $h$ old tight edges
are lost. The ordinary multiplier equations on the retained graph give
nonnegative edge weights $\lambda$ with incident sums $b_i$, after
scaling by $\sqrt d$.

For **any** positive integer labels $b_i\le d$, substitution of (1) gives
```math
x_ix_j+c=\frac{b_i b_j}{d}+
         \frac{c(d-b_i)(d-b_j)}{d(d-c)}.
```
Hence all old scores are unchanged for small $c$. Oversized labels at
zero can be split repeatedly into $d,b_i-d$ at fixed sum, increasing
the score by $b_i-d$ at each split. Thus admissible partitions exist
whenever the limit lies on the ordinary lattice. Equivalently one can
use the ordinary representatives in the
[minimum-sum formula](../../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md).

Call an entry with $b_i=d$ a main entry. Let $G$ consist of the retained
edges incident to at least one main entry. Suppose $G$ admits nonnegative
edge weights with incident sums $b_i-c$. Then every vector $x$ meeting
the record satisfies
```math
\sum_i x_i\ge (p-cn)/\sqrt{d-c}.          \tag{2}
```
Indeed divide each coordinate by the corresponding expression (1),
even when some $`b_i>d`$. The resulting ratios $t_i$ have $`t_it_j\ge1`$
on $G$. Sum $`t_i+t_j\ge2`$ with the indicated weights. Equality forces
every $t_i=1$. With an oversized part the split partition gives a
strictly smaller upper bound. Otherwise (2) proves the assertion for
this limit.

We use the elementary criterion that a graph supports incident sums
$`w_i>0`$ precisely when $w(I)\le w(N(I))$ for every independent set $I$.
Necessity follows by summing the weights. For sufficiency, any vector
$z$ with $`z_i+z_j\ge0`$ on the edges satisfies $`\sum w_i z_i\ge0`$.
Indeed integrate the inequalities for $`I=\{i:z_i<-t\}`$ over $`t>0`$,
as $`N(I)\subseteq\{i:z_i>t\}`$. Separation from the cone spanned by
the edge incidence vectors proves the criterion.

## 2. The prime rows and oversized labels

There is a useful estimate even when the limit has few main entries.
On every retained tight edge the ratios $`x_i/v_i`$ have product at least
$`1-dc/(b_i b_j)`$. Using the old weights and AM-GM gives
```math
\sqrt d\sum_i x_i\ \ge\
2\sum_{i\lt j}\lambda_{ij}\sqrt{1-dc/(b_i b_j)}
=p-cD+O(c^2),\qquad D=d\sum_{i\lt j}\frac{\lambda_{ij}}{b_i b_j}.
```
Expansion using the incident sums gives
```math
D=n-\frac p{2d}+
\sum_{i\lt j}\lambda_{ij}\frac{(d-b_i)(d-b_j)}{d b_i b_j}.      \tag{3}
```
For prime $d$ a tight edge cannot join two labels below $d$.
The only positive corrections therefore join two oversized entries.
On such an edge the product of $1-d/b_i$ and $1-d/b_j$ is at most
their arithmetic mean. The total correction is at most
```math
\frac1{2d}\sum_{b_i\gt d}(b_i-d)
\le \frac12\sum_i\left\lfloor\frac{b_i-1}{d}\right\rfloor
=s/2 .
```
The split partition has $n+s$ entries. Its cost multiplied by $\sqrt d$
is $p-c(n+s-p/(2d))+O(c^2)$, strictly better if $`s>0`$.

**Fine lattice in row 2.** For $p\ge19$ the only possibilities off the
coarse lattice are the
[two extra ordinary solutions](../../../03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md)
with $p=4q\ge20$ and labels $`b_i=\sqrt2 v_i`$ consisting of eight
copies of $a=3/2$ or $5/2$, with all others equal to $4$.
For $`p<19`$ the small count check below also confirms completeness of the
coarse lattice. The AM-GM estimate above still applies to the fractional
labels. Since there is no tight edge within the eight, the total
weight across the two groups is $8a$ and the remaining weight is
$p/2-8a$. Thus $`D=4+p/16-a<p/4`$. The ordinary all-main partition
has score $H_2(p)\ge M$ and gives coefficient $p/4$, excluding both limits.

## 3. Persistence of the weights for $d=2,3,5$

Now $b_i\le d$. In these prime rows $G$ is the whole retained tight graph.
The old weights work at $c=0$. Since there are finitely many independent
sets, the only possible obstruction for small $`c>0`$ is
```math
b(I)=b(N(I)),\qquad |I|\lt |N(I)|.                \tag{4}
```
There must be a low entry, meaning a part $`<d`$. If $m$ is the number
of main entries, then $h\le m-1$. Otherwise reducing all $m$ demands
from one low vertex to the main vertices by one in the full ordinary
score table still leaves at least $M$ demands. Every remaining incident
constraint there is slack, so that vertex could be decreased.

In (4) the set $I$ must contain $t\ge1$ main entries, since a set
consisting solely of lows has only main neighbors. Let its low multiset
be $J$ of length $r$, and let the low multiset of its neighbors be $L$.
Write $z,w$ for the numbers of main and low vertices outside $I\cup N(I)$.
Denote a multiset sum by $\sigma$. We have $`\sigma L>0`$ by (4), and
```math
m=2t+z+(\sigma J-\sigma L)/d\le 2t+z+r-1,\qquad
\binom t2+t(z+r+w)\le h\le m-1 .                              \tag{5}
```
The missing edges counted here run within the $t$ main entries and
from them to the $z+r+w$ indicated vertices.

For $t\ge2$, (5) implies
$(t-1)(z+r)+tw\le(t-1)(4-t)/2$. Thus $t\le4$ and
$p\le d(2t+z+2r+w)\le8d$, using the mass equality.
For $t=1$ the inequalities force $w=0$, $h=m-1=z+r$,
$`|L|\ge2`$ and
```math
\sigma L=d-\sum_{i\in J}(d-i).
```
This leaves just $1,3,17$ pairs $(J,L)$ in the three rows.
Write $A=\sigma J+\sigma L$ and let $P$ be the ordinary score on the
lows only. For $H_d(dk+j)=d\binom k2+kj$, $`0\le j<d`$, we have
```math
M=H_d(p-1)+1+\left\lfloor(A-1)/d\right\rfloor-H_d(A)+P .
```
The maximum of the last three terms after the $1$ is $0,0,1$
respectively, checked below. If $`p>8d`$, the ordinary formula at index
$p-1$ has a strictly cheaper representative with bonus at least
$1,1,2$ respectively, by the table of positive offsets. All those
tails fit at $p-1\ge8d$. This contradicts minimality.

For $p\le8d$ the check in Section 6 applies (4) and the missing-edge
inequality directly. It leaves only $M=2,11,17$.

## 4. Rows 6 and 7, including all oversized parts in row 6

Allow arbitrary positive integer labels. Put $A=p-dm$ for the sum
of all nonmain labels. A sufficient condition for (2) is
```math
m-h-A/d\gt 3.                           \tag{6}
```
Indeed any nonempty independent set with no main entry has at least
$m-h$ main neighbors. For one containing $t\ge1$ main entries let $z$
count the main entries outside the set and its neighbors. At least
$\binom t2+tz$ edges are missing. The neighboring main entries therefore
outnumber the $t$ by at least
```math
m-2t-z\ge m-h-2t+\binom t2\ge m-h-3\gt A/d.
```
All nonempty independent-set inequalities are strict at zero and persist
for small $c$. When $h=0$ it also suffices that $m\ge2$ and $A\le md$
with all nonmain labels below $d$. Distribute their weights equally
among the $m$ mains and balance the remaining equal weights on the
main clique. The inequality persists as $`(b_i-c)/(d-c)<b_i/d`$ for lows.

Set
```math
J=2d\Phi_0(v)-p(p-d)
 =\sum_i b_i(d-b_i)-2\sum_{i\lt j}(b_i b_j\bmod d).
```
We claim $4A+J\le U_d$, where $U_6=169$ and $U_7=240$.
In row 7 multiples above 7 contribute negatively. Each of the other
$l$ nonmain labels contributes $`b_i(11-b_i)\le30`$, with mutual
remainders at least one. This gives $l(31-l)\le240$.
In row 6 ignore multiples above 6 likewise. Group residues as
$`\{3\},\{2,4\},\{1,5\}`$ with counts $a,b,e$. The linear terms
$`b_i(10-b_i)`$ are bounded by $21,24,25$ respectively.
The within-group remainders are at least $3,2,1$ and those against
the last group at least $3,2$. Consequently
```math
4A+J\le a(24-3a)+b(26-2b)+e(26-e-6a-4b)\le169.
```
For $e\ge7$ drop the nonpositive terms in $a,b$. For $e=0,\ldots,6$
the integer maxima are $132,112,100,96,100,109,120$, by the two
separate quadratics.

The ordinary reference list at the largest index $`j<\sqrt2\,g(M)`$
in row 2 has $`H_2(j)<M`$. Hence
$`2dM>p^2-\sqrt{8d}\,p`$. It follows that
```math
2d(m-h-A/d)=2p-p(p-d)+2dM-(4A+J)
\gt (d+2-\sqrt{8d})p-U_d.
```
For $p\ge210$ this implies (6). For $`2d\le p<210`$ the same exact
identity, with the actual plateau left endpoint substituted for $M$,
leaves only $(d,p,M)=(6,12,8),(6,24,38),(6,83,534)$ below.
The first is an exception. At 38 the
[unique ordinary solution](../../../04-computations/exact-results-through-381.md)
has labels $6,6,2,3,3,4$. At 534 the identity gives
$m-A/d\ge14/12$, and $h=0$ at both targets. Oversized labels would
strictly raise the ordinary score on splitting at these right endpoints
and are impossible. The complete-graph argument above applies.
No row under consideration occurs at $`p<2d`$, as seen directly in the
small ordinary table.

## 5. Choosing just one witness

The preceding arguments rule out any sequence of failures as $c\downarrow0$.
They give the full minimum and all the stated equality cases, since
in (2) every vertex has positive total weight. To choose a single
witness, divide (1) by $\sqrt{1-c}$ to obtain the normalized label
$`a_{b_i}/Q_d`$ of the [integer menu](../cert/integer-menu.md).
The pruning in [Section 6 of the catalogue](uniform-catalogue.md)
preserves $p$ and replaces any word by a retained profile of no
greater cost and no lower score. This step uses no large-budget limit.
Apply the [inverse menu](../cert/inverse-menu.md) at this $p$ or use
the witnesses in [Section 1 of the thirty-family table](../sharp/two-multiplicities.md)
to obtain a word in the nineteen families. For clarity about the main
counts in that conversion, in rows 6 and 7 the bounded substitutions
are needed only at $N\le10$ and use at most three main entries.
For $p\ge83$ there are $(p-N)/d\ge 3$ available. The remaining target
38 uses two main entries and the word $2334$ directly. In rows 2, 3
and 5 all retained profiles already have the required form.

## 6. Reproducing the finite checks

Run the following Python block from the repository root with Python 3
and bytecode writing disabled. The imports use only the ordinary
[exact radical comparisons and 53 representatives](../../../lab/math_ai/theory/prices.py).
For each index the left endpoint is one plus the largest score
attainable at a strictly smaller sum. The right bound uses the
[fixed-lattice maxima](../../../03-unrestricted-dimension/01-minimum-sum/fixed-lattices.md).

~~~python
import sys
from math import isqrt
from itertools import combinations
sys.path.insert(0, 'lab/math_ai/theory')
from prices import FAMILIES, H, compare, price

def interval(d, p):
    cost = price([((p, d), 1)])
    prev = 0
    for f in FAMILIES:
        if not f.a:
            if compare(f.cost(0), cost) < 0:
                prev = max(prev, f.c)
            continue
        n = isqrt(p*p//(d*f.a))
        while n >= 0 and compare(f.cost(n), cost) >= 0:
            n -= 1
        if n >= 0:
            prev = max(prev, f.score(n))
    bonus = int(d >= 6) + int(d >= 5 and p % d == 0)
    return prev+1, H(d, p)+bonus

def parts(n, bound):
    if n == 0:
        yield ()
    for a in range(1, min(n, bound)+1):
        for rest in parts(n-a, a):
            yield (a,)+rest

def score(d, b):
    return sum(i*j//d for i, j in combinations(b, 2))

# Compare these strings of counts with the ordinary table through 381.
counts = {}
for p in range(4, 19):
    lo, hi = interval(2, p)
    if lo <= hi:
        scores = [score(2, b) for b in parts(p, p)]
        counts[p] = ''.join(str(scores.count(k)) for k in range(lo, hi+1))
assert counts == {4:'2', 5:'1', 7:'1', 8:'12', 9:'1', 11:'221',
                  12:'12', 14:'12', 15:'3221', 16:'2', 18:'12'}

for d, size, cap in [(2, 1, 0), (3, 3, 0), (5, 17, 1)]:
    vals = []
    for a in range(2, d+1):
        for deficits in parts(d-a, d-1):
            J = tuple(d-i for i in deficits)
            for L in parts(a, d-1):
                if len(L) >= 2:
                    A = sum(J+L)
                    vals.append((A-1)//d - H(d, A) + score(d, J+L))
    assert (len(vals), max(vals)) == (size, cap)

def obstruction(d, b, h):
    m = b.count(d)
    low = list(b[m:])
    for t in range(1, m+1):
        for z in range(m-t+1):
            for r in range(len(low)+1):
                if t*(t-1)//2 + t*(z+r) > h:
                    break
                for J in set(combinations(low, r)):
                    rest = low.copy()
                    for i in J:
                        rest.remove(i)
                    for w in range(len(rest)+1):
                        if t*(t-1)//2 + t*(z+r+w) > h:
                            break
                        for L in set(combinations(rest, len(rest)-w)):
                            if (d*t+sum(J) == d*(m-t-z)+sum(L)
                                    and t+r < m-t-z+len(L)):
                                return True
    return False

bad = set()
for d in (2, 3, 5):
    for p in range(2*d, 8*d+1):
        lo, hi = interval(d, p)
        if lo > hi:
            continue
        for b in parts(p, d):
            B = score(d, b)
            for M in range(lo, B+1):
                if obstruction(d, b, B-M):
                    bad.add((d, p, M))
assert bad == {(2, 4, 2), (2, 8, 11), (3, 12, 17)}

left = []
for d, U in [(6, 169), (7, 240)]:
    for p in range(2*d, 210):
        lo, hi = interval(d, p)
        if lo <= hi and 2*p-p*(p-d)+2*d*lo-U <= 6*d:
            left.append((d, p, lo, hi))
assert left == [(6, 12, 8, 8), (6, 24, 38, 38), (6, 83, 534, 534)]
~~~
