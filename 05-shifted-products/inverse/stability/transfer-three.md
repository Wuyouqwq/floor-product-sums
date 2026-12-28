# Transferring a small ordinary error in row three

Use the notation of [the finite reduction](finite-tight.md) with
$C(k)=\binom k2$, $a_j=(j-c)/(1-c)$, $`Q_j=\sqrt{a_j}`$,
$f_c(u)=\lfloor(1-c)u+c\rfloor$ and $Q=Q_3$.

**Theorem.** Suppose $12\le k\le999$, $`0<c\le1/20`$ and $ck\le1.91$.
Let $\mathbf y$ be any normalized minimum-sum list for a target in
$`(C(k),C(k+1)]`$. Omit zeros and use its **actual** score
$`B=\sum_{i<j}h_{ij}`$, where $`h_{ij}=f_c(y_i y_j)`$. Let $\mathbf x$
minimize the ordinary sum subject to $`x_i x_j\ge h_{ij}`$ on all
positive demands. Put
```math
t_i=\sqrt3\,x_i=b_i+e_i,\quad b_i=\lfloor t_i\rfloor,\quad
p=\sum b_i,\qquad E=\sum e_i,\qquad H(3m+r)=3C(m)+mr\quad(0\le r\lt 3).
```
If $`E<.95`$, then $\mathbf y$ belongs to
[the candidate table](../sharp/one-table.md), including in case of a
tie at sum $k+1$. More precisely, the following are the only possibilities.

* If $B\le H(p)$ then $E=0$, all $`b_i\in\{1,2,3\}`$ and $`y_i=a_{b_i}/Q`$.
* If $B=H(p)+1$, the tail is $`(1/h,h^{[s]})`$ with $h=a_2/Q$ and
  $`s\in\{2,3,4\}`$. There are $(p-1-2s)/3$ copies of $Q$.
* If $B=H(p)+2$, there are $(p-9)/3$ copies of $Q$ and the tail is
  $`(\sqrt{a_2/a_3},\sqrt{a_3/a_2}^{[2]},\sqrt{a_2a_3})`$.

Here brackets denote repetition. No separate assumption on the
ordinary multipliers, or on optimality at an ordinary score target,
is required.

## 1. Price comparisons

Every vertex has a positive demand, by minimality. Write
$`\Phi=\sum_{i<j}\lfloor t_i t_j/3\rfloor\ge B`$.
By [sampling](../finite-method.md) and the feasibility of $\mathbf y$
for the ordinary graph,
```math
k\lt \sum x_i=(p+E)/\sqrt3\le\sum y_i\le k+1 .
```
In particular $p\ge20$. By the
[ordinary row-three theorem](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md)
we have $\Phi\le H(p)+2$. Compare every witness at score at least $B$
using the price
```math
P=\frac3Q\sum y_i,\qquad \zeta=\frac{c}{3-c}\le\frac1{59}.
```
Below, plain $x,y,z$ denote the counts of labels $b_i=1,2,4$ respectively. Set $q=x+y/2$.
We have
```math
P\ \ge\ p+E-2.02\,\zeta(q+E).                                      \tag{1}
```
Indeed the ordinary minimum in logarithmic coordinates gives
nonnegative edge weights with incident sums $t_i$, supported on
$`t_i t_j=3h_{ij}>0`$. The product of $`3y_i/(Qt_i)`$ and $`3y_j/(Qt_j)`$
on such an edge is at least $1-(3/h_{ij}-1)\zeta$. Weighted AM-GM
gives a loss from $p+E$ only for demands one and two. Per unit of
edge weight these losses are at most
$2(1-\sqrt{1-2\zeta})\le2.02\zeta$ and
$2(1-\sqrt{1-\zeta/2})\le.503\zeta$ respectively.
Charge each to the smaller endpoint. It has label at most one for
demand one and at most two for demand two. The charge at label two
is at most $.503\zeta(2+e_i)$, which proves (1).

A label $`b\in\{1,2,3\}`$ realized by $a_b/Q$ costs $b-(3-b)\zeta$
in these units and preserves all pair scores of such labels, by
[the integer identity](../sharp/one-table.md). For an index $p'\ge9$
the tail $`(1/h,h^{[s]})`$ with $`s\in\{1,2,3,4\}`$ and
$(p'-1-2s)/3$ main entries $Q$, when integral, scores $H(p')+1$ at price
```math
p'+\frac12-\zeta\left(s+\frac{4.5}{2-\zeta}\right).                   \tag{2}
```
Indeed the tail scores one on every pair, and its entries score
$1,2,\ldots,2$ against $Q$. The three choices $s=2,3,4$ cover all
residues and strictly improve on $s=1$ when that choice fits.

## 2. A bound before any merging

Put $v=x+y+z$, $A=x+2y+4z$ and
```math
S=6\Phi-p(p-3)=\sum_i b_i(3-b_i)+2\sum_{i\lt j}g_{ij},\qquad
g_{ij}=3\lfloor t_i t_j/3\rfloor-b_i b_j.
```
For $D=6$ if $E\ge.92$ and $D=0$ otherwise, we claim
```math
S\le D+4E^2+3v-6z-v^2+4EA.                                          \tag{3}
```

We use inequality (1) of the ordinary row-three theorem. Its
termwise proof works before merging. For a cutoff $m=4$ or $5$,
let $`S_{<m}`$ be computed on labels below $m$ alone, let $`A_{<m}`$
be their sum excluding threes, and $`X=\sum_{b_i\ge m}e_i`$. Then
```math
S\le S_{\lt m}+2A_{\lt m}X+
\sum_{b_i\ge m}\left[b_i(3-b_i)+2(b_i+e_i)\frac{E-e_i}{1-e_i}\right].
                                                                   \tag{4}
```
For $m=5$ every bracket is negative, as proved there. Whenever
$(b_i+1)(1-E)\ge1$, the bracket is at most $`b_i(3+2E-b_i)`$ by expansion.

Take $m=5$. Between two threes at most one edge has $`g_{ij}>0`$.
Indeed such an edge needs $`e_i+e_j\ge 2\sqrt{12}-6>.92`$, and
two sharing an endpoint of error $u$ would require
$E\ge u+6(1-u)/(3+u)\ge1$. Its contribution to $2\sum g_{ij}$ is six.
For two labels among $1,2,4$ use
$`g_{ij}\le-1+2(t_i e_j+t_j e_i)`$, since $g_{ij}$ is a nonzero
integer bounded above by $`t_i e_j+t_j e_i`$. If a zero label occurs
use the same estimate without the $-1$. For an edge to a three use
$`g_{ij}\le t_i e_j/(1-e_i)`$ with $b_j=3$, as in (4).
Including $2AX$, all the error terms apart from $D$ are bounded by
```math
4\sum_{b_i\in\{0,1,2,4\}} t_i\frac{E-e_i}{1-e_i}\le4(A+E)E .
```
The diagonal and the pair deductions give $2v-6z-v(v-1)$, proving (3).

Equivalently the right-hand side of (3) apart from $D$ is
```math
4E^2+q(3+4E-q)+(1.5+6E-q)y+(-3+16E-2q)z-(y/2+z)^2 .               \tag{5}
```

## 3. At or below the ordinary integer score

Choose the largest $`\ell\in[0,p]`$ congruent to $p$ modulo three
with $6B-p(p-3)\le\ell(3-\ell)$. This exists for $B\le H(p)$.
The partition with $\ell$ ones and the remaining mass in threes
qualifies. Its price is $p-2\zeta\ell$. Since $\ell=p$ would
give score zero, the choice $\ell+3$ fails. Hence
```math
S\ge6-\ell(\ell+3),\qquad
\ell(\ell-3)\lt 3.81k,\qquad 0\le\ell\le63.
```
The first bound uses the score step of six in $S$. The second
uses $`B>C(k)`$ and $p\le\sqrt3(k+1)$. From (5) we have $`q<\ell+8`$,
since otherwise the coefficients of $y,z$ are nonpositive and
$`S\le9.61+(\ell+8)(6.8-\ell-8)<6-\ell(\ell+3)`$.

### The ordinary error vanishes

Suppose $`E>0`$. Define
```math
Z=\max\{59,3\ell(\ell-3)/(3.81\cdot1.91)-1\}\le1/\zeta .
```
By (1),
```math
0\lt E\le U=\frac{2.02q-2\ell}{Z-2.02}\lt .29 .
```
In particular $q\ge\ell-.5$ since $q$ is a half-integer and
$\ell\le63$. For labels at most three, rounding down preserves every
score, by $`3E+E^2/4<1`$. If the largest label $m$ is at least four,
apply (4) with cutoff four, keeping only the bracket at $m$.
Writing $\nu=x+2y$ gives
```math
6-\ell(\ell+3)\le S\le
\nu(3+2U-\nu)+3y(y-1)+m(3+2U-m).
```
Here the only positive scores among the ones and twos are the
pairs of twos. This bound implies $`mU+U^2/4<.46`$, by the short
rational check below. Thus again every rounding loss in the
product $`t_i t_j`$ is less than one. Since $`b_i b_j`$ is integral,
every floor after division by three is preserved. Rounding down
would lower the ordinary cost for the same graph, a contradiction.

The check also records $`2.02\ell/Z<1/2`$ for later use. The last
quadratic decreases for $m\ge4$.

~~~python
from fractions import Fraction as F

for u in range(64):
    Z = max(59, F(30000*u*(u-3), 381*191) - 1)
    assert F(101*u, 50) < F(Z, 2)
    for t in range(max(0, 2*u-1), 2*u+16):
        q = F(t, 2)
        U = (F(101, 50)*q-2*u)/(Z-F(101, 50))
        if U <= 0:
            continue
        assert U < F(29,100)
        for x in range(t//2+1):
            y = t-2*x
            T = (x+2*y)*(3+2*U-x-2*y) + 3*y*(y-1)
            m = 4
            while T+m*(3+2*U-m) >= 6-u*(u+3):
                assert m*U+U**2/4 < F(46,100)
                m += 1
~~~

### No oversized label

Now $E=0$ and all labels are positive. Let $n$ be their number and
$`s_0=\sum\lfloor(b_i-1)/3\rfloor`$. The ordinary multiplier bound
in [Section 5 of the finite reduction](finite-reduction.md)
before imposing its smallness condition gives
```math
\sqrt{(1-c)(3-c)}\sum y_i
\ge p-c(n+s_0/2)-\frac{c^2p}{8(1-c)} .
```
Indeed on every weighted edge the demand is $`b_i b_j/3`$, so the
only positive correction to the linear coefficient comes from
two oversized labels, bounded in total by $s_0/2$ there.
Splitting each oversized label repeatedly as $3,b_i-3$ gives a
qualifying partition of length $n+s_0$, at price $p-c(n+s_0)$
in these last units. Since $`cp\le1.91\sqrt3(13/12)<4(1-c)`$,
this would be strictly cheaper if $`s_0>0`$.

### Retaining the exact weights

Replacing two twos by $3,1$ preserves length and cannot decrease
score. A final unpaired two may be split into two ones at no score
loss. Thus $\ell\ge q$, and $\ell-q$ is a multiple of $1.5$.
If $`q<\ell`$, then $`2.02q<2\ell`$ since $\ell\le63$, contradicting
(1) and the qualifying price. Consequently $q=\ell$ and $y$ is
even. Moreover
```math
B\gt H(p-1)+1 .                                 \tag{6}
```
Otherwise (2) at $p-1$ costs less than $p-.5$, whereas
$`P\ge p-2.02\zeta\ell>p-.5`$ by the check above.

Let $m$ be the number of threes. The ordinary tight graph has only
edges meeting a three, and at most $h_0=\Phi-B$ such edges are
missing. For $`\nu=x+2y>0`$ one has $h_0\le m-1$, since
```math
\Phi-m-H(p-1)=C(y)-H(\nu-1)\le1 .
```
Indeed $H$ is nondecreasing, and $C(y)-H(2y-1)\le1$ for $y\ge1$
by the three residues. This proves the claim by (6). With no low
labels the ordinary weights can simply be scaled by $1-c/3$.

To support incident sums $b_i-c$ use the
[independent-set criterion](infinitesimal-integers.md).
For any independent set $I$ with neighbor set $N$, ordinary weights
give $\delta=b(N)-b(I)\ge0$. If $\delta\ge1$, then
$`3(|N|-|I|)\le\delta+2\ell`$, so $`c(|N|-|I|)<\delta`$ by
$`2.02\zeta\ell<.5`$ and $`c<3\zeta`$.

For completeness, suppose $\delta=0$ and $`|N|>|I|`$. Then $I$
contains $t\ge1$ threes and $N$ contains lows. Let their low
multisets be $J,L$ respectively, let $`r=|J|`$, and let $z',w'$
count threes and lows outside $I\cup N$. Write $\sigma$ for label
sum. Mass balance and missing edges give
```math
m=2t+z'+(\sigma J-\sigma L)/3\le2t+z'+r-1,\qquad
C(t)+t(z'+r+w')\le h_0\le m-1 .
```
If $t\ge2$, then $(t-1)(z'+r)+tw'\le(t-1)(4-t)/2$.
For $t=2,3$ this gives
$p=2(3t+\sigma J)+3z'+\sigma(\text{outside lows})\le18$,
impossible. For $t=4$ one gets $z'=r=w'=0$, $m=7$,
$h_0=m-1$ and $\sigma L=3$.
For $t=1$ both bounds force $w'=0$, $h_0=m-1=z'+r$,
$`|L|\ge2`$ and $\sigma L=3-\sum_{i\in J}(3-i)$.
In both surviving cases evenness of $y$ leaves only $J$ empty
and $L$ three ones. In particular $B=\Phi-(m-1)=H(p-1)+1$,
contrary to (6).

Thus the graph supports the required weights. On its edges the
comparison values $`a_{b_i}/Q`$ attain the demands exactly.
Weighted AM-GM on the ratios to these values proves the desired
lower bound, and equality forces every ratio to be one. This
settles the first case.

## 4. One extra point

Suppose $B=H(p)+1$. Thus $S\ge6$. Comparing (1) to (2) with
$s\ge2$ gives
```math
E-.5\le\zeta\big(2.02q+2.02E-4.25\big).
```
For any upper bound $q\le q_0$ here with $q_0\ge4$ this implies
$E\le.5+(2.02q_0+1.01-4.25)/56.98$. Iterate as follows.

| Current bound $`E<e`$ | Exclude $q\ge u$ | Upper bound for $S$ there | Hence $q\le q_0$ | New bound $`E<`$ |
|---:|---:|---:|---:|---:|
| .95 | 7.5 | 4.36 | 7 | .692 |
| .692 | 5.5 | 3.413 | 5 | .621 |
| .621 | 5 | 4.014 | 4.5 | .604 |
| .604 | 4.5 | 5.971 | 4 | .59 |

Indeed the coefficient of $z$ in (5) is negative on each indicated
range. The upper bound is $D+4e^2+u(3+4e-u)+\max(0,1.5+6e-u)^2$
by completing the square in $y$. For $`E<.59`$ we also have $z\le5$
from (3), since $`1.3924+5.36x+7.72y+6.44z-v^2<6`$ for $z\ge6$.

### A small integer check

There are no extra scores against threes among labels at most
four, since $`4E+E^2/4<3`$. Zero labels score nothing with these
labels either. Bound $`S_{<5}`$ on the remaining labels $1,2,4$
using boxes of width $.05$ for each error, in decreasing order
within each label. In hundredths, $L$ is $59$ minus the sum of
lower error bounds. Thus $`X<L/100`$ in (4), and each scaled
$t_i$ is strictly below its lower bound plus $\min(5,L)$.
If any label is at least five, its bracket in (4) is at most
$5(3+2\cdot.59-5)=-4.1$. The following check rules this out
and leaves just $(x,y,z)=(1,s,0)$ with $1\le s\le4$.

~~~python
from itertools import combinations

def boxes(b, L=59, cap=59):
    if not b:
        yield (), L
        return
    for e in range(0, min(L-1,cap)+1, 5):
        bound = e if b[1:2] == b[:1] else 59
        for tail, rem in boxes(b[1:], L-e, bound):
            yield (100*b[0]+e,) + tail, rem

seen = set()
count = 0
for x in range(5):
    for y in range(9-2*x):
        for z in range(6):
            v, A = x+y+z, x+2*y+4*z
            if 4*59**2+10000*(3*v-6*z-v*v)+23600*A < 60000:
                continue
            b = (1,)*x+(2,)*y+(4,)*z
            for t,L in boxes(b):
                count += 1
                w = min(5,L)
                S = A*(3-A)+6*sum(((i+w)*(j+w)-1)//30000
                                  for i,j in combinations(t,2))
                assert 100*S+2*A*L-410 < 600
                if S >= 6:
                    seen.add((x,y,z))
assert count == 30338
assert seen == {(1,y,0) for y in range(1,5)}
~~~

Since no large labels remain, a zero label would be isolated.
There are $n=(p-1-2s)/3\ge4$ threes. The maximum score on these
labels under $`E<.59`$ is $H(p)+1$. Indeed the pairs of twos
score one, and the pairs of a one and a two can score at most
one. To reach $B$, each of the latter pairs must score one and
all ordinary scores must be demanded.

### The shifted realization

Use the comparison values $`l=1/h,h^{[s]},Q^{[n]}`$ from (2).
Put weight $l/s$ on every edge between the low entry and a high
entry, and $(h-l/s)/n$ on every edge from a high entry to a main
entry. This is nonnegative since $`h>1`$. Balance the remaining
weight $`Q-(sh-l)/n>0`$ per main entry on their clique.
All used edges meet their shifted demands exactly at the comparison
values. Weighted AM-GM proves optimality for the graph with equality
only at this list. When $s=1$, (2) with $s=4$ gives a strict
improvement at the same $p$. This proves the second case.

## 5. Two extra points

Suppose $B=H(p)+2$. By the ordinary row-three theorem,
$3\mid p$ and $\Phi=B$. We need its merger argument even when
the ordinary error need not be minimal for the score target.
Merge entries of product less than three in the $t$ units until
none remain. Each merge preserves $p,E$ and cannot decrease
$\Phi$, so every score is preserved in the sense that each
merged vertex scores against every other vertex exactly the sum
of the former scores.

By the proof of that theorem, after merging and deleting entries
whose removal does not decrease $S$, the surviving labels are
$(1,2,2,4)$, with error sum at least $`7\sqrt2-9>.899`$.
All deleted labels are threes. In order of edge types the core
scores are
```math
(1,2)\mapsto1,\quad(1,4)\mapsto2,\quad
(2,2)\mapsto1,\quad(2,4)\mapsto3 .
```
The core already gives $S=12$, so every three scores exactly the
opposite label against every other entry. A merged group with
label three has error less than $.051$.

### Undoing all mergers

The sum of labels in each group equals its final label since $`E<1`$.
A child of label zero would have size at least $`3/4.95>.606`$ in
$t$ units because it has a positive demand and all entries are below
$4.95$. It cannot score against any group of label one or two.
Even after discarding all zero children, a core one and two still
have product at least three, requiring error at least $.5$ between
them. This exceeds the available total in conjunction with the
zero child.

The group of label one is therefore a singleton. Both groups of
label two are singletons, since two ones cannot score against a
one. The smaller two has size at most $2.475$, so the one has
error greater than $.20$ by its product with this two. It follows
that the smaller two has size less than $2.375$.

* A split three contains a one. Against the smaller two, this one
  scores zero and all remaining children together score at most
  one, by $`1.051\cdot2.375<3`$ and $`2.051\cdot2.375<6`$.
* A split four containing a one loses against the core one.
  The child one scores zero, and the remaining mass with integer
  part three has product at most $`3(1+.95)<6`$ against the core
  one by the total error constraint. For a split into two twos,
  each child scores at most one against the smaller core two.
  Indeed their pairwise error sum is less than $.75$, whereas
  two twos scoring two need at least $`2\sqrt6-4>.89`$.

Thus there were no mergers. Every positive ordinary score is
demanded since $\Phi=B$.

### The shifted realization

Write $`R=\sqrt{a_2/a_3}`$, $V=1/R$, $`Z'=\sqrt{a_2a_3}`$.
Use $R,V,V,Z'$ and $(p-9)/3\ge4$ copies of $Q$.
The core pairs of types $RV,RZ',VZ'$ meet their demands exactly
and $V^2$ scores one. Against a main entry the products are
$`Q_2,a_3/Q_2,a_3Q_2`$. These meet demands $1,2,4$ since
$`a_2^{3/2}<3\le a_3`$ and $`(3-c)Q_2+c>4`$.

The three quantities $R,2V,Z'$ satisfy the strict triangle
inequalities. Indeed $`Z'=a_2V>2V>R`$ and
$`R+2V-Z'=R(1-ca_3/(2-c))>0`$. Use them as incident sums on
a triangle, then divide the two edges incident to the middle
vertex equally between the copies of $V$. Balance the main
entries independently on their clique. This gives positive
incident sums equal to the comparison values, using only edges
meeting the demands with equality. Weighted AM-GM once more
forces the comparison vector, completing the proof.
