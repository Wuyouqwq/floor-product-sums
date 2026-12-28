# All minimum-sum lists through target 21

Work in normalized coordinates, with $`0<c<1`$, $d=1/(1-c)$,
$a=1+d$, $b=1+2d$, $s=\sqrt a$, $q=\sqrt b$. The score on a
product $v$ is $\lfloor(1-c)v+c\rfloor$. Write the target as
$M=C(k)+j$, where $C(k)=\binom k2$ and $1\le j\le k\le6$.
The constraint is score **at least** $M$. Ignore permutations and zeros.

**Theorem.** Start with $k+1$ ones. Add the lists in the following
table for the requested target, discard any list scoring below $M$,
and take every list of least sum. This gives exactly all minimizers.
Use the notation
```math
H(p,r,t)=(p^{[r]},(1/p)^{[t]}),\qquad
A(r,t)=(a/y,y^{[r]},(1/y)^{[t]}),\qquad y^2=(a+t)/r .
```

| $M$ | Lists to add |
|---:|---|
| 2 | $H(\sqrt2,1,2)$ |
| 4 | $H(s,2,1)$ and $H(2,1,4)$ |
| 7 | $H(q,2,2)$ and $H(\sqrt{3/2},2,3)$ |
| 8 | $A(2,1)$ and $H(s,2,3)$ |
| 9 | $H(s,3,1)$ |
| 11 | $A(2,2)$ and $H(2,2,4)$ |
| 12 | $H(s,3,2)$ |
| 16 | $H(s,4,1)$ |
| 17 | $A(3,2)$ |
| 18 | $H(q,3,3)$ |

Every target has a unique minimizer for $`0<c\le1/1000`$.
For the full range $`0<c<1`$ there are at most three. The ties
below the integer price are exactly the two lists at $M=7$ when
$c=2-\sqrt3$, and at $M=8$ when $c=(7-2\sqrt{10})/9$.

At a price of $k+1$, retain all ones and any usual threshold list
that costs exactly $k+1$ at its first crossing. Two extra cases
complete the [threshold table](small-budgets.md).

* At $M=4$, $H(2,1,4)$ also minimizes whenever
  $c\ge(2\sqrt2-1)/(2\sqrt2+1)$. There are three lists at
  equality and two above it.
* At $M=11$, $H(2,2,4)$ also minimizes at $c=1/3$ only. Here
  $A(2,2)$ and six ones tie with it.

All minimizing lists besides the ones hit $M$ exactly.

## 1. Strictly below the integer

The [small-budget proof](small-budgets.md) gives the prices.
Here are the equality details. At 2 a double edge costs strictly
more than $2\sqrt2$, so two incident unit edges force the first
list. At 4 the proof forces a triangle of scores $2,1,1$.
In general a clique of $r\ge2$ entries with pair products at least
$p^2$ and $t$ common unit neighbors has cost at least
$V+rt/V$, where $V\ge rp$ is the clique sum. For $rp^2\ge t$
the minimum is $rp+t/p$ with equality only at $H(p,r,t)$,
by the pairwise and reciprocal AM–GM bounds.

In row four let $x$ be the largest entry and $E$ its incident
score. At seven points the five-vertex bound in the hand proof
forces equality in
```math
T\ge x+y+2/y+1/x\ge x+y+6/(x+y)\ge2\sqrt6
```
for $x\ge y$ the two largest entries. This gives the stated binary
list. For three or four vertices with $E=6$, some incident score
exceeds one, so $`x(T-x)>6`$ and this price cannot tie.
The only remaining equality at seven in that proof is the common
neighbor bound with $p=q,r=t=2$. At eight the equality cases are
already given there. At nine the only possible equality comes
from the triangle with three demands two and one common neighbor,
giving $H(s,3,1)$.

In rows five and six the finite check for $`1<d\le5/4`$ excludes
other nonbinary triangles **strictly** at the active thresholds.
For the checked variable prices this follows from strictness at
the right endpoint and the concavity comparison in that proof.
The surviving asymmetric triangles at 11 and 17 give exactly
$A(r,t)$. If $y$ is the smallest middle entry, the bound
$r y+(a+t)/y$ forces all those entries equal and fixes the other
entries at equality. The other triangle at 11 costs at least
$3s+2/s$, strictly more. At 12, 16 and 18 apply the clique bound
above to the respective surviving triangles. Binary graphs cannot
give these active gains by the [binary bound](all-budgets.md).
For $d\ge5/4$ use the [active equality cases](finite-window.md#optimizers-when-the-gain-is-positive).

## 2. Integer prices

Triangular targets force all ones by the
[sampling inequality](../finite-method.md). At the other targets
omitted from the table, namely $5,13,14,19,20$, the price is
already $k+1$ at $c=0$. Any shifted minimizer must be an ordinary
one since normalized scores never exceed ordinary scores. The
[ordinary counts](../../../04-computations/exact-results-through-381.md)
give one list per score on these plateaus. Besides ones these are
one or two twos padded by ones to the prescribed sum, as checked
by substitution. Each loses enough points for every $`c>0`$ to
fall below the left endpoint.

For the remaining integer prices first consider a list whose
actual scores are binary. If $m$ entries are one and $`h>0`$ exceed
one, the total above one and the total below one are both
$`P=(k+1-m)/2>h`$. Indeed multiplying the high entries by a factor
near one and dividing the low entries by it preserves all unit
demands, so minimality forces equal masses. The score is at most
$C(m+h)+\lfloor P^2\rfloor$. For $k=3,4,5,6$ maximizing over
$0\le m\le k$ and $`1\le h<P`$ gives $4,7,10,15$, respectively.
Only four points in row three can require this case at the
integer price, since seven points in row four cost strictly less
than five. Here $m=0$, $h=1$, $P=2$, and the four unit edges
force $H(2,1,4)$. Without a high entry only ones are possible.

## 3. Closed endpoint check for nonbinary lists

For each remaining target the table gives the first $`d_*`$ at which
the winning threshold costs $k+1$, the lower test value
$`u=\lfloor1000d_*\rfloor`$, and the nonbinary triangles left by
the check below. Dots separate rows and trailing zeros are omitted.

| $M$ | $`d_*`$ | $u$ | Remaining triangles |
|---:|---|---:|---|
| 4 | $1/2+\sqrt2$ | 1914 | 21.1 |
| 8 | $5/4$ | 1250 | 2111.111 |
| 9 | $(1+5\sqrt{13})/18$ | 1057 | 221.21.1 |
| 11 | $3/2$ | 1500 | 2211.111.11 and 31111.1111 |
| 12 | $(1+2\sqrt3)/3$ | 1488 | 2211.211.11 |
| 16 | $(9+7\sqrt{33})/32$ | 1537 | 2221.221.21.1 |
| 17 | $13/12$ | 1083 | 22211.1111.111.11 |
| 18 | $(13+7\sqrt{13})/36$ | 1062 | 33111.3111.111 |

At $`d\ge d_*`$ take demands totaling $M$ from the actual sorted
triangle by decreasing the last positive cell of the last positive
row. The top cell remains at least two, since it is reduced only
when all other cells vanish. Any isolated positive vertex could
be dropped, contradicting minimality. Thus the check covers
overshooting lists as well.

Use [the same generation and AM–GM method](verify_small.py).
An edge of demand $b'$ costs a product of at least
$h/1000=1+u(b'-1)/1000$. With allocations $r/P,s'/P$ from
its two endpoints it contributes at least
$\sqrt{4hrs'/1000}/P$ to the sum. The check only rejects strict
lower bounds above $k+1$, rounding the roots down and keeping
the total allocation of each vertex at most one. The numerical
suggestions do not enter the comparisons. Run in this directory.

~~~python
from math import isqrt
from verify_small import grow, propose

targets = {4: (4,1914), 8: (5,1250), 9: (5,1057),
           11: (6,1500), 12: (6,1488), 16: (7,1537),
           17: (7,1083), 18: (7,1062)}

def strict(G, t, u):
    n = 1 + len(G[0])
    edges = [(i,j,1000+u*(b-1)) for i,row in enumerate(G)
             for j,b in enumerate(row,i+1)]
    v,w = propose([(i,j,h/250) for i,j,h in edges], 0, n)
    P = 10**8
    left = [P]*n
    total = 0
    for (i,j,h),a in zip(edges,w):
        r = max(0,min(left[i],int(a*P/v[i])))
        s = max(0,min(left[j],int(a*P/v[j])))
        left[i] -= r
        left[j] -= s
        total += isqrt(4*h*r*s//1000)
    return total > t*P

graphs = {()}
for M in range(1,19):
    graphs = {H for G in graphs for H in grow(G)}
    if M in targets:
        rest = sorted(G for G in graphs
                      if G[0][0] > 1 and not strict(G, *targets[M]))
        print(M, len(graphs), rest)
~~~

At $`d_*`$ all surviving triangles give the corresponding threshold
list by the clique or asymmetric equality argument in Section 1.
The extra triangle at 11 has two leading entries of product at
least $b=4$ and four common unit neighbors, giving $H(2,2,4)$.
Each such list scores exactly $M$ at $`d_*`$ and contains a tight
edge of demand at least two. Therefore all of them fall below $M$
for $`d>d_*`$. Since every list feasible later is feasible at
$`d_*`$, no other lists can appear. This finishes the proof.
