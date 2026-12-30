# Counting different minimum-sum functions

For each $M=1,\ldots,X$ keep the function $c\mapsto S_c(M)$ on
$0\le c\lt1$. How many are different? What if we also keep **all**
minimum-sum lists at every **positive** shift?

The functions are pointwise ordered, so equal functions occur in
blocks of consecutive targets. We call these [common plateaus](../common.md).
The lists can change within a block. For example 79 and 80 have the
same function. Their lists differ at just $c=1/5$.

**Theorem.** Each of the following counts has the form
```math
 K X^{3/4}-C\sqrt X\log X+O(\sqrt X).
```
Use the natural logarithm. The entries are truncated.

| What is counted through $X$ | $K$ | $C$ |
|:---|---:|---:|
| Distinct functions | 1.091412028870 | .00725900571564 |
| Distinct functions with all lists at positive shifts | 1.450567136886 | .00762451383437 |
| Blocks of at least $h$ targets for either convention, any fixed $h\ge2$ | 1.039866300370 | .00724901750159 |

Clipping the last block to $X$ changes the counts by at most one.
In the first row the fraction of singleton blocks tends to **4.72%**.
For any fixed size from 2 upwards the fraction tends to zero.
About **32.91%** of the blocks split in two when the lists are
also kept. Only order $\sqrt X$ split in three and none split
further. See [Section 3](#3-when-three-scores-survive).

There is a forward interpretation. The number of positive integers
through $X$ which occur as $F_c(t)$ for *some* $t,c$ has the first
expansion. Indeed these integers are precisely the last targets
of the blocks. Merely requiring an exact hit by a minimum-sum
list for some positive shift gives the larger second count.

## 1. Which steps of the staircase matter?

Place a cut after $M$ when the functions for $M$ and $M+1$
differ. By [the rule for a whole block](../common.md#1-one-pass-gives-the-last-target)
this means that on at least one open interval of shifts the
highest score among the minimizers is $M$. It is equivalent to
$S_c(M)\lt S_c(M+1)$ somewhere, hence also to $F_c(t)=M$ somewhere.
When the lists are included, cut whenever **some** minimizing list
scores $M$ at a positive shift. Indeed an exact list must disappear,
and if there is no such list all minimizers persist unchanged.
The second row of the theorem is therefore the
[existing count of exact hits](../../forward/24-count.md).
A cut count and its number of blocks differ by at most one.

Use the same reduction to [integer marks](../../forward/24-count.md#1-the-constants-and-the-inputs).
It costs $O(\sqrt X)$ targets, including the triangular endpoints.
At a winning label $d\gt1$, let
```math
 B=d\binom R2+RU,\qquad p=dR+U,\qquad
 H_d(p-1)\lt M\le H_d(p),\qquad U\ge20 .
```
Here $H_d(p)=\lfloor(2p-d)^2/(8d)\rfloor$.
A mark is a target $M=B+z$. The allowable offsets are
$0\le z<v_d$, with different weights for the two questions.

| $d$ | 2 | 3 | 5 | 6 | 7 |
|:---|---:|---:|---:|---:|---:|
| Highest score equals the target | 1 | 1 | 2 | 3 | 3 |
| Some list hits the target | 1 | 2 | 3 | 4 | 4 |

Indeed the [length table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
gives the baseline and respectively $0,0,1,2,2$ further jumps
of size one. These give the first line. Except in row 2 the next
long block starts with an additional lower score which is exact
but exceeded. This gives the second line. A switch adds no mark
to the first line by continuity. An isolated extra list costs
only a bounded exception in the second.

For either weight vector $v$ use the integrals and notation of
[Part XXIV A, equation (2)](../../forward/24-count.md#1-the-constants-and-the-inputs).
Explicitly,
```math
 \begin{aligned}
 K(v)&=\frac{2^{9/4}}3\sum_{d\gt1}v_d
            \int_0^{d^{-1/4}}P_d(u)\,du,\\
 C(v)&=\sqrt2\sum_{d\gt e\gt1}\min(v_d,v_e)\rho_{de}
          \int_0^{d^{-1/4}}\int_0^{e^{-1/4}}
                       P^*_{de}(u,w)\,dw\,du .
 \end{aligned}
```
That proof counts a single label for **each** prescribed offset
with error $O(\sqrt X)$. It counts pairs to logarithmic order
only when offsets agree, giving $\min(v_d,v_e)$. Unequal offsets
cost $O(\sqrt X)$ and all triples cost less. This proves the
first two expansions. The implied constants need not be effective.

## 2. All fixed lower bounds on the length give the same two terms

A block of length at least $h$ ending at $M$ requires a cut
after $M$ and none after $M-1,\ldots,M-h+1$. Use the mark
description simultaneously at these $h$ targets. Outside
$O_h(\sqrt X)$ exceptions the same labels occur on the path
at all $h$ targets **whenever a mark at $M$ is under consideration**.
Here is the needed uniformity argument.

Fix the index $p$ of such a mark in $[N,2N)$. In the
[single-mark count](../../forward/24-count.md), Section 3,
the ceiling errors are $O(1/N)$ and the crossing errors are
$O(N^{-1/2})$. Changing $M$ by a bounded amount changes the
continuous index arguments by $O_h(1/N)$. Enlarge the ceiling
strips by this amount, still removing only $O_h(1)$ mesh points
per $p$. Outside them the indices are unchanged. The price
expansion has the same $O_h(N^{-1/2})$ error for all $h$ targets
since every length is $p_i/i+O_h(\sqrt N)$. Use the same exclusion
of $O_h(\sqrt N)$ indices near simultaneous crossings. This costs
$O_h(N)$ marks per dyadic range. Removing the small and endpoint
exceptions and their bounded translates costs $O_h(\sqrt X)$ too.

Thus any mark at offset $z\ge1$ is preceded by a cut at $M-1$
from that same winner. A mark at zero cannot have a preceding
cut within $h-1$ from its own label, outside bounded $U$ and
endpoint exceptions. The baseline spacing tends to infinity
with $U$. If a different label gives a cut at $M-j$ with
$1\le j\lt h$, then its offset relative to $M$ is at least $j$.
The [unequal-offset estimate](../../forward/25-determinant.md#1-an-integral-change-of-scale)
bounds all such pairs by $O_h(\sqrt X)$. We are left exactly
with the union of the zero-offset marks to the required accuracy.
This gives the third row with $v_d=1$ throughout.

## 3. When three scores survive

Let $T_2(X)$ and $T_3(X)$ count common plateaus starting through
$X$ with all three possible exact hits, with $J-L=2$ and 3
respectively. Then
```math
 \begin{aligned}
 T_2(X)&=(w_6+w_7)\sqrt X-b_0 X^{1/4}\log X+o(X^{1/4}\log X),\\
 T_3(X)&=w_6\sqrt X-\Theta(X^{1/4}),\\
 w_6&=0.01227735455\ldots,\quad w_7=0.00105081739\ldots,\quad
 b_0=0.00062097205603\ldots .
 \end{aligned}
```
The [proof of the different error scales](common-three.md)
counts the occasions when a later piece limits the entire
interval. The leading terms alone follow by taking the
[three exceptional first pieces](four-hits.md#1-three-ways-to-get-the-first-three-scores)
with frequencies $w_d\sqrt X$, since the other pieces typically
overshoot by an unbounded amount.

Each interior cut for the list convention corresponds exactly
to a positive-shift hit below $J$ in a common plateau. Thus
a block splits at most twice, with three subblocks precisely
in these two cases. Subtracting the first two rows of the main
table and allowing for these $O(\sqrt X)$ double splits proves
the stated fraction of single splits.

## 4. Recomputing the constants

In [the single-label calculation](exact-density.md#4-certified-evaluation)
replace `m` before the final loop by `{2:1,3:1,5:2,6:3,7:3}`
or `{d:1 for d in m}` and take `lam=None`. The lower integers
at scale $10^{12}$ are 1091412028870 and 1039866300370,
respectively. The upper integers are one larger.

For the pair terms run this from [forward](../../forward/README.md)
using the same [interval error allowance](../../forward/24-constants.md).
Both new weight vectors only decrease the original weights.

~~~python
from components import D, I, PI, S, bounds, probability, sqrt
for v in ({2:1,3:1,5:2,6:3,7:3}, {i:1 for i in D}):
    total = I(0)
    for d in D:
        for e in D:
            if d > e:
                w = (3 if d%2 == e%2 == 0 else 2)*v[e]
                total += w*sqrt(2)*probability(d,e)/(PI*PI)
    print(bounds(total+I(-S//10**28,S//10**28),20))
~~~

The lower integers are 725900571564498485 and 724901750159292157
at scale $10^{20}$. Again the upper integers are one larger.
