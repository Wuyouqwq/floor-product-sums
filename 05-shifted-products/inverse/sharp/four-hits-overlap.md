# When two four-score plateaus overlap

For each shift $0\lt c\lt1$, let a plateau mean a maximal
interval of targets having the same minimum sum. Mark the plateau
if it has [four distinct exact scores](four-hits.md).
A target can belong to this interval even if it is **missed**
at its minimum sum.

**Theorem.** Any given positive target lies in at most two
marked plateaus across all positive shifts. For the first overlap
take **89,976,153**. Both plateaus end at 89,987,820. For the
first overlap where the two sets of scores are disjoint, take
**1,596,606,609**.

| Common target | Higher label | Four scores |
|---:|---:|:---|
| 89,976,153 | 7 | 89,974,753 · 89,974,754 · 89,974,755 · 89,987,820 |
| 89,976,153 | 6 | 89,976,153 · 89,976,154 · 89,976,156 · 89,987,820 |
| 1,596,606,609 | 6 | 1,596,605,487 · 1,596,605,488 · 1,596,605,490 · 1,596,661,795 |
| 1,596,606,609 | 7 | 1,596,606,609 · 1,596,606,610 · 1,596,606,611 · 1,596,606,795 |

Although the number of marked **left endpoints** through $X$
is of [order $\sqrt X$](four-hits-density.md), the set of targets
in the intervals has **positive natural density**.

| Number of marked intervals containing the target | Natural density |
|:---|---:|
| At least one | $0.00938447017\ldots$ |
| Exactly one | $0.00936892583\ldots$ |
| Two | $0.00001554434\ldots$ |

Disjoint score sets occur more rarely. Their overlaps cover
[order $X^{3/4}$ targets](#4-eight-distinct-scores).
There is also a sharp bound of four when we
[link plateaus by overlap or by equality of shifts](#5-chains-of-plateaus).

## 1. At most one candidate per label

Let $C(K-1)\lt M\le C(K)$, $C(K)=\binom K2$.
A plateau stays in a single such row by the
[triangular thresholds](../../forward/20-hits.md#1-counting-at-an-individual-price).
For the left endpoint $L$ of a marked plateau with higher label
$d$ and index $p$, the [structure theorem](four-hits.md) gives
```math
 K\gt p/\sqrt d\gt\sqrt{2L}+\sqrt d/2
    \gt K-(3-\sqrt d)/2 .
```
The last inequality uses $L\ge C(K-1)+1$.
Since $(3-\sqrt d)/2\lt1/\sqrt d$ for $d=6,7$, necessarily
$p=\lfloor K\sqrt d\rfloor$. The residue fixes $U$ in the
higher table, hence $L$, and this fixes the shift.

The [verification routine](../four_hits.py) `overlaps` checks
$176\le K\le56510$. It uses this index in each row, the
necessary ordinary pair comparisons and the exact first exit.
Only rows 13416, 46464 and 56510 give overlaps through this
bound. The middle example again shares its last score.
For the first example the two shifts are the small positive
roots of
```math
 28367-1079638198c+154233431c^2=0,\qquad
 5823-224906106c+37484183c^2=0
```
in order of labels 7 and 6.

## 2. The test in a triangular row

Write $\alpha_i=(1-1/i)/2$, $D_i=1/\sqrt i$ and
```math
 x_i=\{K\sqrt i\}/\sqrt i\quad (i=2,3,5,6,7),\qquad
 g_{di}=(\sqrt d-\sqrt i)/2,\qquad b_{di}=D_i-g_{di}.
```
For a higher row $d$ set $h_d=g_{d1}+x_d$.
As $K$ grows the five $x_i$ are independent uniforms on
$[0,D_i]$ in the limit. The high residues
$\lfloor K\sqrt d\rfloor\bmod d$ at $d=6,7$ are independent
uniforms as well, independent of the phases. Use the rotation
by $\sqrt i/i$ and separate each bin number from its fractional
part. The allowed high residues have probabilities
$r_6=1/3$ and $r_7=1/7$.

First consider marked plateaus ending at the pure price
$K\sqrt{1-c}$. Up to limiting boundary sets they occur exactly
under the following tests, besides the allowed residue.
```math
 0\lt x_d\lt b_{d1},\qquad x_e\in I_{de}(x_d)
       \quad(2\le e\lt d,\ e\ne4),
```
where $I_{de}(x)$ is the union of the two intervals
```math
 \left(\max(0,x-b_{de}),\ \frac{\alpha_e}{\alpha_d}x\right),
 \qquad (x+g_{de},D_e).
```
An interval of nonpositive length is empty. Indeed the
[gap to the next index](four-hits-density.md#1-the-first-exit)
is $\delta_{de}=(x_d-x_e)\bmod D_e$ in $[0,D_e)$.
The ordinary winner and pure exit tests together are
```math
 (1-\alpha_e/\alpha_d)x_d\lt\delta_{de}\lt b_{de}.
```
Splitting at $x_e=x_d$ gives precisely the two intervals.
In particular the lower endpoint of the first interval matters
when $x_d\gt b_{de}$. The high equation gives
$L=C(K)-Kh_d+O(1)$. An exit to any integer price instead has
plateau length $O(\sqrt K)$ by the [length bound](switch-thousand.md#1-bounds-for-the-integer-and-fixed-tests).

## 3. The three densities

The single-label coverage fractions are
```math
 Q_d=r_d\sqrt d\int_0^{b_{d1}} (g_{d1}+x)
       \prod_{\substack{2\le e\lt d\\e\ne4}}
       \sqrt e\,\big(b_{de}-(1-\alpha_e/\alpha_d)x\big)\,dx.
```
In order these are $0.00906519212\ldots$ and $0.00033482238\ldots$.
For double coverage integrate over the region
```math
 \mathcal R=\{(u,v):0\lt u\lt b_{61},\ 0\lt v\lt b_{71},
                             \ u\in I_{76}(v)\}.
```
The common fraction is
```math
 Q_{67}=\frac{\sqrt{42}}{21}
  \iint_{\mathcal R}\min(g_{61}+u,g_{71}+v)
    \prod_{e=2,3,5}\left(\sqrt e\,
       |I_{6e}(u)\cap I_{7e}(v)|\right)\,du\,dv .
```
Here $|I|$ is length. Pure intervals end at the same target,
so their common length has the smaller weight. The three answers
are $Q_6+Q_7-Q_{67}$, $Q_6+Q_7-2Q_{67}$ and $Q_{67}$.
These integrals are elementary. For instance split the rectangle
along the equalities of the affine endpoints of the intervals,
including 0 and $D_e$, and along equality of the two weights.
On each resulting polygon the integrand is a polynomial of
degree at most four. On vertical trapezoids split at all vertex
heights, three-point Gauss integration in each coordinate is exact
before numerical rounding, since the inner interval endpoints
are affine and the resulting degree is at most five.

For the limiting assertion use rotation uniformity and weight
each row by $K$ via partial summation. The neglected integer
exits cost $O(X^{3/4})$ in total. The incomplete final row costs
$O(\sqrt X)$. The error in each asserted density times $X$ is
also $O(X^{3/4})$. Indeed, on a dyadic range $K\asymp N$,
the price test can differ only in $O(N^{-1/2})$ strips around
finitely many planes by the uniform price expansion. Apply the
[algebraic polytope estimate](../../forward/24-count.md#2-an-algebraic-polytope-estimate)
to the strips and to the interiors. An affine weight in $[0,1]$
is handled by integrating its level sets. Summation proves the
error estimate.

## 4. Eight distinct scores

Here is an explicit equivalent for the number of targets through
$X$ covered by two marked plateaus with disjoint score sets.
Sample the five phases and two high residues as in Section 2.
In each permitted higher row $d$ require $0\lt x_d\lt b_{d1}$
and $0\lt\delta_{de}\lt b_{de}$ for each lower $e\gt1$.
The exit is to the label minimizing
```math
 x_d/\alpha_d\quad\text{(pure)},\qquad
 \delta_{de}/(\alpha_d-\alpha_e)\quad(e\gt1).
```
Give the sample weight zero unless both rows qualify and the
row with **larger** $h_d$ exits to pure, the other to an integer
label. For that other row $d$ with exit $e$ set
```math
 W=\sqrt{2e(g_{de}+\delta_{de})}.
```
Use $W=0$ for the zero weights above. The equivalent is
```math
 \boxed{\displaystyle \frac{2^{3/4}}{3}\,\mathbb E[W]\,X^{3/4}.}
```
It is positive. For example take allowed residues and
$(x_6,x_7,x_2,x_3,x_5)=(.18,.04,.03,.005,.005)$.
Label 6 exits to pure, while 7 exits to 2. All tests are strict.

To see the formula, work first at fixed positive distances from
the boundary planes. Two pure intervals share the last score.
When both exit to integers, the left endpoints are separated by
order $K$ and the lengths are $O(\sqrt K)$. For a mixed pair to
overlap, the pure interval must start earlier. It then contains
the other interval strictly in its interior, and their score
sets are disjoint. The common length is the integer exit excess
plus one. On dividing by $\sqrt K$ its limiting law conditional
on the phases is uniform on $[0,W]$ by the
[single-exit rounding calculation](four-hits-density.md#2-the-conditional-distribution).
Here we also need that calculation conditional on the other
higher residue and phase. Parametrize the integer exit by its
own $R$ and $t=(dR+U)/\sqrt d$, so $K=\lceil t\rceil$.
Include the other higher label among the rotation coordinates
$t\sqrt i$ even if $i\gt d$. Use modulus 210. Their residues
and fractional parts together with $\{t\}$ determine all the
required $K$-phases and residues. The same distinct squarefree
parts give independence in the [rounding lemma](joint-rounding.md).
Conversely each residue test in the $K$ parametrization selects
exactly those $R$ by Section 1, with $K\sim\sqrt d\,R$.
Thus the conditional mean factor is $1/2$ in either parametrization.
Boundary strips have vanishing relative contribution by the
uniform $O(\sqrt K)$ bound whenever a nonpure interval is present.
Finally $\sum_{K\le\sqrt{2X}}\sqrt K\sim (2/3)(2X)^{3/4}$.

## 5. Chains of plateaus

Join two marked plateaus if their target intervals overlap or if
their shifts agree. Every connected component is a path with
**at most four vertices**. The maximum occurs infinitely often.

Indeed overlap pairs one label 6 with one label 7 in the same
triangular row. Repeating a shift can only pair two label 6
vertices in different rows, by the [rescaling theorem](four-hits-shifts.md).
Thus the longest possible path is $7,6,6,7$.
For a numerical example use
```math
 r=749031085548,\qquad l=1834743961076,\qquad K=5l,\ 6l .
```
At both $K$ the two marked intervals end at $C(K)$.
The label 6 indices are $5(6r+1),6(6r+1)$ and their shifts
agree. The [same short verification](../four_hits.py) checks
both exits in both rows exactly. No minimality is claimed here.

For infinitely many examples take $y=(6r+1)/\sqrt6$,
$l=\lceil y\rceil$, $\delta=l-y$, $b=1-\{l/\sqrt7\}$.
These two phases and $\{l\sqrt e\}$ for $e=2,3,5$ are
independent uniforms in the limit. Indeed replace $l$ by $y$
first, using the five rotation steps
$\sqrt6,\sqrt{6/7},\sqrt{12},\sqrt{18},\sqrt{30}$.
Then translating the remaining coordinates by multiples of
$\delta$ preserves their conditional uniformity. Use a small
open neighborhood of
```math
 (\delta,b,\{l\sqrt2\},\{l\sqrt3\},\{l\sqrt5\})
      =(.016562,.047548,.813,.807,.164).
```
At $K=il$, $i=5,6$, one has $x_6=i\delta$ and
$x_7=(2-7ib)/\sqrt7$ near this point. Both higher residues
are allowed, and $x_e=\{il\sqrt e\}/\sqrt e$ for $e=2,3,5$.
Substitution gives strict pure-exit tests in both rows for
both labels. The neighborhood has positive volume. This proves
infinite attainment.
