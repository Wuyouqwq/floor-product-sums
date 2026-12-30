# The second term counts collisions of scores

Start with [one of three persistent ties](four-hits.md#1-three-ways-to-get-the-first-three-scores).
At its first switch the other piece usually adds a fourth score.
How often does it give only scores already on the list?

**Theorem.** The number of these failures with $M\le X$ is
asymptotic to $bX^{1/4}\log X$, where
```math
 b=\frac{1}{2^{5/4}\pi^2}
 \left(\frac{18I_{62}+12I_{63}+12I_{65}}{\sqrt6}
       +\sqrt7\,(I_{72}+I_{73}+I_{75}+I_{76})\right)
 =0.00225904642\ldots .
```
Here $I_{de}$ is the [winning integral](record-density.md#1-constants-and-the-distribution-of-the-shift).
Subtracting from the [count before the switch](persistent-ties.md#3-a-frequency-for-every-line),
whose error is $O_\epsilon(X^\epsilon)$, proves the
[two-term formula](four-hits-density.md). There is no corresponding
logarithm when the fourth score is distinct and fixed.

## 1. The five factorizations

The pure price always supplies a new score. A lower price using
a noninteger tail requires a bounded difference between $8eM$
and a square for some $e\lt d$. This follows from the
[selection rule](../all-targets.md) for the bounded offsets
from $H_e(q)$ or $C(k)$. Along our higher row there are only
$O(\log(2X))$ such targets, by the
[bounded norm argument](record-density.md#2-which-integral-solutions-give-a-switch).
For a stable tail or label 4 use $e=1$. The two square classes
are always distinct.

For an integer lower label $e$ and $k\ge1000$ write
$M=eC(S)+uS+z$. By [the large-tail rule](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint),
failure means precisely one of the following.

* $z=-j,-1,0$ with zero slack.
* $z=1$ for $e=5,6$ or $z=2$ for $e=6$ with positive slack.

All nonsquare $D=(2U-d)^2+8d(j+z)$ give $O(X^{1/4})$ by the
[nonsquare estimate](four-hits-gaps.md#3-why-the-same-count-applies).
For square $D$ precisely the following five lines remain.
In each line every lower integer label $2,3,5,6$ less than $d$
is allowed. The rightmost columns give the density $K_*$ of
directions, including the fraction of allowed steps on each line.

| $(d,U,j)$ | $z$ | $D$ | $2(M-z)$ | $\pi^2 K_*$ for even $e$ | For odd $e$ |
|:---|---:|---:|:---|---:|---:|
| $(6,5,2)$ | $-2$ | 16 | $R(6R+4)$ | $9/2$ | 3 |
| $(6,5,2)$ | $-1$ | 64 | $(3R-1)(2R+2)$ | $9/2$ | 3 |
| $(6,6,3)$ | $-3$ | 36 | $R(6R+6)$ | 9 | 6 |
| $(7,5,2)$ | $-2$ | 9 | $R(7R+3)$ | $7/2$ | $7/2$ |
| $(7,5,2)$ | $0$ | 121 | $(R+1)(7R-4)$ | $7/2$ | $7/2$ |

The same winning conditions as in the
[fixed-gap calculation](four-hits-gaps.md#2-reduction-to-two-integer-indices)
apply to these five lines. In particular $u$ tends to infinity
on the strict interior and the stipulated lower slack and score
are realized. We count first exits, so the lines are disjoint
after requiring the two winning labels.

## 2. The direction weights

Use the [split count](record-density.md#3-why-a-square-adds-a-logarithm),
Sections 3–6 there. The modification is that a prime dividing
$d$ may divide the determinant of the two factors too. Here is
the full correction for these five lines.

Write the two factors in either order as $fR+b_1,gR+b_2$
with $fg=d$. Put $s=S$, $l=eS+2u-e$. Then $sl=2(M-z)$ and
$l-es\equiv e\bmod2$. There is a unique decomposition
```math
 fR+b_1=An,\qquad s=Bn,\qquad
 gR+b_2=Bm,\qquad l=Am,\qquad (A,B)=1.
```
Indeed reduce the first factor divided by $s$. Define
$a_0=(A,f)$ and $b_0=(B,g)$ using gcd notation. The necessary
and sufficient integrality conditions before parity are
$a_0\mid b_1$, $b_0\mid b_2$. The two congruences then determine
one progression of $R$ of step $AB/(a_0b_0)$ by coprimality.
The increments of $n,m$ are $fB/(a_0b_0),gA/(a_0b_0)$.
Thus weight a direction by $a_0b_0$ times the fraction of steps
satisfying $Am-eBn\equiv e\bmod2$, or zero if inadmissible.

The primitive direction density is $6/\pi^2$. At an odd prime
$p$ dividing $d$ the relevant coordinate is divisible by $p$
on a fraction $1/(p+1)$ of primitive pairs. There is no other
condition at $p$. If the corresponding constant term is a unit,
the average multiplier is $p/(p+1)$. If divisible, the multiplier
is $2p/(p+1)$ since the progression is then $p$ times denser.
At 3 this gives $3/4,3/4,3/2$ respectively. At 7 it gives $7/8$.

For $d=7$ the determinant is odd. Reducing the line equation
modulo 2 gives $Bm+An\equiv1$, so the parity table of the
[split count](record-density.md#4-direction-density-and-the-competing-prices)
gives average $2/3$ for either parity of $e$.

For $d=6$ the even factor has both coefficients even.
In the displayed order $g$ is even. When $B$ is odd, $m$ is
even while $n$ alternates. When $B$ is even, $m$ alternates
and the factor at 2 in $a_0b_0$ is 2. In reverse order exchange
the roles of $(A,n)$ and $(B,m)$ before imposing parity.
This gives the following weights **including** the step change.

| Order | $e$ | $A$ even | $B$ even | Both odd | Average |
|:---|:---|---:|---:|---:|---:|
| Displayed | even | 1 | 1 | 1 | 1 |
| Displayed | odd | $1/2$ | 1 | $1/2$ | $2/3$ |
| Reversed | even | 2 | $1/2$ | $1/2$ | 1 |
| Reversed | odd | 1 | $1/2$ | $1/2$ | $2/3$ |

The prime weights multiply because primitive residue pairs are
uniform and independent at 2 and the odd prime. This proves
the last two columns of the first table.

## 3. Counting the lines

For clarity the other steps of the split count still apply.
Write $H=(2X)^{1/4}$ and work on a fixed positive shell of
$\sqrt{2M}/H^2$. The other order has denominator $n/(m,n)$
and $(m,n)$ divides $|fb_2-gb_1|=\sqrt D$, a fixed nonzero
integer. Thus one denominator is $O(H)$ and the two middle
logarithmic ranges in that proof are disjoint. The reduced
direction $A/B$ still lies within $O(1/H)$ of $f\sqrt{e/d}$.
The step of $R$ has changed by at most a factor $d$, so the
same upper bounds discard the outer ranges.

The determinant-one change in the [direction count](record-density.md#4-direction-density-and-the-competing-prices)
preserves primitive classes modulo $2d$ up to permutation.
A parity progression changes the phase step $\beta AB$ there
only by a nonzero rational factor from a fixed finite set.
The required independence of $1,\sqrt{de},\beta$ holds in
all seven pairs, by the distinct squarefree parts of $di$.
Therefore the same cancellation proof works. In the continuous
measure use step $AB$ and insert exactly the weight in Section 2.
Both orders have the same mean weight. Integration gives
```math
 \frac{K_* I_{de}}{2^{5/4}\sqrt d}\ X^{1/4}\log X
```
as the leading term for each pair and factorization.
Summing the five lines gives the stated $b$.
