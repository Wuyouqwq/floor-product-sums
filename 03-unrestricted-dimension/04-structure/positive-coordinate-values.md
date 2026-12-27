# Which positive values occur in optimizers?

Among targets admitting an exact optimizer, **$M=8$ is the first to require three distinct positive values, and $M=38$ the first to require four**. For each such target one can choose [an optimizer with at most four distinct positive values and the minimum number of exceptions](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md). The number of exceptions is the number of positive entries left after removing all occurrences of a most frequent positive value.

Can all positive entries be integer multiples of a common unit? At $M=213$ a feasible vector involves two radicals, but a vector with a single radical has a smaller sum. The first target that requires mixed radicals is $M=381$.

We repeatedly use a local replacement. **First check whether the total contribution to $\Phi$ from pairing the replaced entries with each retained entry changes.** If it stays the same for each retained entry, we need only compare the internal contributions before and after replacement. This takes the same amount of computation whether we retain ten entries or a million.

## Three distinct positive values are necessary at $M=8$

Fix $T(x)=2\sqrt6\approx4.899$ and allow any finite number of nonnegative real coordinates. The following table gives the maximum of $\Phi(x)$ under various restrictions on the number of distinct positive values.

| Number of distinct positive values | Maximum of $\Phi$ | A maximizing vector |
|---|---:|---|
| One | 6 | $(3,3,3,3)/\sqrt6$ |
| At most two | 7 | $(3,3,2)\sqrt6/4$ |
| Unrestricted | 8 | $(4,3,3,2)/\sqrt6$ |

With four equal entries, all six products are $1.5$ and round down to 1. Change the numerators from $(3,3,3,3)$ to $(4,3,3,2)$. The two pairs joining 4 to a 3 each contribute 2 instead of 1, and the two pairs joining 2 to a 3 still contribute 1 each. The pair joining 4 and 2 also still contributes 1, so $\Phi$ increases from 6 to 8. With $k$ equal positive entries we have $\Phi=\binom k2\lfloor24/k^2\rfloor$, which is at most 6 for every $k$.

**Up to permutation and insertion of zeros, the last row gives the unique optimizer.** Suppose $T\le2\sqrt6$ and $\Phi\ge8$. Repeatedly [merge two entries whose product is less than 1](../../00-problem-and-methods.md). This never decreases $\Phi$. At most four positive entries remain, since once all pairwise products are at least 1, every pair sums to at least 2 and the number of positive entries is at most $T$. With at most three entries, the sum of the products before flooring is at most $T^2/3\le8$. Equality requires three equal entries, in which case $\Phi$ is only 6.

With four entries, each pair contributes at least 1. If a pair contributes at least 3, then $T\ge2\sqrt3+2$. If two disjoint pairs each contribute at least 2, then $T\ge4\sqrt2$. Both lower bounds exceed $2\sqrt6$. Thus two pairs contributing at least 2 must share an entry, say $ab,ac\ge2$. Denote the fourth entry by $d$. Then $db,dc\ge1$, so

```math
6\le(a+d)(b+c)\le T^2/4\le6 .
```

Equality throughout gives $ab=ac=2$, $db=dc=1$ and $a+d=b+c$, hence the unique solution in the last row. We must also rule out more positive entries before merging. Every entry is less than 2, so splitting it into two positive entries gives a product less than 1. Splitting numerator 2 or 3 breaks at least one product equal to 1 into two numbers less than 1. When splitting 4, the only way to preserve the contribution of 2 from its pairing with 3 is to split it as $2+2$. This reduces the contribution from its pairing with the original 2 from 1 to 0. Thus every split decreases $\Phi$.

## Local replacements from $M=31,38$ to $`M=200\,762`$

In each row below, divide all numerators by $\sqrt d$. Every retained entry is $\sqrt d$. The entry with numerator $p$ contributes exactly $p$ when paired with any retained entry. Hence a replacement preserving the sum of the numerators requires only a comparison of internal contributions.

| $d$ | Original numerators | New numerators | Internal contribution | Examples yielding optimizers |
|---|---|---|---|---|
| 3 | $(3,3)$ | $(2,2,2)$ | $3\to3$ | Retain 2 entries at $M=18$. Both vectors are optimal |
| 5 | $(5)$ | $(3,2)$ | $0\to1$ | Retain 3, 11 or 15 entries for $M=31,331,601$, respectively |
| 6 | $(6,6)$ | $(4,3,3,2)$ | $6\to8$ | Retain 0 or 2 entries for $M=8,38$, respectively |
| 7 | $(7,7)$ | $(4,4,4,2)$ or $(5,3,3,3)$ | $7\to9$ | Retain 238 entries for $`M=200\,762`$ |

**At $M=31$ two optimizers have different largest coordinates.** Splitting one of the four copies of $\sqrt5$ as in the table increases $\Phi$ from 30 to 31. The seven-entry vector $(8,8,5,5,5,5,4)/\sqrt{20}$ also satisfies $T=4\sqrt5$ and $\Phi=31$. The largest coordinate of the first vector exceeds 2, whereas every entry of the second is less than 2. In either vector, splitting any entry further decreases $\Phi$. [Why are these the only two optimizers?](../01-minimum-sum/targets-31-to-36.md)

**$M=38$ gives lower bounds on both the number of distinct positive values and the largest coordinate.** Append two copies of $\sqrt6$ to the four-entry optimizer at $M=8$. Then $T=4\sqrt6$. The two new entries contribute 6 together, the cross pairs with the original vector contribute $2\times12$, and the original vector contributes 8 internally, giving 38 in all. If every entry has the form $p/\sqrt6$ with $p$ a positive integer and every entry is at most 2, the 169 restricted partitions of the total numerator 24 give a maximum of 36 for $\Phi$. [Verification over all real vectors](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) shows that this is the unique optimizer at $M=38$. Hence the largest coordinate must exceed 2 and four distinct positive values are necessary.

### Why does replacing one group increase $\Phi$ while replacing two restores its original value?

Divide four copies of $\sqrt6$ into two pairs. Each pair can be replaced by the four-entry optimizer for $M=8$ above.

| Groups replaced | Contributions within the two groups | Contribution between groups | $\Phi$ |
|---:|---:|---:|---:|
| 0 | $6+6$ | 24 | 36 |
| 1 | $8+6$ | 24 | 38 |
| 2 | $8+8$ | 20 | 36 |

When both groups are replaced, the numerators $(4,3,3,2)$ of the first group contribute $7,5,5,3$, respectively, in pairs with the second group. The contribution between groups decreases by 4, exactly canceling the increase within the two groups.

The same phenomenon occurs in the construction for $M=31$. Splitting one of four copies of $\sqrt5$ increases $\Phi$ from 30 to 31. Splitting a second reduces the contribution between the two groups $(3,2)$ from 5 to $1+1+1+0=3$, bringing $\Phi$ back to 30.

More generally, for the replacements with $d=5,6,7$ in the table, a single replacement increases $\Phi$ by $b=1,2,2$, respectively. When two groups undergo the same replacement, their mutual contributions change from $5,24,28$ to $3,20,24$, respectively. Thus whenever the original vector contains enough copies of $\sqrt d$, the net increase after replacing $h$ groups is exactly the following change in $\Phi$.

```math
bh-2b\binom h2=bh(2-h).
```

For $h\ge3$ the net increase is negative. The [formula for the lattice maximum](../01-minimum-sum/fixed-lattices.md) further shows that among all vectors of the same sum on the corresponding lattice, $\Phi$ never exceeds its value after a single replacement.

## Which target requires mixed radicals, $M=213$ or $M=381$?

Take six copies of $\sqrt5$ and six of $\sqrt2$. The groups contribute 75 and 30 internally, and each of the 36 cross pairs contributes 3, giving $\Phi=213$. An earlier table listed this vector as optimal. The following table includes a vector with a smaller sum in which every product between distinct positive values is an integer.

| $\Phi(x)$ | Vector $x$ | $T(x)$ |
|---:|---|---:|
| 212 | Eight copies of 2, three of $3/2$ and one of $4/3$ | $131/6$ |
| 213 | Seven copies of 15, four of 21 and one of 35, all divided by $\sqrt{105}$ | **$224/\sqrt{105}$** |
| 213 | Six copies of $\sqrt5$ and six of $\sqrt2$ | $6\sqrt5+6\sqrt2$, greater than $g(213)$ |
| 216 | Nine copies of $\sqrt5$ and one of $4/\sqrt5$ | $49/\sqrt5$ |

The products between the groups with numerators 15, 21 and 35 are 3, 5 and 7, respectively. The internal contributions sum to $2\binom72+4\binom42=66$ and the cross contributions to $7\cdot4\cdot3+7\cdot5+4\cdot7=147$, giving 213 in all. This is the unique optimizer and its largest coordinate is $35/\sqrt{105}\approx3.416$.

**Now consider $M=381$.** Twenty copies of $\sqrt2$ give $\Phi=380$. Replace five of them by three copies of $\sqrt5$ and one of $2/\sqrt5$.

- For each retained $\sqrt2$, the contribution from pairs with it is $5\times2=10$ before the replacement and $3\times3+1=10$ afterwards.
- The internal contribution of the replaced entries changes from $2\binom52=20$ to $5\binom32+3\times2=21$.

Thus $T$ increases by $17/\sqrt5-5\sqrt2\approx0.53156$ and $\Phi$ by 1. Neither change depends on how many entries are retained. For $M\le10^{12}$, the same replacement occurs **65,332 times** in the minimum sum formula.

We have $g(381)=15\sqrt2+17/\sqrt5$, whose square $2539/5+102\sqrt{10}$ is irrational. If every entry were a rational multiple of the square root of the same integer, the square of the sum would be rational. Mixed radicals are therefore necessary. In fact, this vector is the [unique optimizer](../proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md).

**Only two combinations of mixed radicals can occur in an optimizer.** They are $\sqrt2,\sqrt5$ and $\sqrt3,\sqrt6$. Each positive entry is a positive rational multiple of the square root of a squarefree positive integer. Distinct such square roots are linearly independent over the rationals, so all optimizers with the same minimum sum must use the same square classes. [Why every entry has this form](../../00-problem-and-methods.md) · [Complete list of nine mixed-radical forms](../01-minimum-sum/minimum-sum-formula.md)

When $g(M)$ involves mixed radicals, the optimizer subject to $\Phi\ge M$ is always unique, and $\Phi$ exceeds $M$ by at most 1. The second combination first occurs at $`M=19\,325`$. Its unique optimizer consists of 111 copies of $\sqrt3$ together with $(2,3,3,6)/\sqrt6$. The earlier table omitted this entire family.

## Sharp bounds on the largest coordinate, the number of distinct positive values and the number of exceptions

For each target with $N(M)>0$, minimize each of the following three quantities separately over the exact optimizers. For now we exclude [targets without an exact optimizer](../01-minimum-sum/when-exact-optimizers-do-not-exist.md).

| Quantity | Sharp uniform upper bound on the targetwise minimum | A target $M$ attaining it |
|---|---:|---:|
| Largest coordinate | $\sqrt{35/3}$ | 213 |
| Number of distinct positive values | 4 | 38 |
| Number of exceptions | 8 | 1,984,658,083 |

All three bounds also hold for optimizers subject to $\Phi\ge M$. Indeed, when $N(M)=0$, the unique optimizer is an exact optimizer for target $M+1$. **One can always attain the minimum number of exceptions with at most four distinct positive values in [the same optimizer](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md).** Minimizing the largest coordinate as well may be impossible. For example, $g(369)=28$. Nine copies of 2 and ten of 1 give largest coordinate 2 but nine exceptions. Two copies of 3, three of 2 and sixteen of 1 reduce the number of exceptions to five. The [pointwise criterion for the largest coordinate](smallest-possible-largest-coordinate.md) also shows that, apart from $M=213$, the sharp uniform upper bound is $\sqrt7$.

At $M=655$ an earlier search found a vector with eight exceptions, but its sum was $505/\sqrt{180}>37$, whereas $g(655)=37$. Eleven copies of 2 and fifteen of 1 give $T=37$ and $\Phi=655$. To prove that eight exceptions can be necessary, we must rule out every exact optimizer with fewer exceptions.

### At least eight exceptions are necessary at $`M=1\,984\,658\,083`$

[Looking up this target](../../reader.html#score/1984658083) gives $g(M)=771637/\sqrt{150}$. There are exactly two exact optimizers, with the following numerators.

```math
(30^{[25715]},25^{[7]},12),\qquad
(30^{[25715]},25^{[7]},6,6).
```

Both vectors can be checked directly to satisfy $\Phi=M$. By the [unified formula](../01-minimum-sum/minimum-sum-formula.md), under the constraint $T<g(M)$ the maxima of $\Phi$ for the six candidate classes are 1,984,657,505, 1,984,657,951, 1,984,656,377, 1,984,647,002, 1,984,658,082 and 1,984,646,860, respectively. By the [table of equality cases at plateau right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md), the numerator 12 can be split into two equal parts of 6, and this exhausts the possibilities. The two optimizers have 8 and 9 exceptions, so the minimum is 8. This bound guarantees the existence of an optimizer satisfying it. In the interior of a plateau other optimizers may have more exceptions.

## Why can we always achieve at most four distinct positive values and at most eight exceptions together?

**When only the number of distinct positive values is restricted, three usually suffice.** Let $g(M)=p/\sqrt d$, $p=dn+j$ and $0\le j<d$. The standard vector has $n$ copies of $\sqrt d$ and a remainder $j/\sqrt d$. Let $h$ be the difference between its $\Phi$ and the target $M$. If $h\ge0$ and $g(M)$ is an integer, write $h=3q+r$ with $0\le r<3$. Take $q$ copies of 3 and $r$ of 2, then fill with ones to keep the sum unchanged. Each 3 decreases $\Phi$ by 3 and each 2 decreases $\Phi$ by 1. On the other lattices, when $h\ge0$ we can use just the numerators $1,d,d+1$. [The minimum number of distinct positive values](minimum-number-of-distinct-values.md) gives the full construction and identifies all three classes of targets requiring four distinct positive values. They are all plateau right endpoints.

**When only the number of exceptions is restricted, four suffice in the zero-offset case.**

- For integer $g(M)=k$, apply [Gauss's triangular number theorem](https://math.berkeley.edu/~avizeff/additive/talk_3.pdf#page=6). Express the deficit $h$ as a sum of at most three terms $\binom m2$, each corresponding to merging $m$ ones into one entry $m$. If these mergers use $w$ ones altogether, the resulting sum of squares is at least $w^2/3$, so $w^2/3-w\le2h$. For $k\ge28$, the bound $h\le k-2$ gives $w\le(3+\sqrt{9+24h})/2\le k$. For smaller integers one can check [all optimizers for the first 381 targets](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md), and three exceptions still suffice.
- For $p/\sqrt2$, [three squares](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) give at most three exceptions as well.
- For $p/\sqrt d,\ d=3,5,6,7$, [four exceptions suffice](../proofs/08-earlier-constructions-and-lemmas/deviations-from-equal-splitting.md). If $h$ is large, the four exceptions can even be made nearly equal.

For the positive-offset families, the [unified formula](../01-minimum-sum/minimum-sum-formula.md) gives at most eight exceptions. The special target $M=213$ has only five exceptions. When the main entry is $\sqrt6$, the preceding construction with eight exceptions has a positive coefficient in the [frequency formula](../../04-computations/plateau-and-mixed-radical-frequencies.md), so infinitely many targets require eight exceptions. Infinitely many targets require four distinct positive values, and infinitely many require $\sqrt7$.

**Which quantities can attain their minima simultaneously?** The four exceptional entries above may all be different, so restoring the main entry gives five distinct positive values. The [joint construction](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) lets us choose another optimizer with the minimum number of exceptions and at most three distinct exceptional values. If we also minimize the number of distinct positive values, [a conflict already arises at target 39](fewest-values-at-minimum-exceptions.md). [Four choices at target 1,003](simultaneous-constraints.md) illustrate the tradeoffs among the three quantities. [The example with minimum sum one million](../06-random-sampling/extremal-and-random-optimizers.md) illustrates the difference between choosing a particular optimizer and sampling one at random.

## Vectors with equal main entries and at most one remainder

Take $r$ copies of $\sqrt d$ and append $j/\sqrt d$, where $d$ is a positive integer and $0\le j<d$ is an integer. Set $q=dr+j$. The sum $t=T(x)$ and the sum of the floored pairwise products $\Phi(x)=H_d(q)$ for this family are given by

```math
t=q/\sqrt d,\qquad H_d(q)=d\binom r2+rj
=\frac{t^2}2-\frac{t\sqrt d}2+\frac{j(d-j)}{2d}.
```

**Within this family alone**, to maximize $\Phi$ given an upper bound on $T$, it suffices to consider $d=1,2,3,5,6,7$. The family excludes the four-entry optimizer at $M=8$ above.

If $r\ge2$ and $d\ge10$, then $t\ge2\sqrt d$ and $7d/8-3\sqrt d+1>0$. Hence

```math
H_d(q)\le\frac{t^2}2-\frac{t\sqrt d}2+\frac d8
<\frac{(t-1)(t-2)}2\le\binom{\lfloor t\rfloor}2 .
```

Thus taking $\lfloor t\rfloor$ ones strictly increases $\Phi$. If $r=1,j>0$, then $\Phi=j$. Replacing the vector by two copies of $\sqrt j$ preserves $\Phi$ without increasing the sum, reducing to the case $r=2$. The cases $r=0$ and $r=1,j=0$ give $\Phi=0$ and can be handled separately.

Finally we eliminate $d=4,8,9$. The following table lists the increases in $\Phi$ after replacement in order of $j$ starting at zero. Each replacement leaves $T$ no larger and $\Phi$ no smaller.

| Original parameter $d$ | New $\Phi$ | Increase in $\Phi$ |
|---:|---|---|
| 4 | $H_1(\lfloor q/2\rfloor)$ | $r,0,r,0$ |
| 8 | $H_2(\lfloor q/2\rfloor)$ | $2r,r,2r,r,2r,r,2r+1,r+1$ |
| 9 | $H_1(\lfloor q/3\rfloor)$ | $3r,2r,r,3r,2r,r,3r+1,2r+1,r+1$ |

[Why replacing one group suffices on a lattice](../01-minimum-sum/fixed-lattices.md) · [Corrections to the table for a trillion targets](../../04-computations/corrections-through-one-trillion.md) · [Conjectures and progress](../../conjectures-and-results.md) · [Home](../../README.md)
