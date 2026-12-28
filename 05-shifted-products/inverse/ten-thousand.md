# Seven prices for every target above 49,995,000

Let $`0<c<1`$ and fix a positive integer $M$. We minimize
```math
\sum_i x_i \quad\text{subject to}\quad
\sum_{i\lt j}\lfloor x_i x_j+c\rfloor\ge M
```
over finite nonnegative lists of any length. Write $C(k)=k(k-1)/2$,
$M=C(k)+j$ with $1\le j\le k$, and use normalized coordinates
$`y_i=x_i/\sqrt{1-c}`$. Then $`k<\sum y_i\le k+1`$ at the minimum by
[sampling](finite-method.md). Set $a_i=(i-c)/(1-c)$, $`Q_i=\sqrt{a_i}`$
and $L=6-2\sqrt2$. Zeros and permutations are immaterial.

**Theorem.** For every $k\ge10000$ and **every** $`0<c<1`$ the minimum
is given by at most seven explicit prices. Use [Section 1 of the
seven-row formula](seven-rows.md), with the stable answer alone for
$ck\ge L$. These rules also give **all** minimizers. At a winning
integer index take every longest qualifying partition, and at a tie
keep both winning rows. The successive winning labels on open
intervals of $c$ strictly decrease and end in row 1. No three
selected rows can tie.

The restricted problem $k\ge10000$ requires at most thirty
[two-multiplicity families](sharp/two-multiplicities.md), and requires
[exactly thirty](sharp/forced.md) throughout $`0<c\le3\cdot10^{-6}`$.
For the forward maximum on $`[k,k+1)`$ the [39-candidate rule](stability/uniform-catalogue.md)
is exact as well. These conclusions strengthen the former sufficient
bound $k\ge10^{12}$. The argument here is independent of the
[classification for smaller targets](all-targets.md).

## Why the list is exhaustive

Take an arbitrary minimizer for the stated inequality. We never
assume it scores exactly $M$. If $ck\ge L$, the [stable formula](stable-formula.md)
and its [equality cases](tailopt/exact-targets.md) apply directly.
Suppose $`0<ck<L`$. The [concentration theorem](maxgain/anchor-upgrade.md)
gives the following two alternatives.

1. For some $`d\in\{2,3,5,6,7\}`$ exact copies of $Q_d$ contribute
   at least $k/10$ to the sum. The [rescaling theorem](maxgain/rescale-upgrade.md)
   at precisely this threshold gives either a partition in labels
   $1,\ldots,d$ or one of the positive-offset tails with copies of
   $Q_d$. Its projection and splitting arguments recover the original
   entries, including cases in which several lists have the same
   price.
2. The sum outside $`[1,1.09]\cup[Q_4,2.09]`$ is less than 360.
   These intervals lie in $`[1,4/3]\cup[Q_4,Q_5)`$, and
   $`360\le0.036k<0.041k`$. The [integer concentration theorem](maxgain/integer-upgrade.md)
   applies. The only possibilities are the stable list or row 4.
   Indeed $`c<L/10000<0.001`$, so the two cheaper stable choices
   are the ones used in the seven-row formula.

Both proofs permit the price $k+1$. Conversely every qualified list
in the formula reaches the target. The [selection and slope estimates](sharp/switch-small.md)
therefore prove the value assertion and recover all global ties.
For $`0<ck\le4`$ the normalized prices have strictly ordered slopes
as functions of $ck$, separated by more than $0.0007$. The
[rational](sharp/rational-small.md) and
[irrational](sharp/irrational-small.md) exclusions rule out three
selected prices meeting. For $ck\ge L$ the stable row gives the
price, with the endpoint convention of the stable theorem.

A distinction about discarded prices matters here. At $k=10001$
the order of two candidates **within** row 2 can reverse when
both cost more than $k+1$. Section 5 of the slope estimates gives
the example. At $k\ge18000$ even that issue disappears. The
global comparison above loses no solutions at the lower cutoff.

## Forward queries and families

At sum $`S\in[k,k+1)`$ the score is at least $C(k)$. If it exceeds
this baseline, apply the theorem at the maximum score itself. A
minimizer at that target fits the budget. Thus some maximizing list
is among the fixed tails, the stable choices and the integer rows.
The [two-index argument](sharp/one-table.md) and the
[integer menu](cert/integer-menu.md) reduce these to 39 evaluations.
For the count of families, if $c\ge L/10000$, all rows considered are
stable and at most three families suffice. Otherwise $`c<0.001`$ and
the eleven fixed-tail and nineteen integer families of
[the cover](sharp/two-multiplicities.md) apply at the required
indices. The lower bound uses [34 concrete targets](sharp/forced.md).

This is a computer-assisted theorem. The concentration argument
uses rational inequalities, the integer and mixed cases specify
the modifications to the ordinary finite checks, and the
rational tie proof includes a small finite enumeration. The original
[large-cutoff proof](maxgain/first-anchor.md) remains separately
available.
