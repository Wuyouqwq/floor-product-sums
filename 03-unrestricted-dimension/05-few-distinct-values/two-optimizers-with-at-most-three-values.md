# How large can the total be if exactly two exact optimizers use at most three distinct positive values?

For target $M$, write $N$ for the number of exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, and $K_3$ for the number using at most three distinct positive values. Ignore permutations and insertion or deletion of zeros. [When K₃ = 1](one-optimizer-with-at-most-three-values.md), the maximum of $N$ is 1,125. **When $K_3=2$, the maximum of $N$ is 10,077,097,301.** This maximum first occurs at [target 1,703,087](../../reader.html#score/1703087) and recurs infinitely often.

## Which two of the more than ten billion exact optimizers use at most three distinct positive values?

Here $g(M)=754\sqrt6$. The table lists the numerators of the two vectors. Divide each numerator by $\sqrt6$.

| Optimizer | Most frequent numerator | Other numerators | Exceptions | Positive entries |
|---|---:|---|---:|---:|
| First | 745 copies of 6 | One 2 and one 52 | 2 | 747 |
| Second | 715 copies of 6 | 17 copies of 1 and 31 of 7 | 48 | 763 |

Delete all occurrences of a most frequent positive value. Each remaining positive entry counts as an exception. From the first optimizer to the second, the number of exceptions increases from 2 to 48 while the largest coordinate decreases from $52/\sqrt6$ to $7/\sqrt6$.

**Only pairs within the replaced block need to be counted.** Start with 754 copies of numerator 6, giving $`\Phi=6\binom{754}2=1\,703\,286`$. Replace some of the numerators without changing their sum. Each retained 6 contributes exactly $b$ when paired with numerator $b$, so the total contribution of pairs crossing the block boundary is unchanged.

- Replace 9 copies of 6 by 2 and 52. The internal contribution falls from $6\binom92=216$ to $\lfloor 2\times52/6\rfloor=17$, **a decrease of 199**.
- Replace 39 copies of 6 by 17 copies of 1 and 31 of 7. The internal contribution falls from $6\binom{39}2=4446$ to $17\times31+8\binom{31}2=4247$, **again a decrease of 199**.

Both replacements give $`\Phi=1\,703\,286-199=1\,703\,087`$. The deficit of 199 is measured from the value of $\Phi$ when every numerator is 6. The right endpoint of this plateau is 1,703,288, which is 2 above that baseline.

**Another example on the same plateau.** Increasing the target by 42 to [1,703,129](../../reader.html#score/1703129) still gives $K_3=2$. The first optimizer replaces 11 copies of 6 by 26 and 40. The second replaces 38 copies of 6 by 11 copies of 1 and 31 of 7. Both replacements decrease $\Phi$ by 157. Here $`N=1\,065\,413\,161`$.

## The 19 possible totals

**Theorem.** If $K_3=2$, the **19 possible values** of $N$ are precisely those in the first column below. Each occurs infinitely often. The table counts only targets with $K_3=2$. Here $R_3$ is the smaller of the two numbers of exceptions.

First compute $g(M)$ using the [uniform formula](../01-minimum-sum/minimum-sum-formula.md). If $g(M)=p/\sqrt d$, write $p=dn+j$ with $0\le j<d$ and define the deficit $h=d\binom n2+nj-M$. For example, the opening target with over ten billion exact optimizers corresponds to $d=6,n=754,j=0,h=199$.

| Total $N$ | Least $M$ | Occurrences for $M\le10^{12}$ | Parameters $(d,j,h)$ | Upper bound on $R_3$ |
|---:|---:|---:|---|---:|
| 2 | [2](../../reader.html#score/2) | 7,937,495 | Several cases, given below | 8 |
| 3 | [785](../../reader.html#score/785) | 24,567 | $(6,2,-1)$ or $(6,4,-1)$ | 3 |
| 4 | [127](../../reader.html#score/127) | 792,840 | $(2,0,5)$ | 2 |
| 5 | [1,091](../../reader.html#score/1091) | 56,992 | $(5,2,1)$ | 2 |
| 11 | [467](../../reader.html#score/467) | 56,996 | $(5,1,2)$ | 2 |
| 17 | [409](../../reader.html#score/409) | 792,786 | $(2,0,11)$ | 4 |
| 25 | [539](../../reader.html#score/539) | 792,772 | $(2,0,13)$ | 2 |
| 50 | [535](../../reader.html#score/535) | 792,741 | $(2,0,17)$ | 2 |
| 268 | [15,761](../../reader.html#score/15761) | 12,277 | $(6,0,7)$ | 8 |
| 322 | [2,225](../../reader.html#score/2225) | 792,624 | $(2,0,31)$ | 6 |
| 2,771 | [5,799](../../reader.html#score/5799) | 792,468 | $(2,0,53)$ | 2 |
| 4,047 | [58,361](../../reader.html#score/58361) | 12,259 | $(6,0,19)$ | **14** |
| 12,893 | [11,057](../../reader.html#score/11057) | 792,315 | $(2,0,73)$ | 2 |
| 121,488 | [19,351](../../reader.html#score/19351) | 792,060 | $(2,0,109)$ | 2 |
| 316,574 | [19,333](../../reader.html#score/19333) | 791,946 | $(2,0,127)$ | 6 |
| 4,887,725 | [234,281](../../reader.html#score/234281) | 12,202 | $(6,0,79)$ | 2 |
| 97,547,886 | [135,521](../../reader.html#score/135521) | 791,006 | $(2,0,271)$ | 8 |
| 1,065,413,161 | [1,703,129](../../reader.html#score/1703129) | 12,122 | $(6,0,157)$ | 2 |
| 10,077,097,301 | [1,703,087](../../reader.html#score/1703087) | 12,088 | $(6,0,199)$ | 2 |

**If $K_3=2$ and $N>10^9$, then necessarily $g(M)=n\sqrt6$ and $`h\in\{157,199\}`$.** Among $M\le10^{12}$, there are **16,060,556 occurrences** of $K_3=2$. Of these, 7,937,495 have $N=2$ and 12,088 attain the maximum of $N$.

## Why is there no twentieth value?

First determine which targets satisfy $K_3=2$. Then use the [partition formula](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) to count all exact optimizers at these targets. The second step involves only finitely many deficits.

### The five nonintegral lattices

The [complete proof for the five nonintegral lattices](../proofs/06-restricted-counts/small-restricted-counts-on-five-lattices.md) constructs at least three optimizers meeting the restriction for all sufficiently large deficits and counts the remaining cases individually. This gives all triples $(d,j,h)$, including negative deficits and three small targets.

The table above lists all cases with $N>2$. Integer partitions give the exact total in each row without having to enumerate over ten billion optimizers. The following remaining cases on nonintegral lattices have $N=K_3=2$.

- For $d=2$, the possibilities for $(j,h)$ are $(0,0),(1,1),(1,2)$.
- For $d=3$, the possibilities for $(j,h)$ are $(0,1),(1,0),(2,0)$, excluding $M=17$.
- For $d=5$, we have $M=31$, with one optimizer off the main lattice.
- For $d=7$, the possibilities for $(j,h)$ are $(0,-2),(3,-1),(4,-1)$.

### Integer values of $g(M)$

By the [common criterion for integer minimum sums](one-optimizer-with-at-most-three-values.md), if $g(M)=k$ is an integer, then $K_3=2$ holds if and only if $h=\binom k2-M$ is 3, 4 or 5 and **$M\ne32$**. In this case $N=2$. One optimizer uses $h$ copies of 2 and the other uses one 3 and $h-3$ copies of 2. Fill the remaining sum with ones in both cases.

[Target 32](../../reader.html#score/32) has $g(32)=9$ and deficit 4. In addition to the two integer optimizers, we can take three 2s and two copies of $3/2$, or four 2s and two copies of $1/2$. All four optimizers satisfy the restriction.

### Remaining cases and frequencies

The [classification of optimizers at right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) shows that in the positive-offset cases with two or four exact optimizers, every optimizer has at most three distinct positive values. All other cases have at most one exact optimizer. Thus here $K_3=2$ is possible only when $N=2$.

Each fixed deficit recurs on the corresponding zero-offset plateaus. By the [frequency theorem](../../04-computations/plateau-and-mixed-radical-frequencies.md), the count for each such case has a main term proportional to $\sqrt X$ with positive coefficient. Each of the 19 totals occurs in at least one such case. The frequencies in the table were computed exactly, plateau by plateau. See the [verification program and frequency coefficients](../proofs/06-restricted-counts/fixed-restricted-counts.md).

## The maximum of $R_3$ occurs at a total of 4,047

For $K_3=1$ the unique optimizer meeting the restriction has at most 14 exceptions. For $K_3=2$, choosing the better of the two optimizers still requires **at most 14 exceptions**.

For $N=2$ both optimizers satisfy the restriction, so the [bound of eight exceptions](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) applies directly. In each of the other 18 rows, list the two optimizers using the [equations for two residual values](../proofs/06-restricted-counts/small-restricted-counts-on-five-lattices.md), remove the main numerator $d$, and take the smaller number of remaining entries. This gives the stated upper bound on $R_3$. If another numerator is more frequent, removing it instead can only decrease the number of exceptions.

Equality holds at [target 58,361](../../reader.html#score/58361). The two optimizers have 18 and 14 exceptions, respectively. Allowing a fourth distinct positive value reduces the minimum to 3. The example with over ten billion exact optimizers at the start requires just two exceptions.

When $K_3=3$, both bounds change. [The maximum total has 19 digits and the maximum of the minimum number of exceptions is 30](three-optimizers-with-at-most-three-values.md).
