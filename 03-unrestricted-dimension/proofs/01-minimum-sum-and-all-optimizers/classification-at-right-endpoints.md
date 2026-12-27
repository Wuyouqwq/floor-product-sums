# At most six exact optimizers at each plateau right endpoint

**Theorem.** In unrestricted dimension, $g(M)<g(M+1)$ implies $1\le N(M)\le6$. Here $g(M)$ is the minimum sum subject to $\Phi(x)\ge M$, and $N(M)$ counts only exact optimizers, which satisfy $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and zero padding. The strict inequality means that $M$ is the right endpoint of a plateau, so every optimizer is exact. The upper bound is first attained at $M=216$ and is attained infinitely often thereafter. Although $N(215)=11$, we have $g(215)=g(216)$, so the hypothesis fails.

For $1\le M\le380$ see the [table of individual results](../../../04-computations/exact-results-through-381.md) and the [interval proof over the reals](real-interval-proof-through-381.md). We treat $M\ge381$ below. First use the [unified formula](../../01-minimum-sum/minimum-sum-formula.md) to determine the main entry, numerator residue and offset attaining the minimum sum. Here we determine all equality cases row by row. The [global proof](52-families-and-endpoint-optimizers.md) separately rules out competing rows and real solutions outside the table. There are also independent uniqueness proofs for [M = 381](uniqueness-at-213-and-381.md) and [M = 786](five-critical-values.md).

## Reading the two tables

**Zero offset.** All scaled entries $`t_i=\sqrt d\,x_i`$ are integers. Since the total numerator satisfies $`p=\sqrt d\,g(M)>28\sqrt d\ge3d`$, we can directly use the table of periodic counts in [Maximum and number of equality cases on a fixed lattice](../../01-minimum-sum/fixed-lattices.md). After consolidation, odd numerators for main entry 2 have positive offset, so they add no zero-offset optimizer. The counts below are in order of $p\bmod d=0,1,\ldots,d-1$, combining both parities for $d=1$.

| $d$ | Exact optimizers when the zero-offset row gives the minimum sum |
|---:|---|
| 1 | 1 |
| 2 | 2, 1 |
| 3 | 4, 2, 2 |
| 5 | 1, 6, 5, 5, 6 |
| 6 | 1, 6, 3, 2, 3, 6 |
| 7 | 2, 6, 4, 2, 2, 4, 6 |

**Positive offset.** Among the 52 families, order the positive offsets for each main entry and residue from smallest to largest. For example, for $d=5$ and residue 2 the three offsets are $1/4,1/2,4\sqrt{10}-12$, in order. When the respective construction gives the minimum sum, the counts are 1, 2 and 1. The table includes additional vectors obtained by splitting a main entry or a remaining entry.

| $d$ after consolidation | Residue | Counts in increasing order of positive offset |
|---:|---|---|
| 1 | Both parities | 1, 2 |
| 2 | 0, 1 | 1, 1 |
| 3 | 0 | 2, 1 |
| 3 | 1, 2 | 1 |
| 5 | 0 | 4 |
| 5 | 1 | 1, 1 |
| 5 | 2 | 1, 2, 1 |
| 5 | 3 | 1, 2 |
| 5 | 4 | 1, 1, 1 |
| 6 | 1 to 5 | 2 |
| 7 | All | No positive offset |

We use scaled coordinates $`t_i=\sqrt d\,x_i`$, with superscripts denoting multiplicity. We may append copies of $d$, their number uniquely determined by $g(M)$. Write $`b_i=\lfloor t_i\rfloor,\ f_i=\{t_i\},\ B=\sum b_i,\ E=\sum f_i`$. For $B=dn+j$ put $\Delta=\Phi-H_d(B)$, where $H_d(B)=d\binom n2+nj$.

**Why must a reverse split preserve the contribution on each edge?** When two entries with product less than $d$ merge, $E<1$ ensures that $B,E$ are preserved and the objective cannot decrease. At a plateau's right endpoint the objective is already maximal among vectors of sum at most $g(M)$, so it must stay unchanged. A reverse split $u+v=t_i$ requires $uv<d$. The two entries contribute zero against one another and their total contribution against each other entry cannot increase, so each such contribution must remain unchanged. If $t_i t_k=md$, both $u t_k/d$ and $v t_k/d$ must be positive integers. In particular, $m=1$ precludes splitting either endpoint, and $m=2$ permits only equal halves. For smaller targets on the same plateau we must [allow the objective to decrease](reduction-to-integer-partitions.md).

## Main entries 1, 2 and $\sqrt2$

By the [table of equality cases for main entries 1 and 2](main-value-1-or-2.md), the minimum offset for main entry 1 under $\Delta\ge1$ strictly exceeds $2/3$. Both positive offsets use main entry 2, with scaling parameter $d=4$. For offset $2/3$ take $(4/3,3^a)$, where $a=2,4$ correspond to odd and even numerators after consolidation, respectively. For offset $5/6$ take $(8/3,3^a)$, where $a=3,5$ correspond to odd and even numerators, respectively. The entry $8/3$ may also split into two copies of $4/3$. Since each extra 4 increases the consolidated numerator by 2, only one value of $a$ works for a given parity. The two offsets therefore give 1 and 2 optimizers, respectively.

For [main entry √2](main-value-root-2.md) each positive offset gives a unique equality case. In particular, the last offset for even numerators corresponds to $\Delta=3$ and still gives only one optimizer.

## Main entry $\sqrt3$

Uniqueness for offset $7\sqrt2-9$ was proved in the [analysis of main entry √3](main-value-root-3.md). For $\Delta\ge1$ the original program checked the open range $E<1/2$. We now include the boundary $E=1/2$ with $\Delta\ge1$. In the notation of that proof, $S=6\Delta+j(3-j)$ and $j=B\bmod3$, so $S\ge6$.

After merging we still have $b_i\le5$. At $E=1/2$ the bracketed expression controlling large integer parts in the original proof is at most $b(4-b)$. Thus if any $b\ge6$ occurs, even subtracting only 12 gives $S<18-12=6$. Repeatedly delete entries whose removal does not decrease $S$. Only integer entries can be deleted, since otherwise we would have $E<1/2$ while still satisfying $S\ge6$, contrary to the established lower bound.

To reproduce the check, copy the complete program at the end of the [proof for main entry √3](main-value-root-3.md). Of the three final calls keep only `verify(5,10,0,6)`. Replace two lines in the function as shown below, preserving their original indentation and all other code.

~~~{.python .fragment}
A, step = a*D//20 + 1, D//10
# Replace the condition starting with h == 12 by the next line, keeping its body.
if sorted(b for b,l,u in H) in ([1,2], [1,2,2]):
~~~

Raising the upper endpoint by one integer unit puts $E=1/2$ strictly within the range. Here $D=10240$. Each edge of positive excess incident to class 3 still requires a fractional sum exceeding $1/2$, and the original tail bounds and deletion criteria apply. The four counts are $537,25,25,10$, in order. The last counts only boxes left for hand calculation. The remaining patterns of integer parts are $(1,2)$ and $(1,2,2)$. After merging, an entry in class 1 and an entry in class 2 must have product at least 3. With total fractional part at most $1/2$ this is possible only for $3/2$ paired with the integer 2. Thus even after restoring the deleted integers, the only noninteger entry is a single $3/2$.

After merging, the integer 1 cannot coexist with $3/2$. If a 5 occurs, split it into 3 and 2. The new pair contributes 2, the contribution against $3/2$ changes from 2 to $1+1$, and all other contributions remain unchanged, contradicting maximality of $\Phi$. Omit the copies of 3, which do not affect the increment, and let $a,b$ count the copies of 2 and 4, respectively. Substitution gives

```math
S=2+5a-a^2+b-b^2-4ab.
```

The condition $S\ge6$ requires $b=0,\ 1\le a\le4$. The four patterns $(3/2,2^a)$ give residues $0,2,1,0$, respectively. Each 2 has product exactly 3 with $3/2$, so neither endpoint can split. Splitting an integer 3 into 1 and 2 would decrease the total contribution against an external 2. Thus residue 0 gives exactly two optimizers and the other two residues give one each.

## Main entry $\sqrt5$

For $E=3(\sqrt{10}-3)$ or $4(\sqrt{10}-3)$, the proof of the minimum offsets already restricts the reduced vectors to three or four copies of $\sqrt{10}$, respectively, with an extra 2 determined by the residue. Each deleted entry of class 5 must be the integer 5, since otherwise deletion would yield a smaller offset. Splitting $\sqrt{10}$ while preserving its total contribution of 2 against another $\sqrt{10}$ requires equal halves, but their integer parts sum to only 2. When splitting an integer 2 or 5, preserving the sum of the integer parts and requiring product below 5 permit only $1+1$ or $1+4$, respectively. Both reduce the total contribution against $\sqrt{10}$. Thus each of these cases has a unique optimizer.

To include the boundaries $E=1/4,1/2$ in the check, copy the complete program at the end of the [proof for main entry √5](main-value-root-5.md). Replace the original `for K, E` loop header and the `if E<=42:` condition by the two lines below, respectively, preserving their original indentation and all other code.

~~~{.python .fragment}
for K, E in enumerate((22, 43), 1):
    # Leave all other code unchanged. Use this condition for the carry-edge restriction.
    if E <= 43:
~~~

The program scales $E$ by 84. The two new strict upper bounds $22/84,43/84$ are still below $2/3$. Among edges within and between classes 3 and 6, two disjoint edges with carries would require a total fractional part greater than $4/7>43/84$, so the original intersection constraint still applies. The maxima of the bound $A$ in the two runs are $34393/1764,247297/7056$. Substitution into the expression used in the original proof to exclude $M\ge8$ gives values below 10 and 20, respectively. Both maxima exceed $10K$ by less than 16. Of the four cutoffs in the original proof, $p\ge3$ incurs a loss of at least $3\cdot7(2-2\cdot43/84)>20$ and the other three each cost at least 20. Thus the original enumeration range suffices.

| $K$ | Multiplicity vectors passing the initial test | Integer parts still to check |
|---:|---:|---|
| 1, nonzero residue | 15 | $(1,4^a)$, $2\le a\le5$ |
| 2 | 83 | $(2,4^a)$, $2\le a\le7$, and $(2,4^4,7)$, $(3^3)$, $(2,3^3)$ |

In the first row the contribution of a pair from classes 1 and 4 must be 1. Thus the entire fractional part belongs to the entry in class 1, giving $(5/4,4^a)$. In the second row the two patterns with three copies of 3 have residues 4 and 1, already treated by the smaller offset $3(\sqrt{10}-3)$. For $(2,4^4,7)$ the objective before carries is 44 and must reach $H_5(25)+2=52$. Without a carry between classes 2 and 4 it can increase by at most 5. With such a carry the entire fractional part must lie in class 2, precluding a carry between classes 4 and 7, and the increase is still at most 5.

For the remaining pattern $(2,4^a)$, the condition $\Delta\ge2$ requires at least one carry between classes 2 and 4, forcing $(5/2,4^a)$. Direct substitution gives residue 0 for both $a=2,7$ and residues 2 and 3 for $a=5,4$, respectively. The other two residues already have smaller offsets. Again, each deleted entry in class 5 can only be an integer 5.

The only possible reverse split of an integer 5 is $1+4$, which reduces the total contribution against an external 4. Since $5/4$ and 4 have product exactly 5, neither can split. The product of $5/2$ and 4 is 10, so $5/2$ can only split into two copies of $5/4$, which indeed preserves the objective. Each contributes 1 against every 4 and cannot split further. An entry 4 could only split into two copies of 2, reducing its total contribution against another 4. Thus offset $1/4$ gives one optimizer for each applicable residue, and offset $1/2$ gives four for residue 0 and two each for residues 2 and 3.

## Main entry $\sqrt6$

We need only consider a nonzero residue with $E=2/5$ and $\Delta=2$. Then $C=24+j(6-j)\ge29$. Use the [quadratic bound for main entry √6](main-value-root-6-or-root-7.md). If no pair of type $(2,5)$ has a carry after merging, the rows with no carries and with carries only of type $(1,5)$ still give $C\le28+(2/5)^2<29$ at $e=2/5$. We have made the bound on the sum of the fractional parts non-strict, but the sole additional possible carry type $(2,5)$ was excluded separately. Thus some pair of type $(2,5)$ must have a carry. Its product is at least 12, forcing the entire fractional part onto the entry of class 2. This entry is $12/5$ and all others are integers.

If an integer $b\ge7$ occurs, split it into $6,b-6$. The new pair contributes $b-6$. Only the total contribution against $12/5$ can decrease, by at most 1, and for $b=7$ even that contribution stays unchanged. In all cases this contradicts maximality of $\Phi$. After merging, no 1 or 2 can remain, since its product with $12/5$ would be less than 6. Omit the copies of 6, which do not affect the increment, and let $a,b,m$ count the copies of 3, 4 and 5, respectively, with $m\ge1$. Substitution gives

```math
C=8+m(10-m)+3a(4-a-2m)+4b(2-b-m).
```

For $m=1,2$ the expression is at most 20 and 24, respectively. When $m\ge3$ and $a+b>0$, the last two terms sum to at most $-8$, again precluding 29. Hence $a=b=0,\ 3\le m\le7$. The five values of $m$ give distinct nonzero residues.

A reverse split of $12/5$ must give two equal entries $6/5$, which preserves the objective. Both have product 6 with a 5 and cannot split further. Splitting a 5 while preserving the total contribution of 2 against $12/5$ requires equal halves, but their integer parts sum to less than 5. The only possible split of 6 is $1+5$, which reduces the total contribution against an external 5. Thus each nonzero residue gives exactly two optimizers.


## Frequency of plateau right endpoints with six optimizers

The rows with exactly six optimizers are those with $d=5,6,7$, zero offset and residue $1$ or $d-1$. Each has strictly positive proportion in the [frequency formula for plateau types](../../../04-computations/plateau-and-mixed-radical-frequencies.md). Summing these proportions shows that the number of plateau right endpoints with $M\le X$ and $N(M)=6$, divided by $\sqrt X$, tends to $0.140695803363\ldots$.

[Optimizers away from plateau right endpoints](reduction-to-integer-partitions.md) · [Counting exact optimizers for a given target](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md)
