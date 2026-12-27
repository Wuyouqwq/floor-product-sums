# The maximum sum of floored pairwise products on a fixed lattice and the number of maximizers

Fix a positive integer $d$ and require every coordinate of $x$ to be a nonnegative integer multiple of $1/\sqrt d$. We call this a **fixed lattice**. The dimension may be any finite number. If the numerators sum to a prescribed positive integer $q$, then $T(x)=q/\sqrt d$. We determine the maximum of $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$ on this lattice and count the maximizing vectors up to permutation and insertion or deletion of zeros.

For example, with $d=5$ and $q=49$, the maximum is 216 and there are exactly six maximizers. To conclude that $g(216)=49/\sqrt5$ even without the lattice restriction, we must also rule out real vectors satisfying $\Phi\ge216$ with a smaller sum.

## Changing only some coordinates suffices to attain the maximum

In the [example with M = 38](../04-structure/positive-coordinate-values.md), modifying one group of coordinates raises $\Phi$ from 36 to 38, while modifying two groups brings it back down to 36. Even if we can change every coordinate, the maximum on this lattice cannot exceed 38. The following formula allows arbitrarily many exceptional entries.

Fix $`d\in\{5,6,7\}`$ and a positive integer $q>d$. Take coordinates $p_i/\sqrt d$ with positive integers $p_i$ satisfying $\sum p_i=q$. Among these vectors the maximum of $\Phi$ is

```math
G_d(q)=\left\lfloor\frac{q(q-d)}{2d}\right\rfloor+
\begin{cases}1& d=5,\\2& d=6,7.\end{cases}
```

For example, take $q=kd$ and use the vector with $k$ copies of $\sqrt d$ as a reference. For $d=5$ the largest possible increase in $\Phi$ is 1, and for $d=6,7$ it is 2. This bound is independent of $k$ and applies even if every coordinate can change.

**Constructions attaining the bound.** First take $d<q\le2d$. The entries in each row correspond to $q=d+1,\ldots,2d$ from left to right.

| $d$ | Numerators of a maximizing vector for each sum |
|---:|---|
| 5 | $(5,1),(5,2),(5,3),(5,4),(5,3,2)$ |
| 6 | $(4,3),(3,3,2),(4,3,2),(4,3,3),(6,3,2),(4,3,3,2)$ |
| 7 | $(4,4),(3,3,3),(4,4,2),(5,3,3),(4,4,4),(7,3,3),(4,4,4,2)$ |

Appending a numerator $d$ increases $\Phi$ by the previous numerator sum $q$. The right-hand side of the formula also increases by exactly $q$. This covers all $q>d$.

**Proof of the upper bound.** Splitting a numerator $p>d$ into $d,p-d$ preserves the total contribution of pairs with all other entries and adds $p-d$ from the new internal pair. Thus for maximization it suffices to consider $1\le p_i\le d$. Expressing the losses from rounding down in terms of integer remainders gives

```math
H=2d\Phi-q(q-d)
=\sum_i p_i(d-p_i)-2\sum_{i \lt j}(p_ip_j\bmod d).
```

Numerators equal to $d$ do not affect the right-hand side. In what follows, count only the $m$ numerators strictly below $d$.

- **$d=5$.** Suppose $z$ of them equal 1 or 4. Each pair gives a remainder of at least 1, so $H\le m(7-m)-2z$. For integral $m$ the first term is at most 12. If $z\ge1$, this gives $H\le10$. If every numerator is 2 or 3 and $m\ge3$, two must agree, giving remainder 4 and reducing the bound by a further 6. For $m\le2$ we have $H\le10$ directly.
- **$d=6$.** Let $a$ count the 3s, $b$ the 2s and 4s, and $c$ the 1s and 5s. Within these three groups the remainders are at least 3, 2 and 1, respectively. Between the third group and the first two they are at least 3 and 2, respectively. Thus $H\le a(12-3a)+b(10-2b)+c(6-c-6a-4b)$. The first two terms are each at most 12. If $a\ge1$ or $b\ge2$, the last term is nonpositive. Otherwise $a=0$, and for $b=0,1$ the respective bounds are $c(6-c)\le9$ and $8+c(2-c)\le9$. In every case $H\le24$.
- **$d=7$.** Let $a$ count the 3s and 4s, and $b$ the 2s and 5s. Each remainder is at least 1, with lower bounds of 2 and 3 within the two groups, respectively. Hence $H\le m(7-m)+a(7-a)+2b(3-b)\le12+12+4=28$.

Dividing each bound by $2d$ and using the integrality of $\Phi$ gives the desired upper bounds. This argument compares only vectors with the given denominator. For the exclusion of other lattices and general real vectors see the [proof of the unified formula](../proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md).

For $d=2,3$ we can also write down the maximum directly. Let $q=dr+j$ with $0\le j<d$. Taking $r$ numerators equal to $d$ and one equal to $j$ (omitted if $j=0$) attains the maximum $d\binom r2+rj$. We prove this below using the remainder formula.

## Periodicity of the number of maximizers

Restrict to $x_i=p_i/\sqrt d$ with positive integer numerators summing to $q$. Count only vectors maximizing $\Phi$ on this lattice. For $q\ge3d$ the counts in each row below depend only on $q\bmod d$.

| $d$ | Residue 0 | Residue 1 | Residue 2 | Residue 3 | Residue 4 | Residue 5 | Residue 6 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2 | 1 | | | | | |
| 3 | 4 | 2 | 2 | | | | |
| 5 | 1 | 6 | 5 | 5 | 6 | | |
| 6 | 1 | 6 | 3 | 2 | 3 | 6 | |
| 7 | 2 | 6 | 4 | 2 | 2 | 4 | 6 |

Return to our opening example $d=5,q=49$. The maximum is 216 and the sum is $49/\sqrt5$. Start with nine 5s. The remaining 4 has five partitions, namely $4,\ 3+1,\ 2+2,\ 2+1+1,\ 1+1+1+1$. The sixth vector uses just eight 5s together with $4,3,2$. Dividing the numerators in each list by $\sqrt5$ gives vectors satisfying $\Phi=216$. There are exactly six maximizers on this lattice. The [verification over all real vectors](../proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) likewise gives exactly six exact optimizers and excludes feasible vectors of smaller sum.

**Symmetry of the counts.** Remove all numerators equal to $d$ and denote the rest by $t_i$. All are less than $d$. Only these numerators enter the expression for $H$ above.

Replacing each $t_i$ by $d-t_i$ leaves the right-hand side unchanged and takes the residue $r$ to $-r\bmod d$. Provided the sums are large enough to restore the requisite copies of $d$, this gives a bijection between the two sets of maximizers.

**Verifying the table.** For $d=2$, a remainder consisting of $m$ ones gives $H=m(2-m)$. For $d=3$, if $a$ ones and $b$ twos remain, with $m=a+b$, then $H=m(3-m)-2ab$. Maximizing directly by $m$ and the residue of the sum, we find that for $d=2$ the maxima at residues 0 and 1 are $H=0,1$, respectively. For $d=3$ the maxima at residues 0, 1 and 2 are $H=0,2,2$, respectively. The construction above with $r$ copies of $d$ and the remaining numerator $j$ attains all these values. For $d=5,6,7$ set $B=1,2,2$, respectively. In the next formula we reuse $r$ for the residue of $q$ modulo $d$, with $0\le r<d$. Equality requires

```math
H=2dB-\big(r(r-d)\bmod 2d\big).
```

The bounds in the proof give $4\le H\le m(7-m)$ for $d=5$ and $20\le H\le m(7-m)+16$ for $d=7$, so $m\le6$ in both cases. For $d=6$ use the same groups as before, with $a,b,c$ counting the 3s, the 2s and 4s, and the 1s and 5s, respectively. If $a=0,b\le1$, the earlier upper bound is at most 9 and cannot reach 17. Otherwise $17\le H\le a(12-3a)+b(10-2b)-c^2$, so $a\le3,b\le4,c\le2$ and the length is at most 9.

Thus it suffices to list nondecreasing sequences of lengths from 0 through $6,9,6$, respectively, with entries in $1,\ldots,d-1$. There are 210, 2,002 and 924 sequences, respectively. Group them by the residue of the numerator sum and retain those satisfying the equality above. Counting row by row gives the table. All retained sequences satisfy $\lfloor\sum t_i/d\rfloor\le3$, so for $q\ge3d$ they can all be completed to the prescribed sum.

## Extending the results beyond a fixed lattice

The [classification of real optimizers on a plateau](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) gives conditions on the minimum sum under which every optimizer lies on the lattice. [Counts recurring on different plateaus](../02-counts-and-inverse-questions/recurring-counts.md) extends periodicity from right endpoints to other targets.

For [M = 31](targets-31-to-36.md) there is only one solution on the lattice with $d=5$. Doubling the numerators and multiplying $d$ by four preserves the sum, yet the new lattice admits another solution. For [M = 508](when-exact-optimizers-do-not-exist.md) changing the vector can even lower the sum. Thus any use of the counting results must specify the allowed coordinates.

[Project home](../../README.md) · [Counting exact optimizers](../02-counts-and-inverse-questions/counting-exact-optimizers.md) · [Computational tables](../../04-computations/exact-results-through-381.md)
