# Why the original 53 candidates become exactly 19 families

For a positive integer $M$, minimize $`\sum_i x_i`$ over finite lists of
nonnegative reals satisfying $`\sum_{i\lt j}\lfloor x_i x_j+c\rfloor\ge M`$.
Ignore zeros and order. A family has a fixed multiset $Y$ and either one
or two fixed positive values whose multiplicities vary independently
over the nonnegative integers. Write $R_j(c)$ for the fewest families
with $j$ variable multiplicities that together supply **at least one**
minimizer for **each** $M$. All fixed data may depend on $c$ alone.

**Theorem.** At zero shift,
```math
\boxed{R_1(0)=53,\qquad R_2(0)=19.}
```
For comparison the [one-multiplicity theorem](plusone/family-count.md)
gives $R_1(c)\sim 8.26767654\ldots/\sqrt c$ as $c\downarrow0$,
and the [two-multiplicity theorem](closure.md) gives $R_2(c)=36$
for every sufficiently small positive $c$. Neither count is continuous
at zero. A one-multiplicity family costs just one quadratic inequality
in the [original formula](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md).
A two-multiplicity family can contain many of those candidates.

For example let $a=\sqrt{2-c}$ and $b=(1-c)/a$. Nine $a$'s and one $b$
score 81. Eight $a$'s and three $b$'s score 80. At $c=0$ both minimize
the sum for [target 79](../../04-computations/exact-results-through-381.md).
Changing one $a$ into two $b$'s saves exactly $c/\sqrt{2-c}$, so
[for $0\lt c\lt 1/5$](queries.md#all-minimizers-at-a-switch) only
the second list wins. Both choices still fit one two-multiplicity family.

## 1. A cover with 19 families

We start from the two tables of the original formula. Adding candidates
is harmless because any feasible list has sum at least the true minimum.
We can also replace a tied representative by another one.

### Nine families with integer numerators

In a row indexed by $d$, divide every digit by $\sqrt d$. A word such
as $334$ denotes three numerators $3,3,4$. The numerator $d$ and the
second free digit may each occur any number of times. Each fixed word
defines one family. A dash denotes the empty word.

| $d$ | Second free digit | Fixed word |
|---:|---:|:---|
| 1 | unused | – |
| 2 | 1 | – |
| 3 | 1 | – |
| 5 | 1 | – or $23$ |
| 6 | 2 | $334$ |
| 6 | 4 | $2333$ |
| 7 | 4 | $2$ or $22$ |

For $d=1$ take zero copies of any second value. For $d=2,3,5$ a lone
remaining digit $r$ can be split into $r$ ones. The sum is unchanged,
each main entry still scores $r$ against the tail and the new internal
pairs score zero. The word $23$ for $d=5$ is retained separately.

For $d=6,7$, let $p$ be the total numerator and $r=p\bmod d$. Use the
word in column $r$ and append copies of $d$ until the sum is $p$.

| $d$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---:|---|---|---|---|---|---|---|
| 6 | $2334$ | $233344$ | $22334$ | $23334$ | $334$ | $2333$ | |
| 7 | $2444$ | $224$ | $22444$ | $244$ | $24444$ | $2244$ | $24$ |

For $p=dn+r$ the score is $d\binom n2+nr+1+\mathbf1_{r=0}$,
the same as in the original table. Check each word once, then use
the fact that appending $d$ adds the previous total numerator to the
score. For instance $233344$ has numerator 19 and score 22. The
old word $34$ with two copies of 6 has the same numerator and score.

The following are all old candidates for which the new word would be
too long. The last column gives a strictly cheaper list reaching the
old score, using actual coordinates.

| $d$ | $p$ | Old score | Cheaper list |
|---:|---:|---:|:---|
| 6 | 5 | 1 | $(1,1)$ |
| 6 | 7 | 2 | $(\sqrt2,\sqrt2)$ |
| 6 | 8 | 3 | $(1,1,1)$ |
| 6 | 9 | 4 | $(2,2,1)/\sqrt2$ |
| 6 | 13 | 9 | five ones |
| 7 | 9 | 3 | three ones |
| 7 | 11 | 5 | four ones |

### Six families with rational offsets, three mixed families and one exception

The last four rows of the original common-denominator table have the
following free numerators and fixed numerators, all divided by $\sqrt D$.
Letting the old repetition count $h$ vary turns 19 choices into six.

| $D$ | Free numerators | Fixed numerator |
|---:|:---|:---|
| 12 | $6,4$ | $3$ |
| 36 | $12,9$ | $4$ or $8$ |
| 80 | $20,16$ | $5$ or $10$ |
| 150 | $30,25$ | $12$ |

Eight mixed choices fit the two families with free values $\sqrt2,\sqrt5$
and fixed multiset either empty or $`\{2/\sqrt5\}`$. Keep the remaining
mixed family with free value $\sqrt3$ and fixed list $(2,3,3,6)/\sqrt6$.
Finally keep $`(15^{[7]},21^{[4]},35)/\sqrt{105}`$ for target 213.
An unused free value can always be assigned multiplicity zero.
This proves $R_2(0)\le 9+6+3+1=19$. Keeping the original 52 families
and the exceptional list similarly gives $R_1(0)\le53$.

## 2. Why all 52 original types matter

A plateau is a maximal interval of targets with the same minimum sum.
At its right endpoint every minimizing list hits the target exactly.
Consequently any cover must supply one of the optimizers in the
[right-endpoint classification](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md).
We use the classification and the original formula as proved inputs,
including their computer-assisted parts.

Every one of the 52 original types occurs at arbitrarily large right
endpoints. Indeed, for the consolidated index $d$ and offset $x$ in the
original formula the [frequency formula](../../04-computations/plateau-and-mixed-radical-frequencies.md)
has strictly positive factors. The largest offsets in order
$d=1,2,3,5,6,7$ are
```math
5/6,\quad 6(\sqrt{10}-3),\quad 7\sqrt2-9,\quad
4(\sqrt{10}-3),\quad 2/5,\quad 0 .
```
In all six cases $\sqrt d/2+x/\sqrt d\lt\sqrt2\le\sqrt e/2+1/\sqrt e$
for every competing index $e$. For $d=1$ the two positive offsets
each require both parities of the integer part. The same
equidistribution proof applies to each parity since doubling the
frequencies preserves rational independence with 1.

For each type, every optimizer consists of an unbounded number of
copies of its main value $a$ and one of finitely many bounded tails.
Here $a=2$ for the positive offsets consolidated under $d=1$ and
$a=\sqrt d$ otherwise. In a finite cover some family must serve
infinitely many endpoints of that type. One free value must be $a$.

With one variable multiplicity such a family has a single sum modulo
$a$. For each fixed main value the original types have distinct sums
modulo $a$ by the residue and offset table, including the two parities
when $a=2$. Thus we need $5+6+7+16+11+7=52$ families before target 213.

## 3. Why two variable multiplicities still require 18 recurring families

Choose the 19 types below. We list **all** possible tails after removing
the main value, so a tie cannot invalidate the lower bound. In the
first table use digits divided by $\sqrt d$ as in Section 1. The lists
follow from the [fixed-lattice equality test](../../03-unrestricted-dimension/01-minimum-sum/fixed-lattices.md)
and the right-endpoint classification.

| $d$ | $r$ | Possible tails |
|---:|---:|:---|
| 1 | 0 | empty |
| 2 | 1 | $1$ |
| 3 | 1 | $1,22$ |
| 5 | 0 | $23$ |
| 5 | 1 | $1,123,24,33,344,4444$ |
| 5 | 4 | $1111,112,13,22,234,4$ |
| 6 | 0 | $2334$ |
| 6 | 1 | $223,22333,233344,2344,3334,34$ |
| 7 | 2 | $22444,333,3355,4444$ |
| 7 | 3 | $244,33335$ |

In the next table each tail is divided by the divisor in its own row.
Brackets denote multiplicities. Each row is one type.

| Main value | Divisor | Possible tails before division |
|:---|:---|:---|
| $2$ | $2$ | $`(4/3,3^{[2]})`$ |
| $2$ | $2$ | $`(8/3,3^{[3]})`$ or $`(4/3,4/3,3^{[3]})`$ |
| $\sqrt3$ | $\sqrt3$ | $`(3/2,2^{[3]})`$ |
| $\sqrt5$ | $\sqrt5$ | $`(5/4,4^{[3]})`$ |
| $\sqrt5$ | $\sqrt5$ | $`(5/2,4^{[h]})`$ or $`(5/4,5/4,4^{[h]})`$ for $h=2,7$ |
| $\sqrt6$ | $\sqrt6$ | $`(12/5,5^{[3]})`$ or $`(6/5,6/5,5^{[3]})`$ |
| $\sqrt2$ | $\sqrt5$ | $`(5^{[3]},2)`$ |
| $\sqrt2$ | $\sqrt5$ | $`(5^{[5]})`$ |
| $\sqrt3$ | $\sqrt6$ | $(2,3,3,6)$ |

Two types with the **same main value** can share a family infinitely
often only if some pair of their tails differ in the multiplicity of
at most one value. With **different main values** both free values are
forced. Erasing both from the two tails must leave identical multisets.
These tests allow arbitrary choices of the fixed multiset.

* For equal main values, comparing the digit words leaves only the
  three rows for $d=5$ in the first table as possible partners.
  For example, to match a rational offset to an integer row one must
  erase its fractional numerator. The remainders $222$ for $d=3$,
  $`4^{[3]},4^{[2]},4^{[7]}`$ for $d=5$ and $555$ for $d=6$ are absent.
  The two rows for main value 2 differ in the number of 3s and in
  the other entries. The same argument separates the two rational
  offsets for $\sqrt5$. The mixed rows for $\sqrt2$ differ at two values.
* For different main values the single-square-class tails lie in
  disjoint classes, except for main values 1 and 2. Only the row for 1
  has an empty tail, and the two rows for 2 still have entries after
  erasing 1 and 2. The mixed rows for $\sqrt2$ can match a $\sqrt5$
  row only if the latter has empty tail or the lone digit 2, neither
  of which occurs. The mixed row for $\sqrt3$ leaves $233$ against
  $\sqrt6$, also absent. No other main value removes any of the
  foreign square class from these mixed tails.
* In the three remaining rows for $d=5$, matching $23$ to residue 1
  forces the second free digit to be 1, while matching it to residue 4
  forces that digit to be 4. Thus no family can serve all three.

The 16 other types each require their own family, and the last three
require at least two. This proves the lower bound 18 for recurring types.

## 4. The last family

The [unique optimizer at 213](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md)
uses three distinct values in the square class of 105. No optimizer
at any of the sufficiently large right endpoints above contains such
a value. A family containing this list must fix at least one of the
three values, even with two free multiplicities. It cannot serve any
of the recurring types infinitely often. This raises the lower bounds
to 53 and 19 respectively, completing both proofs.
