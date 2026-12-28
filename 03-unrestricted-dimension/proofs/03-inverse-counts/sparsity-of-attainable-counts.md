# Sparsity and precise asymptotics of attainable counts

The [classification of almost all finite repetitions](almost-all-finite-repetitions.md) sharpens the error terms for uniform sampling over targets. The [analysis of gaps](gaps-and-the-curved-cutoff.md) refines the count of distinct values and estimates the longest interval of missing counts.

Let $T(x)$ be the sum of the coordinates of a vector and $\Phi(x)$ the sum of the floored pairwise products. For a given target $M$, let $g(M)$ be the minimum sum over vectors satisfying $\Phi(x)\ge M$. A vector with $T(x)=g(M)$ and $\Phi(x)=M$ is an exact optimizer. Let $N(M)$ count these vectors up to permutation and insertion or deletion of zeros. Write $`\mu(r)=\#\{M\ge1:N(M)=r\}`$. Restrict the **counts** to the range from $1$ to $Y$ and let the **targets** run over all positive integers. How many distinct counts occur? How many occur infinitely often?
```math
D(Y)=\#\{1\le r\le Y:\mu(r)>0\},\qquad
D_\infty(Y)=\#\{1\le r\le Y:\mu(r)=\infty\}.
```
The leading terms for these two quantities are
```math
 \boxed{\displaystyle
 D(Y)\sim 0.0000161436540\ldots\,(\log Y)^6,\quad
 D_\infty(Y)\sim 0.08291945646\ldots\,(\log Y)^3 .}
```
All logarithms are natural. Put $z=\log Y$. Sections 4 and 5 of Part II give the first four terms for $D_\infty$ and the first three terms for $D$, with remainders $O(z^2)$ and $O(z^5\log z)$ respectively. We also obtain
```math
 \#\{1\le r\le Y:\mu(r)\ge2\}=O(z^5\log z).
```
Thus, if we choose uniformly among the attainable positive counts up to the cutoff, **the probability that the count corresponds to just one target tends to 1**.

**Interpreting the two quantities.** The count [97](counts-that-occur-twice.md) occurs at two targets. It contributes 1 to $D(97)$ and 0 to $D_\infty(97)$.

As we raise the cutoff from $Y$ to $Y^2$, the ratio $D(Y^2)/D(Y)$ tends to 64 and $D_\infty(Y^2)/D_\infty(Y)$ tends to 8. Convergence in these asymptotic formulas is very slow. [Exact inverse lookup](../../02-counts-and-inverse-questions/why-54-never-occurs.md) gives $D(5000)=1015$ and $D_\infty(5000)=557$, whereas the leading term alone gives about 51 for the latter. The remainder estimates do not supply explicit constants for numerical substitution.

**Arbitrarily long gaps.** Among the integers from $1$ to $Y$, strike out the $D(Y)$ attainable values. The remaining $Y-D(Y)$ integers form at most $D(Y)+1$ runs. The longest run contains at least $(Y-D(Y))/(D(Y)+1)$ integers, a bound that tends to infinity with $Y$. To locate specific gaps, let $P(h)$ count unordered partitions of $h$ into positive triangular numbers. The [theorem on counts near triangular partition numbers](gaps-after-triangular-partition-counts.md) shows that for almost every $h$ there is a gap immediately below $P(h)$ whose length tends to infinity with $h$. Yet the distance from each $P(h)$ to the next larger attainable value is at most 12.

**Uniform sampling over targets.** The count [12](../../../reader.html#inverse/12) contributes just once when we count distinct values, but occurs 802,503 times among the first trillion targets. Now choose a target $M$ uniformly from $1,\ldots,X$ and determine how often $N(M)$ occurs over all positive integer targets. The table gives the limits as $X\to\infty$.

| Frequency of the count over all targets | Limiting proportion of targets |
|---|---:|
| Exactly once | $0.059441557056\ldots$ |
| More than once but only finitely often | $0$ |
| Infinitely often | $0.940558442944\ldots$ |

The sample includes targets with no exact optimizer. There are [infinitely many such targets](../../01-minimum-sum/when-exact-optimizers-do-not-exist.md), so $N(M)=0$ belongs in the last row. Section 6 of Part I gives infinitely many examples in the middle row. The error in each proportion is $O(X^{-1/6}\log X)$.

**Why the sixth power in one case and the third in the other?** Counts occurring infinitely often come from 24 stable columns, each indexed by a single parameter. The leading contribution to the number of all attainable counts comes from the larger deficits on integer plateaus $g(M)=k$. Here we have two indices, the deficit $h$ and the correction parameter $l=2h-k$. Both can range over intervals of order $(\log Y)^3$. Part I uses the spacing between adjacent terms to show that almost all parameter pairs give distinct counts, then counts the pairs satisfying the minimum-sum condition. Part II refines the cutoff in each column and bounds coincidences both across and within denominators to retain further lower-order terms.

## Part one basic estimates and two sampling schemes

We first control coincidences using pointwise three-term estimates and ratios of adjacent terms. Combining these with the distribution of integer plateau widths gives
```math
\begin{aligned}
D(Y)&=\kappa(\log Y)^6+O((\log Y)^{17/3}),\qquad
\kappa=0.0000161436540290\ldots,\\[0pt]
D_\infty(Y)&=\Theta((\log Y)^3).
\end{aligned}
```
Section 5 also derives the three limiting proportions in the introduction, with an error bound of $O(X^{-1/18})$ at this stage.

### 1. Counts occurring infinitely often must come from one-parameter sequences

Use the notation of the [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md). Take $`d\in\{1,2,3,5,6,7\}`$ and write the minimum sum as $p/\sqrt d$, with numerator $p=dn+j$ and $0\le j<d$. Fixing $(d,j)$ selects a column, whose terms we index by $h=d\binom n2+nj-M$. There are $1+2+3+5+6+7=24$ columns, and each term occurs at infinitely many targets. The sequence $P(h)$ for integer plateaus counts unordered partitions of $h$ into positive triangular numbers $1,3,6,10,\ldots$, with $P(0)=1$. By the [pointwise estimate](../../03-growth-and-records/pointwise-bounds.md), every such sequence satisfies the following as $h$ tends to infinity,
```math
\log N=C(2dh)^{1/3}+O(h^{2/9}),\quad
A=\tfrac{\sqrt\pi}2\zeta(3/2),\quad C=3(A/2)^{2/3}.
```
Here $d=1$ corresponds to $P$. Each sequence contributes at most $O((\log Y)^3)$ indices. Conversely, $P(h)$ is eventually strictly increasing, so this column alone supplies a lower bound of the same order. The inverse counting theorem guarantees that all nonzero counts occurring infinitely often appear in these columns. This proves the order of magnitude of $D_\infty$.

On plateaus with denominator √2 there are sometimes two additional exact optimizers off the lattice. In this case $p=2h+8$, so each $h$ corresponds to at most one target. Thus for counts at most $Y$ these exceptions contribute only $O((\log Y)^3)$ targets.

### 2. Two independent parameters for large deficits on integer plateaus

Let $k\ge12$ be the minimum sum and put $h=\binom k2-M$ and $l=2h-k$. We always have $0\le h\le k-2$. Write $J(l)$ for the count on the [half-integer branch](../../03-growth-and-records/adjacent-ratios-and-records.md). Let $B(l)$ count unordered partitions with parts $j(j-2)$ for $j\ge3$ and total deficit strictly less than $l$. Include the empty partition and take the count to be zero for $l\le0$. The [count correction formula under the sum constraint](../02-counts-on-a-plateau/injections-and-step-sizes.md) gives
```math
 N(M)=P(h)+Q(l),\qquad Q(l)=J(l)-B(l).
 \tag{1}
```
When $l<-1$ we have $Q(l)=0$, recovering $P(h)$ from the previous section. When $l\ge-1$ the pair $(h,l)$ uniquely determines $k=2h-l$ and $M=\binom k2-h$. We now have two variable integer parameters, so the number of candidates can be of the order of the square of the size of a single column. To estimate the number of distinct counts we must bound how often different pairs give the same sum and check that the reconstructed $k$ really is the minimum sum.

A generating function bound for partitions into squares gives $B(l)\le\exp(Cl^{1/3})$ since $j(j-2)\ge(j-2)^2$. Specifically, for $s>0$ taking logarithms gives the upper bound
```math
 sl+\sum_{b\ge1}\frac1b\sum_{i\ge1}e^{-sbi^2}
 \le sl+A/\sqrt s .
```
Take $s=(A/(2l))^{2/3}$. The leading term in the logarithm of $J(l)$ is $C(4l)^{1/3}$, so the relative effect of subtracting $B(l)$ decays exponentially in $l^{1/3}$.

#### Two local estimates

Let $Z_d(y)$ be the unrestricted count on a fixed lattice with parameter $y$. We use it in three ways.

- For $Z_1(h)=P(h)$ take $W=2h$.
- For $Z_4(l)=Q(l)$ take $W=4l$, letting $l$ run over consecutive integers.
- For other $d$ take the lattice count in a fixed residue column and put $W=2dh-j(d-j)$.

The corresponding step sizes $b$ in $W$ are $2,4,2d$ respectively. With $t=(A/(2W))^{1/9}$, the [pointwise three-term estimate](../../03-growth-and-records/pointwise-bounds.md), the [ratio of adjacent terms](../../03-growth-and-records/adjacent-ratios-and-records.md) and the [combination of the even and odd columns](../04-asymptotics-and-sampling/monotonicity-by-parity.md) give
```math
\begin{aligned}
 \log Z_d &= CW^{1/3}-L_d(2W/A)^{2/9}+O(W^{1/9}),\\[0pt]
 \Delta\log Z_d &= b t^6\left(1-\frac{4L_d}{9A}t+O(t^{3/2})\right).
\end{aligned}\tag{2}
```
Here $\Delta$ is the value after increasing the parameter by 1 minus its original value. We have $L_1=0$ and all other $L_d>0$. When $d=4$ the exponentially small error in the preceding paragraph ensures that both formulas remain valid for $Q$. In particular, $P,Q$ are both eventually positive and strictly increasing.

### 3. How often are terms of different sequences nearly equal?

We compare $P(h)$ with any column $Z_d(y)$ where $d\ne1$. For $H\le h<2H$ consider
```math
 |\log P(h)-\log Z_d(y)|\le H^{-3}.
 \tag{3}
```
**There are at most $O(H^{8/9})$ such pairs $(h,y)$.** We prove this by a spacing argument, taking logarithms of $Q$ only for sufficiently large parameters.

Let $U=2h$, let $V$ be the value of $W$ for $Z_d(y)$, and put $t=(A/(2U))^{1/9}$. The first line of (2) gives $V\sim U$. Dividing both sides by $CU^{1/3}=(3A/2)t^{-3}$ and expanding once gives
```math
 V/U=1+\frac{2L_d}{A}t+O(t^2).
```
The logarithmic spacings of adjacent terms in $P,Z_d$ are both $\asymp H^{-2/3}$. Thus each $h$ can be paired with at most one $y$, and as $h$ increases the paired $y$ also increases.

If there is another pair $(h+i,y+j)$ with $0<i\le H^{1/9}$, the adjacent spacings give $j\asymp i$. Over these two short intervals the respective relative changes in $W$ are only $O(H^{-8/9})$. Sum the second line of (2) over the corresponding intervals and use (3) at both endpoints to obtain
```math
 \frac{i}{j}=\frac b2
 \left(1-\frac{16L_d}{9A}t+O(t^{3/2})\right). \tag{4}
```
Here the change in $V^{-2/3}$ contributes $4L_d/(3A)$, and the local ratio itself contributes another $4L_d/(9A)$. The allowed error $2H^{-3}$ at the endpoints is only $O(H^{-7/3})$ even relative to a single step.

The key is that $b/2$ is an integer. The right side of (4) is strictly smaller by $O(H^{-1/9})$. Thus the positive integer $(b/2)j-i$ is at least 1, forcing $j\gg H^{1/9}$ and hence $i\gg H^{1/9}$. The same conclusion holds if $i>H^{1/9}$ to begin with. This proves the upper bound on the number of pairs.

### 4. Exceptional pairs of parameters giving equal counts

Consider (1) first in the range $0\le h\le T,\ -1\le l<h$, keeping only pairs that actually occur. We discard at most $O(T^{17/9})$ pairs in the following steps.

1. Discard pairs with either $h$ or $l$ below a fixed constant, at most $O(T)$ pairs, so that $P,Q$ are both positive and strictly increasing.
2. Discard pairs with $|\log P(h)-\log Q(l)|\le 6\log T$. Adjacent logarithmic spacings are at least a constant times $T^{-2/3}$, so each $h$ loses at most $O(T^{2/3}\log T)$ pairs.
3. For $d=4$ sum the bound of Section 3 over dyadic intervals. Discard all $h$ or $l$ involved in any pairing in (3), along with every parameter pair containing such an index. This removes $O(T^{8/9}\cdot T)$ pairs in total.

Each remaining sum has a dominant term. The smaller term is at most $T^{-6}$ times the larger. If two sums agree and their dominant terms come from the same column, the logarithmic spacing forces the dominant indices to agree. Subtracting shows that the other indices agree as well. If the dominant terms come from different columns, their logarithms differ by at most $2T^{-6}$, so step 3 has already removed them. Hence the retained sums are pairwise distinct.

Each discarded pair can coincide with at most one retained sum, so at most as many further removals suffice. For the problem $N(M)\le Y$ take $T$ to be a sufficiently large constant times $(\log Y)^3$. This includes all parameter pairs in the large-deficit range. Compare also with the stable columns in Section 1, special plateaus and off-lattice exceptions. They give only $O(T)$ **distinct values**, and even a value occurring infinitely often can remove at most one retained sum. This argument compares **all positive integer targets**, with no a priori bound on a second target.

### 5. Counting parameter pairs on integer plateaus

Write
```math
 c=\sqrt2-\tfrac12,\qquad
 R(x)=\prod_{d=2,3,5,6,7}[1+d/2-\sqrt d(x+1/2)]_0^1,
```
where brackets denote truncation to $[0,1]$. Let $D_k$ be the largest deficit $h$ on the integer plateau $g(M)=k$. The [distribution of integer plateau widths](../../../01-bounds/frequencies-and-counting-errors.md) gives, uniformly in $x$,
```math
 \#\{2\le k\le K:D_k/k>x\}=KR(x)+O_\epsilon(K^\epsilon).
 \tag{5}
```
Also, $D_k/k\le c+O(1/k)$ follows directly from the [error bound of 3](../../../01-bounds/error-distribution.md).

**Counting distinct values.** Write $U=(\log Y/C)^3$. By (1) and (2) we may replace the condition $N(M)\le Y$ by
```math
 2h\le U,\qquad 4(2h-k)\le U.
```
This affects only $O(U^{17/9})$ pairs at the boundary. Indeed, if the distances of both linear forms from $U$ exceed a sufficiently large constant times $U^{8/9}$, neither the second term in (2) nor the change of at most $\log 2$ in the logarithm from adding two positive numbers can change the decision. Exceptions with a bounded parameter account for another $O(U)$ pairs.

Put $x=h/k$. Consider $l\ge0$, treating $l=-1$ separately at a cost of $O(U)$. For each $k$ the number of lattice points equals the following expression up to $O(1)$,
```math
 k\int_{1/2}^c [x \lt D_k/k]\,[k\le U\,b(x)]\,dx,\qquad
 b(x)=\min\left(\frac1{2x},\frac1{4(2x-1)}\right).
```
Interpret the second fraction as infinity at $1/2$. The intersection of these conditions is an interval, so the rounding error is uniformly bounded. Summing first over $k$ and applying partial summation with (5) for each $x$ gives
```math
 \#\text{parameter pairs}
 =\frac{U^2}2\int_{1/2}^cR(x)b(x)^2\,dx+O(U^{17/9}).
```
Together with the estimate on repeated values in Section 4 this gives the formula for $D(Y)$ at the beginning of Part I, where
```math
 \kappa=\frac1{2C^6}\int_{1/2}^c R(x)b(x)^2\,dx .
```
Apart from at most $O((\log Y)^{17/3})$ exceptions, each attainable count corresponds to only one target.

**Sampling over targets.** For $M\le X$ an integer minimum sum is at most $\sqrt{2X}+O(1)$. Replace the restriction involving $b$ by this fixed upper limit. Rounding at the final plateau affects $O(\sqrt X)$ targets. By (5) the range $l\ge-1$ contains
```math
 X\int_{1/2}^c R(x)\,dx+O_\epsilon(X^{1/2+\epsilon})
```
targets. The logarithms of their counts are at most $O(X^{1/6})$. Thus taking $T$ in Section 4 to be a sufficiently large constant times $\sqrt X$ brings every other target with the same count into the comparison. Except for $O(X^{17/18})$ targets, each of the counts in this range occurs only once.

Among the remaining targets, counts for smaller deficits on integer plateaus and those for fixed deficits on each lattice all occur infinitely often. Special positive offsets yield only zero or small counts that occur infinitely often. The correction for optimizers off the lattice with denominator √2 occurs at most $O(\sqrt X)$ times up to $X$, so it also has no effect on the limiting proportions.

Write $`p_*=\int_{1/2}^c R(x)\,dx`$. The proportions in the three rows of the introduction are respectively $`p_*,0,1-p_*`$, each with error $O(X^{-1/18})$. To recompute $`p_*`$ and $\kappa$, split the integrals at $1/2,(\sqrt5-1)/2,2/3,(\sqrt6-1)/2,(\sqrt7-1)/2,c$.

### 6. Infinitely many examples despite a limiting proportion of zero

The key is that (1) has two distinct indices with $Q(0)=Q(2)=5$. Fix the deficit $h$. Suppose the integers $2h$ and $2h-2$ are both at least 12 and are the minimum sums for the targets $\binom{2h}2-h$ and $\binom{2h-2}2-h$ respectively. Then these targets give the same count $P(h)+5$. This guarantees only that the count occurs at least twice.

The [theorem on counts occurring exactly twice](counts-that-occur-twice.md) rules out other sources as well. The set of $h$ for which $P(h)+5$ occurs exactly twice over all targets has natural density
```math
(\sqrt2-1)(4-2\sqrt3)=0.221976379\ldots
```
Thus there are infinitely many such $h$. Since $P$ is eventually strictly increasing, these also give infinitely many different counts.

## Part two exact cutoffs and asymptotics for distinct counts

In Part I both the treatment of coincidences and the estimation of cutoffs could cost $O((\log Y)^{17/3})$ parameter pairs. This is precisely the order of the second term for $D(Y)$. Section 1 of this part expands the cutoffs to lower orders. Sections 2 and 3 bound coincidences across denominators and between mirror columns respectively. Section 4 counts the union of the 24 stable columns. Section 5 substitutes the new cutoffs and bounds on coincidences into the integral of Part I, Section 5.

Write $T=(\log Y/C)^3$ for $U$ of Part I, Section 5. Accordingly, take the temporary upper limit used to account for repeats in Part I, Section 4 to be $C_0T$, with $C_0$ a sufficiently large constant.

### 1. Upper limits on the column indices

Retain $A,C$ from Part I, Section 1. Use the definitions of $L_d,D_d$ from the [pointwise estimate](../../03-growth-and-records/pointwise-bounds.md). Here $D_d$ denotes an expansion coefficient, distinct from the plateau width $D_k$ in Part I, Section 5 and the count of distinct values $D(Y)$. Also set
```math
 a_d=\frac{3L_d}{C}(2/A)^{2/9},\qquad
 b_d=\frac59a_d^2-\frac{3D_d}{C}(2/A)^{1/9},\qquad
 m_d=\frac{29/2-d}{3C}.
```

Use $W$ as a common variable. Denote the column under study by $Z$ and convert as follows.

| $d$ | Column $Z$ | Corresponding $W$ |
|---:|---|---|
| 1 | Number $P(h)$ of partitions into positive triangular numbers | $2h$ |
| 2, 3, 5, 6, 7 | Lattice count for fixed numerator residue $j$ | $2dh-j(d-j)$ |
| 4 | Correction $Q(l)$ on an integer plateau | $4l$ |

Only the first two rows make up the 24 stable columns. The third row is the correction $Q(l)=J(l)-B(l)$ from Part I, Section 2. It occurs in Section 5 of this part in the form $P(h)+Q(l)$. For sufficiently large $W$, the [asymptotic equivalent with explicit constant](../04-asymptotics-and-sampling/relative-error-bounds.md) and the [estimate for the correction](counts-that-occur-twice.md) give
```math
 \log Z=CW^{1/3}-L_d(2W/A)^{2/9}+D_d(2W/A)^{1/9}
       -\frac{29/2-d}{9}\log W+O(1).
```

Thus in each column the cutoff for $Z\le Y$ in terms of $W$ is
```math
 V_d=T+a_d T^{8/9}+b_d T^{7/9}+m_d T^{2/3}\log T+O(T^{2/3}). \tag{6}
```
Substitution of the right side cancels the coefficients of $T^{2/9},T^{1/9},\log T$ in turn. The remaining error is $O(1)$, and the derivative of the explicit part with respect to $W$ is $\asymp T^{-2/3}$. A margin of a constant times $T^{2/3}$ on either side of the boundary therefore suffices. Each column eventually increases strictly, so finitely many initial fluctuations have no effect on (6).

### 2. Coincidences between counts with different denominators

For each pair of distinct $`d,e\in\{1,\ldots,7\}`$, fix one column for each. In the range $H\le W<2H$ the inequality
```math
 |\log Z_d(W)-\log Z_e(W')|\le H^{-30}
```
holds for at most $O(H^{17/54})$ integer pairs. If exact equality is required, the bound can be replaced by $O_\epsilon(H^{1/9+\epsilon})$.

We need $L_d\ne L_e$ here. For primes the constants are given by an explicit formula. For 4 and 6 we can also use the [contraction iteration in the definition](../../03-growth-and-records/pointwise-bounds.md) directly. To distinguish them with controlled error, put $c_d=\pi^2/(4d^2)$, start all coordinates at 1 and apply the iteration
```math
 y_r\longmapsto\sqrt{c_d\big/\big(d\!\!\sum_{s:\,d\nmid rs}y_s\big)}
```
simultaneously to all coordinates. The largest change in the logarithms at the first step is less than 5, so after 30 steps the error in each logarithm is at most $10\cdot2^{-30}$. Substituting into $L_d=\tfrac32 c_d\sum 1/y_r$ gives values in the following sets, in order,
```math
 0,\quad (1.36,1.38),\quad(2.29,2.31),\quad
 (2.82,2.84),\quad(3.47,3.49),\quad(3.65,3.67),\quad(4.26,4.27).
```
These broad intervals can also be obtained by taking $3.14159<\pi<3.14160$ and enclosing each square root at every step by rounding outward to ten decimal places. Each exact square root lies in $(0.01,10)$, so the logarithmic rounding error is at most $10^{-8}$ and the accumulated error at most $2\cdot10^{-8}$.

Use the [smooth expansion to arbitrary order](../04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order) and set $x=W/H$ and $W'=W+H^{8/9}y$. Subtract $\log Z_d(W)$ from $\log Z_e(W')$ and divide by $H^{2/9}$. For bounded $y$ the explicit part converges uniformly, together with its derivatives of every fixed order, to
```math
 \frac C{3x^{2/3}}y-(L_e-L_d)(2x/A)^{2/9}.
```
Comparing the leading and second terms shows that every pair satisfies $W'\sim W,\ y=O(1)$. Setting the explicit difference to zero gives a graph $y=f_H(x)$ converging to a nonzero constant times $x^{8/9}$. For points of near equality the vertical error from the graph is $O(H^{-30-2/9})$. Apply Section 3 of the [integer determinant argument](counts-that-occur-twice.md) with the 21 monomials satisfying $i+j\le5$. Their exponents are distinct and the error meets the required bound $o(H^{-20})$. This gives $O(H^{17/54})$. For exact equality the error can be made arbitrarily small in powers of the parameter, so we may instead use $0\le i<b,\ 0\le j\le8$ as in that proof. We relax both indices to integer values of $W$, dropping the residue restrictions.

### 3. Mirror columns with the same denominator contribute a smaller error

For stable columns with a common denominator, first order all terms by $W$. There are finitely many step sizes between consecutive distinct values of $W$. By (2) of the [interpolation across residues](../04-asymptotics-and-sampling/monotonicity-by-parity.md), the ratio for a fixed positive step $s$ is $1+s(A/(2W))^{2/3}+o(W^{-2/3})$, so the terms are strictly separated at large indices. Only the distinct columns $j,d-j$ can share a value of $W$, as we see by comparing $-j(d-j)\bmod 2d$ directly. Such a coincidence corresponds precisely to $s=0$, where interpolation gives a small relative error between the two columns but does not decide equality.

The [mirror column theorem](comparing-mirror-sequences.md) already gives only finitely many equalities for $d=3,6$ and a set of equalities of density zero for $d=5,7$. This suffices for the leading term of $D_\infty$. To retain the next three terms we now reduce the bound on the number of equalities in the latter two cases to $O(H^{2/3})$.

The key is to improve the $o(1)$ in braces in (13) of the mirror column theorem to $O(h^{-1/3})$. Let $s\asymp h^{-2/3}$ denote the negative logarithm of the integration radius. Since the principal phases for both denominators avoid 1, formula (6) there already has a uniform $O(\sqrt s)$ remainder. Divide the variables in the auxiliary Gaussian integral by $\sqrt s$ and denote them collectively by $u$. The shift $\xi$ has size $`O(\sqrt s(1+\|u\|))`$. Retaining the linear terms of $J_r$ and the constant terms of $H_r$ gives an error $`O(\sqrt s(1+\|u\|)^2)`$ in the exponent. We may first restrict to $`\|u\|\le\log(1/s)`$ and discard the outside region using the same dominating Gaussian bound. After integration the remainder is $O(\sqrt s)$. The remainder in the logarithmic derivative of the zero-residue factor is also $O(\sqrt s)$. Integration along a ray gives a multiplicative error of the same order, with constants uniform in a bounded angular sector.

Near the complex saddle $`w_*`$ write $`w=w_*-\mathrm i s^{5/4}v`$. In $hw+P_d/\sqrt w$ the cubic term is $s^{1/4}$ times an odd cubic, and the remainder of order four and higher is $O(s^{1/2}|v|^4)$ for $|v|\le\log(1/s)$. The amplitude $`w/w_*`$ likewise introduces only $s^{1/4}$ times an odd linear term. Each integrates to zero against the centered Gaussian. The remaining absolute error is bounded by a constant times $s^{1/2}$ times the Gaussian integral of the absolute value of a polynomial. Outside the truncation window use quadratic decay and the exponential gap on the other arcs. Thus the error inside the parentheses of the main term is $O(s^{1/2})=O(h^{-1/3})$, with no need to divide by a cosine that may be close to zero.

Fix $h\bmod 3$. For $H\le h<2H$, equality of the two columns implies that $\beta_d h^{1/3}$ plus a constant lies within $O(H^{-1/3})$ of $\pi/2$ modulo $\pi$. The phase traverses only $O(H^{1/3})$ periods in this range and its derivative has magnitude $\asymp H^{-2/3}$, so each period contains at most $O(H^{1/3})$ eligible indices. Multiplication gives the required bound.

### 4. A four-term estimate for the number of counts occurring infinitely often

Let $`S=\{1,2,3,5,6,7\}`$. For each $d\in S$ there are $d$ columns, each with step $2d$ in $W$. Together they contribute $d\cdot V_d/(2d)=V_d/2$ terms, up to the remainder in (6). By the [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md) their union consists precisely of the nonzero counts occurring infinitely often. Sections 2 and 3 of this part show that coincidences across denominators and between mirror columns with the same denominator account for at most $O(T^{2/3})$ terms in total. Each of the six denominators contributes a leading term $T/2$, so
```math
\boxed{
\begin{aligned}
 D_\infty(Y)
 &=3T+\tfrac12\sum_{d\in S}a_d\,T^{8/9}
   +\tfrac12\sum_{d\in S}b_d\,T^{7/9}\\[0pt]
 &\quad+\tfrac12\sum_{d\in S}m_d\,T^{2/3}\log T+O(T^{2/3}).
\end{aligned}}
```
Writing $z=\log Y$, the four coefficients in order are
```math
 0.08291945646\ldots\,z^3+
 0.2725499991\ldots\,z^{8/3}+
 0.3026902554\ldots\,z^{7/3}+
 0.8706542928\ldots\,z^2\log z .
```
In numerical use, interpret the ellipses as referring to the coefficients in the exact formula above. The approximations are only for checking the computation.

### 5. A three-term estimate for the number of all attainable counts

**Bounding coincidences.** Return to $P(h)+Q(l)$ in (1) of Part I, Section 2, where $l=2h-k$. For $h,l\le C_0T$ apply the procedure of Part I, Section 4 to remove repeats. In step 2 widen the balanced range to a logarithmic difference of at most $40\log T$. For each $h$ this loses at most $O(T^{2/3}\log T)$ values of $l$, or $O(T^{5/3}\log T)$ pairs in total.

If two distinct parameter pairs give equal sums with dominant terms from different columns, the logarithms of the dominant terms differ by at most $2T^{-40}$. Applying the near-equality bound of Section 2 of this part on dyadic intervals shows that at most $O(T^{17/54})$ indices are involved, removing $O(T^{1+17/54})$ sums with them. Within a single column the logarithmic spacings still decide equality. As in Part I, Section 4, also exclude equalities with discarded sums, stable columns and exceptional values. The total loss remains $O(T^{5/3}\log T)$. The parameter pairs removed in accounting for coincidences, together with the $O(T)$ values supplied only by stable columns or exceptions, cover all nonzero counts up to $Y$ that occur at least twice. Since $T=(\log Y/C)^3$, writing $z=\log Y$ gives the bound $O(z^5\log z)$ in the introduction.

**Counting admissible parameter pairs.** Retain $c=\sqrt2-1/2$ from Part I, Section 5 and let $R(x)$ again denote the [tail probability for the integer plateau width](../../../01-bounds/frequencies-and-counting-errors.md). Define
```math
 \mathcal J(v)=\int_{1/2}^{c}R(x)\min\left(\frac1{2x},\frac v{4(2x-1)}\right)^2dx .
```
A necessary condition for $P(h)+Q(l)\le Y$ is that both terms be at most $Y$. It suffices that both be at most $Y/2$. Replacing $Y$ by $Y/2$ changes each cutoff by only $O(T^{2/3})$, affecting the number of parameter pairs by at most $O(T^{5/3})$. Thus, using the two cutoffs in (6) and integrating over the intervals for individual $k$ as in Part I, Section 5, we get
```math
 D(Y)=\tfrac12 V_1^2 \mathcal J(V_4/V_1)+O(T^{5/3}\log T).
```
Since $a_1=b_1=0$, we have $V_1=T+O(T^{2/3}\log T)$, so replacing it by $T$ has an effect within the remainder. Let
```math
 I=\int_{2/3}^c\frac{R(x)}{16(2x-1)^2}\,dx,\qquad R_*=R(2/3).
```
The two upper bounds switch at $x=2/(4-v)$. Near $v=1$ the switch stays away from the breakpoints of $R$, so $\mathcal J$ is smooth. Splitting at the switch and differentiating gives $`\mathcal J'(1)=2I,\ \mathcal J''(1)=2I-R_*/4`$. Hence
```math
\boxed{
\begin{aligned}
 D(Y)&=\tfrac12 \mathcal J(1)T^2+a_4 I T^{17/9}\\[0pt]
 &\quad+\left((b_4+a_4^2/2) I-a_4^2 R_*/16\right)T^{16/9}
 +O(T^{5/3}\log T).
\end{aligned}}
```
Here $\mathcal J(1)/(2C^6)$ is precisely $\kappa$ of Part I, Section 5. In terms of $z=\log Y$ the first three terms are approximately
```math
 0.00001614365403\,z^6+0.00001039986173\,z^{17/3}
 -0.00006978333605\,z^{16/3}.
```

**Sampling over targets.** By Part I, Section 5, when $M\le X$ and $N(M)>0$ the logarithm of the count is at most $O(X^{1/6})$. To check whether such a count occurs again among all targets, it suffices to truncate both indices for the large-deficit portion of integer plateaus at a constant times $\sqrt X$. Applying the loss estimate $O(T^{5/3}\log T)$ of this section over that range affects at most $O(X^{5/6}\log X)$ targets. Dividing by $X$ improves the error in each proportion from $O(X^{-1/18})$ to $O(X^{-1/6}\log X)$. Only the rate of convergence changes. All three limiting proportions remain the same.
