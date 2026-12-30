# When does the formula stay exact?

[Chapter overview](README.md) · [The formula for all orders](higher-orders.md) · [Stars near an integer](stars.md) · [Chinese proof guide](zh/proofs/linear.md)

For a finite list of nonnegative reals of sum at most $`t`$, score each set of $`r`$ distinct indices separately. Write

```math
S_r(x)=\sum_{|I|=r}\left\lfloor\prod_{i\in I}x_i\right\rfloor,
\qquad F_r(t)=\max_x S_r(x).
```

Increasing one coordinate brings the sum up to the prescribed total without decreasing the score. The maximum exists since the attainable scores are integers between zero and $`t^r/r!`$. The stronger [sampling bound](zh/proofs/higher.md) in §2 gives $`F_r(t)\le\binom tr`$ for $`t\ge r`$, with equality at every integer $`t=N\ge r`$ by taking $`N`$ ones. We use the falling factorial definition of $`\binom tr`$ for real $`t`$.

Let $`A_r(t)`$ be the literal [table in §§2–4](zh/proofs/all_orders.md). In each eligible branch take the last affordable entry in the prescribed order, then maximize the scores across branches. Drop constructions requiring a negative number of ordinary coordinates and give an empty table value zero. The question concerns the last failure anywhere on the real line.

```math
\tau_r=\inf\{T\ge0\mid F_r(t)=A_r(t)\text{ for every }t\ge T\}.
```

## The uniform onset

**Theorem.** There is an absolute constant $`C`$ such that $`F_r(t)=A_r(t)`$ for every integer $`r\ge3`$ and every real $`t\ge Cr`$. Moreover,

```math
\boxed{
23.08017013381525\ldots=c_1
\le \liminf_{r\to\infty}\frac{\tau_r}{r}
\le \limsup_{r\to\infty}\frac{\tau_r}{r}
\lt\infty .}
```

Thus $`\tau_r=\Theta(r)`$. The proof gives no numerical value for $`C`$. For a given input one can still use the [explicit sufficient bound](zh/proofs/effective_compare.md) $`t\ge2^{10^7r^6}`$, a separate exact result or a matching upper bound. The **asymptotic lower bound** above cannot certify a particular input.

### Why a linear upper bound suffices

Suppose the assertion about $`C`$ fails. Take counterexamples with $`t/r\to\infty`$. The explicit bound for each fixed order forces $`r\to\infty`$. Put $`\chi=r/t`$ and $`\mathcal C=\binom tr`$. We work along subsequences of these counterexamples, always starting with an actual optimizer. Even here $`r^2/t`$ can diverge, so replacing sampling without replacement by independent draws could lose almost all the distinct sets.

**Find a common unit.** In branch $`q`$ write

```math
a_q=q^{1/r-1},\qquad
t/a_q=J+p_q=qM+s+p_q,\qquad
0\le s\lt q,\quad 0\le p_q\lt1,
```

where $`J,M,s`$ are integers. An ordinary coordinate is $`q`$ in these units, hence $`q^{1/r}`$ in the original list. Taking $`M`$ such coordinates and one of size $`s`$ in the new units scores $`q\binom Mr+s\binom M{r-1}`$. The [concentration theorem, (1)–(4)](zh/proofs/linear_bulk.md) proves that these simple lists already give the correct first term of the deficit,

```math
\frac{1-F_r(t)/\mathcal C}{\chi}
=\min_{1\le q\le5}
\left(\frac{\log q}{2}+\frac{p_q}{q}\right)+o(1).
```

One must compute $`p_q`$ using the exact unit. For the optimizer we may fix one of these five $`q`$ along a subsequence. It survives the phase cutoffs since at each excluded phase the second branch has strictly smaller first-order loss [by §1 of the branch comparison](zh/proofs/linear_compare.md).

Here is the key rigidity argument from the [alternative proof, §§3–7](zh/proofs/linear_saddle.md). Under sampling proportional to score, a possible limiting product initially has the form $`q\prod_{k\ge2} k^{Z_k}`$, with independent Poisson counts of means $`\lambda_k`$. A large coordinate saves some rounding loss but cannot pair with itself. Comparing these effects against the simple list in the same unit gives

```math
\frac12\sum_{k\ge2}(k-1)\lambda_k
\le \frac1q\left(1-e^{-\sum_{k\ge2}(1-1/k)\lambda_k}\right).
```

If any mean were positive, $`1-e^{-a}\lt a`$ for $`a\gt0`$ and $`(1-1/k)/q\le(k-1)/2`$ would contradict this inequality. All the counts vanish.

In units $`u_i=x_i/a_q`$ there is now a group of coordinates of size asymptotic to $`t`$ on which $`u_i/q\to1`$ uniformly. The outside mass is $`o(1/\chi)`$. There are nonnegative integer labels $`v_i`$ summing **exactly** to $`J`$, equal to $`q`$ on this set. With probability $`1-o(1)`$ a single uniform sample of $`r-1`$ distinct ordinary indices reads every outside label correctly when paired with that coordinate. The simultaneity follows from monotonicity. All the readings $`\lfloor u_i e^Y\rfloor`$ increase weakly with the same sampled log deviation $`Y`$. If two samples give the same sum, they agree coordinate by coordinate.

**Reduce to bounded exceptions.** [The integer label theorem, §2](zh/proofs/linear_labels.md) bounds the sum of squares of labels other than zero and $`q`$, with one provisional exception. For $`q=1,4`$ there may be $`m=O(\chi^{-1/2})`$ labels equal to 2. Apply [the truncation lemma, §§3–6](zh/proofs/linear_tail.md) first with $`K=4,B=8`$. It keeps the labels and gives a feasible list with exact ordinary values, these possible twos and a bounded exceptional part, at a cost of at most $`O(\chi^4)\mathcal C`$ points. The estimates for arbitrarily many tiny zero labels use their total mass.

The [splitting comparison, §§2–6](zh/proofs/linear_half.md) now bounds $`m`$ by a constant in branch 1 and the odd rows of branch 4. In an even row of branch 4 it proves the exact optimum is

```math
\max_{4n+2m=J}
\left(4\binom nr+2m\binom n{r-1}+\binom m2\binom n{r-2}\right),
\qquad n,m\in\mathbb Z_{\ge0}.
```

Indeed, splitting one 4 gains $`\binom{n-1}{r-2}-\binom m2\binom{n-1}{r-3}`$. The first nonpositive increment gives the table choice. Section 6 of that proof controls the return from the approximate list by the actual losses among ordinary sets. This disposes of the even row.

**Fix the first five coefficients.** Return to the original optimizer and truncate again, this time with $`K=7`$. For a bounded exceptional list $`y`$ replacing $`k`$ ordinary coordinates define

```math
G_y(X)=(1+X)^{-k}\sum_{I\subseteq [|y|]} X^{|I|}
\left\lfloor q\prod_{i\in I}(y_i/q)\right\rfloor .
```

Its score is $`[X^r]\,(1+X)^M G_y(X)`$. If two such series first differ by $`b\ne0`$ in fixed degree $`j`$, their score difference divided by $`\mathcal C`$ is $`(b/q+o(1))\chi^j`$ by [the coefficient estimate (2)](zh/proofs/linear_compare.md). The integer $`b`$ has magnitude at least one. The truncation error $`O(\chi^7)\mathcal C`$ therefore forces agreement through degree five with the successive optima in the [bounded classifications of §5](zh/proofs/all_orders.md). A carry first available above degree five leaves all these comparisons unchanged.

The [recovery estimates (10)–(13)](zh/proofs/linear_tail.md) realize those low-degree scores within total distance $`O(\chi D)`$ of the original exceptional coordinates, where $`D\ge0`$ is the net deviation of the remaining ordinary coordinates. This preserves the ability to count actual losses on the original list.

**Count the last point.** A carry means one extra point when a product reaches its next integer. By [the branch comparison, §§3–7, especially (11)](zh/proofs/linear_compare.md), only four families can still produce new thresholds at unbounded degrees. Collect all ordinary labels into a set of size $`M'`$. Let $`S_0`$ be the row's base score and $`L`$ the number of specified sets losing a point, including purely ordinary losses and the required core singleton or pair losses. For each possible exceptional subset $`G`$ let $`\mathcal F_G`$ be the family of ordinary completions that carry. Then

```math
S_r(x)\le S_0+\sum_G|\mathcal F_G|-(1-o(1))L.
```

There are at most $`\binom63+\binom65=26`$ choices of $`G`$. For $`d=r-|G|`$ and the smallest affordable carry size $`j`$ in that family, the [signed counting theorem, (1)](zh/proofs/linear_signed.md) gives

```math
|\mathcal F_G|\le \binom{M'-j}{d-j}+O(\chi)L.
```

The binomial is zero if no threshold is affordable. Permitting negative ordinary deviations is essential. A tiny saving could otherwise cross an arbitrarily close threshold.

The counting proof samples disjoint sets in both orders. For example, if a carry leaves negative total log deviation in its complement, a uniform ordinary set there loses a point with probability $`\gg\chi`$ by the fourth moment bound. In the reverse order a pure carry needs at least two significant contributions or an equally unlikely fluctuation. Its probability is $`O(\chi^2)`$ after grouping by the size of the log sum. The full [two-way count, §2](zh/proofs/linear_signed.md) handles the different set sizes and core deficits. It bounds the exceptional carries by $`O(\chi)L`$. Sections 3–4 show that the remaining sets either contain $`j`$ prescribed indices or are fewer than the sets containing them.

Summing over $`G`$ absorbs every error into the subtracted losses, even when $`L=0`$. The table achieves the remaining binomials by raising the same $`j`$ ordinary coordinates equally, including when the triples and quintuples share them. Thus $`F_r(t)\le A_r(t)`$. Feasibility gives the reverse inequality and contradicts the counterexamples. This proves the upper bound.

## The ten-coordinate carry

It is tempting to repair the table by retaining old witnesses. Define $`B_r(t)`$ by comparing every affordable entry of the **current** integer row in each eligible branch. Define the full historical maximum by

```math
A_r^\uparrow(t)=\max_{0\le u\le t}A_r(u).
```

Since $`F_r`$ is nondecreasing, $`A_r^\uparrow\le F_r`$. For sufficiently large orders with $`t/r\ge23`$, $`A_r\le B_r\le A_r^\uparrow`$ since each retained entry was once selected in its own row. The [calculator](orders.py) also tries constructions outside these three rules.

### The last drop in the table

Consider the odd row of branch 2. Write $`t/a_2=2M+1+p_2`$ and set

```math
b_j=2j\big((3/2)^{1/j}-1\big),\qquad
P=5\sqrt{10}-15,\qquad u=2\sqrt2-2.
```

For $`1\le j\le\min(r,M)`$ and $`b_j\le p_2`$ take one 1, $`M-j`$ twos and $`j`$ copies of $`2(3/2)^{1/j}`$, all in units of $`a_2`$. A set containing the 1 always scores one. Among the others, precisely those containing all raised coordinates score three instead of two. The list therefore earns

```math
O_j(M)=2\binom Mr+\binom M{r-1}+\binom{M-j}{r-j}.
```

Since $`b_{360}\lt P\lt b_{359}`$, the last such score retained by the original table is $`O_{360}`$. At $`P`$ the table changes to five copies of $`\sqrt{10}`$. This improves its quadratic coefficient, yet the other coefficients can outweigh the improvement.

Let $`H_r`$ be the onset of permanent equality $`A_r=A_r^\uparrow`$. The [last-drop theorem, §§2–5](zh/proofs/linear_barrier.md) gives $`H_r=c_*r+O(1)`$. Here is how the global comparison selects $`c_*`$. For large $`r`$ with $`t/r\ge23.05`$ the adjacent-entry differences and cutoff comparisons in §§2–3 leave only the change at $`P`$ as a possible drop. The internal comparison in branch 2 changes sign near $`24.0631r`$. By then another branch already beats the old score.

Write $`N=\lfloor t\rfloor`$. In the last competing interval, $`M=N-16`$ and $`P\le p_2\lt u`$. Branch 3 gives

```math
W_r(N)=3\binom{N-27}r+7\binom{N-27}{r-1}
                 +6\binom{N-27}{r-2}.
```

In fact [the phase bounds in §4](zh/proofs/linear_barrier.md) hold throughout $`23.08017\lt N/r\lt23.08018`$ for sufficiently large orders in this interval. Branches 1 and 5 are excluded. Dividing by $`\binom Nr`$, the limiting scores of branches 2 and 4 are below 1.00683 and 1.003, respectively, while branch 3 exceeds 1.00685.

For $`N/r\to c`$ put $`z=1/(c-1)`$. Ratios of adjacent binomials give, for fixed $`j`$,

```math
\frac{O_j(N-16)-W_r(N)}{\binom{N-27}r}
\longrightarrow
\Psi_j(c)=(2+z+c^{-j})(1+z)^{11}-3-7z-6z^2.
```

The factor $`c^{-j}`$ is the limiting probability of including the designated $`j`$ indices. The equation $`\Psi_{360}(c_*)=0`$ gives $`c_*=23.0801701338146205\ldots`$. For the bounded error in $`H_r`$, [§5, equation (12)](zh/proofs/linear_barrier.md) writes the finite ratio as a decreasing rational function of $`N`$. Its zero is $`c_*r+O(1)`$ by the simple limiting root and a uniform $`O(1/r)`$ expansion. The last integer strictly below that zero gives the last failure interval, which ends at $`p_2=u`$.

### A construction beyond every old record

Define $`c_1=1+1/z_1`$ by the unique positive root of

```math
(2+z_1)(1+z_1)^{11}+z_1^{10}(1+z_1)
=3+7z_1+6z_1^2.
```

This is $`\Psi_{10}(c_1)=0`$. In the polynomial part of $`\Psi_j`$ the constant is $`-1`$ and every other coefficient is positive. The additional term $`c^{-j}(1+z)^{11}`$ increases strictly with $`z`$. Thus each function decreases strictly with $`c`$ and $`\Psi_{10}(c_*)\gt\Psi_{360}(c_*)=0`$ proves $`c_1\gt c_*`$. The difference is about $`6.35\times10^{-13}`$. For instance, rational substitution gives

```math
\Psi_{10}(23.0801701338152559)\gt0\gt\Psi_{10}(23.0801701338152560).
```

Fix any $`c_* \lt c\lt c_1`$. For **every** sufficiently large order take $`N=\lfloor cr\rfloor`$ and $`t=N+0.91195`$. The odd row has $`M=N-16`$ and

```math
p_2\longrightarrow31+2(0.91195)-2c\log2
\in(0.82798,0.82801).
```

By the [threshold bounds in §1](zh/proofs/outside_barrier.md), $`P\lt b_{10}\lt0.82760\lt p_2\lt u\lt b_9`$ eventually. Ten raised coordinates fit. Since $`c\gt c_*`$, the last drop has already passed. Since $`\Psi_{10}(c)\gt0`$, we obtain

```math
F_r(t)\ge O_{10}(N-16)\gt W_r(N)
=A_r(t)=B_r(t)=A_r^\uparrow(t).
```

Taking the lower limit in $`r`$ and then letting $`c\uparrow c_1`$ proves the theorem's lower bound. A [finite rational check in §2](zh/proofs/outside_barrier.md) uses $`r=10^{16}`$ without constructing the enormous binomial integers.

There is a [restricted optimality theorem](zh/proofs/odd_barrier.md) here. For $`r\ge10`$, $`M\ge\max(2r,r+7)`$ and $`b_{10}\le p_2\lt u`$, require the scaled list $`y`$ to have integer parts summing to $`2M+1`$, fractional parts summing to at most $`p_2`$ and pair score $`\sum_{i\lt j}\lfloor y_i y_j/2\rfloor\ge M^2`$. Its maximum is the larger of $`O_{10}`$ and the five-coordinate score. Removing the pair-score or integer-part requirement remains a substantive issue.

## The dense regime

Now let $`r\to\infty`$ and $`N/r\to c`$ with $`1\lt c\lt\infty`$ and $`N`$ integral. For a real offset $`p`$ put

```math
V_{N,r}(p)=\frac{F_r(N+p)}{\binom Nr},\qquad
\alpha=1/c,\quad \beta=1-\alpha,\quad z=\alpha/\beta.
```

Usually $`N=\lfloor t\rfloor`$, but allowing all real offsets is convenient at boundaries. Every fixed degree now contributes to the limiting score.

### A variational formula

A template consists of an integer $`j`$ and a finite, possibly empty, list of positive ratios $`a_1,\ldots,a_m`$. There is no imposed bound on $`m`$. Set

```math
\begin{aligned}
R&=p+j-\sum_i a_i,\\
B_{c,p}(j,a)&=\beta^j\sum_{S\subseteq[m]} z^{|S|}
\left\lfloor e^{\alpha R}\prod_{i\in S}a_i\right\rfloor,\\
U(c,p)&=\sup_{j,a} B_{c,p}(j,a),\qquad L(c,p)=\sup_{p'\lt p}U(c,p'),\\
U_\pm(c,p)&=\max\left\{L(c,p),\sup_{\pm R\ge0}B_{c,p}(j,a)\right\}.
\end{aligned}
```

The strict floor $`\lceil x\rceil-1`$ in place of each floor gives $`L`$ after taking the supremum. This follows by approaching $`p`$ from below for each fixed finite template.

**[Dense limit theorem](zh/proofs/dense_variation.md) (§1).** The following extrema range over all integer sequences with $`N/r\to c`$. Allowing $`p'\to p`$ too gives

```math
\liminf V_{N,r}(p')=L(c,p),\qquad
\limsup V_{N,r}(p')=U(c,p).
```

Holding $`p`$ exactly fixed gives

```math
\liminf V_{N,r}(p)=\min(U_+,U_-),\qquad
\limsup V_{N,r}(p)=\max(U_+,U_-)=U.
```

We have $`0\lt L\le U\le\beta^{-p}`$ and $`U`$ is right continuous in $`p`$. At fixed $`c`$ only countably many offsets can have $`L\lt U`$. At fixed $`p`$ only countably many slopes can have $`U_+\ne U_-`$. When both $`c,p`$ are algebraic the fixed-offset limit always equals $`U`$ [by §8.4](zh/proofs/dense_variation.md).

**Proof using the compactness and sampling lemmas.** Take $`N-j`$ copies of $`b`$ and one copy of each $`ba_i`$, with

```math
b=\frac{N+p}{N-j+\sum_i a_i},\qquad
r\log b=-r\log(1-R/(N+p))\ge\frac{rR}{N+p}.
```

The product in class $`S`$ tends to $`e^{\alpha R}\prod_{i\in S}a_i`$ and its relative multiplicity $`\binom{N-j}{r-|S|}/\binom Nr`$ tends to $`\beta^j z^{|S|}`$. The inequality guarantees every integer threshold for $`R\ge0`$ when $`N+p\le cr`$, and for $`R\le0`$ on the other side. A template at strictly smaller budget survives on either side. This proves the lower estimates, including attainability of the upper envelope by choosing the favorable side.

For the converse, [§2, equations (9)–(11)](zh/proofs/dense_variation.md) show that a list earning a positive fraction of the baseline has $`N+O(1)`$ entries at least $`1/2`$ and

```math
\sum_{x_i\lt 1/2}x_i+\sum_{x_i\ge1/2}(x_i-1)^2=O(1).
```

Deleting entries below $`\epsilon`$ costs $`O_b(\epsilon^{b-1})`$ of the baseline for each fixed exponent $`b\gt1`$. Redistribute the freed mass equally. The remaining logarithms have bounded square sum for fixed $`\epsilon`$. Couple a uniform set of size $`r`$ to a binomial number of entries by taking initial segments of the same random permutation. The [sampling lemma, §3, (17)](zh/proofs/dense_variation.md) bounds the mean square difference of the log sums by $`O_\epsilon(N^{-1/2})`$.

After a subsequence, the log sum has a limit represented by centered Bernoulli terms, a constant and a possible independent Gaussian. A nonzero Gaussian variance or infinitely many nonzero Bernoulli coefficients gives an atomless law. For the latter assertion, condition on all but $`h`$ coefficients of one sign. Subsets producing any single value form an antichain, whose probability is at most the largest binomial mass, $`O_c(h^{-1/2})`$. Such laws can be approximated from strictly lower budgets, so their score is at most $`L`$. In the remaining case the limit is a finite template. Upper semicontinuity of the floor and the moment bounds give at most $`U`$. Letting $`\epsilon\downarrow0`$ proves the joint upper estimate. Approaching $`p`$ from below by a diagonal sequence gives the joint lower envelope.

For a fixed offset, [§§5–6](zh/proofs/dense_variation.md) prove the one-sided identities $`U(c-,p)=U_+`$ and $`U(c+,p)=U_-`$. The delicate case is an integer product approached from the unfavorable side. Centering the tail before coupling keeps the sampling error small relative to its own standard deviation. Successively separating large coefficients leaves either a normal limit or the antichain estimate for a shrinking interval. This rules out retaining a score above $`L`$ by many tiny perturbations on that side. Choosing nearby slopes on the side with smaller envelope and taking a diagonal sequence proves the fixed-offset lower limit.

### How close is the sequence to the line?

For fixed $`c,p`$ suppose $`d_N=N+p-cr\to d`$. In the construction above, writing $`T=N+p`$ gives

```math
r\log b-\alpha R=
\frac{\alpha R}{T}(R/2-d_N)
+O\!\left(\frac{1+|d_N|}{T^2}\right).
```

For finite $`d`$ set $`H_d(R)=R(d-R/2)`$. [Theorem 2 in §8](zh/proofs/dense_variation.md) bounds the lower and upper limits, respectively, by

```math
\max\{L,\sup_{H_d(R)\lt0\ \mathrm{or}\ R=0} B_{c,p}\}
\le \liminf V_{N,r}(p)\le\limsup V_{N,r}(p)
\le\max\{L,\sup_{H_d(R)\le0} B_{c,p}\}.
```

Only $`R=2d\ne0`$ can separate the two bounds. For irrational $`c`$ both are attainable by suitable sequences, and for rational $`c`$ they agree at every attainable $`d`$. For $`d=-\infty,0,+\infty`$ the respective limits are $`U_+,U,U_-`$.

## Three diagonal examples

**A positive fractional gap at $`c=28/15`$.** For $`N/r\to28/15`$ and all sufficiently large orders, the original table never beats $`\binom Nr`$ from $`N`$ through $`N+2/3`$. For each fixed row polynomial $`P`$ one uses

```math
\frac{[X^r]\,(1+X)^{N-h}P(X)}{\binom Nr}
\longrightarrow\beta^h P(z).
```

The [row comparison in §4.2](zh/proofs/dense_order.md) bounds every competing row strictly below one at $`\beta=13/28,\ z=15/13`$, including upper bounds for the variable carries. Branch 1 gives exactly one. Even earlier witnesses cannot beat the integer optimum.

Take $`N-4`$ copies of $`s=2^{1/r}`$ and four of $`s2^{-1/4}`$. Their cost above $`N`$ tends to $`(28/15)\log2+4(2^{-1/4}-1)\lt2/3`$. With $`i`$ small entries the product is $`2^{1-i/4}`$, so

```math
F_r(N+2/3)\ge\binom Nr+\binom{N-4}r.
```

The relative gain tends to $`(13/28)^4\approx0.04647`$. For $`r\equiv10\pmod{15}`$ and $`N=\lfloor28r/15\rfloor`$ the budget is exactly $`28r/15`$. At $`r=1000`$ the extra term is already 4.6217% of the baseline. This is a lower bound for the unrestricted maximum.

**Two limits at the same offset.** Fix $`c\gt1`$ sufficiently close to one and take $`p=c\log2`$. The empty template with $`j=0`$ has $`R=p`$ and scores two. For $`j=1`$ and $`a_1=a_2=c/2`$ the three products are $`2e^{-\beta},ce^{-\beta},c^2e^{-\beta}/2`$. Their strict floors are $`1,1,0`$, giving $`L\ge\beta+2\alpha=2-\beta`$. The [matching upper bounds, §7](zh/proofs/dense_variation.md) give

```math
U_+=U=2,\qquad U_-=2-\beta+o(\beta)\quad(c\downarrow1).
```

For each such fixed $`c`$ take $`N=\lfloor cr-\sqrt r\rfloor`$ or $`N=\lfloor cr+\sqrt r\rfloor`$. The normalized optimum along the first sequence tends to the upper value and along the second to the strictly smaller value. The expansion in $`\beta`$ compares these limits **after** taking the order to infinity.

A different regime arises when $`N-r\to\infty`$ and $`\beta_N=(N-r)/N\to0`$ together. Set $`\mu_1=0`$ and $`\mu_m=(m-1)\log(m/(m-1))`$ for $`m\ge2`$. The [near-full-order theorem, §1](zh/proofs/dense_edge.md) gives $`V_{N,r}(p)=m+O(\beta_N)`$ on compact subintervals of $`(\mu_m,\mu_{m+1})`$. At $`p=\log2`$ itself the limit is $`1.27881352587725\ldots`$. See [the integer layers](stars.md) for finer behavior close to the next integer.

**A tangency at $`c=3`$.** Take $`N=3r`$ and budget $`N+7`$. Compare $`N`$ copies of $`9^{1/r}`$ with $`N-2`$ copies of $`8^{1/r}`$ and two further entries at $`5/2`$ and $`1/4`$ times that value. Both fit eventually. The second list scores $`8,20,2,5`$ in the four classes of exceptional subsets. Its limiting score minus the first, in units of $`\binom Nr`$ at sampling fraction $`x`$, is

```math
8(1-x)^2+22x(1-x)+5x^2-9=-(3x-1)^2.
```

For distinct indices replace $`x`$ by $`r/N`$ and $`x^2`$ by $`r(r-1)/(N(N-1))`$ in the expanded polynomial. The finite difference is **positive**, exactly $`2/(N-1)`$. This compares two feasible lists only. The [general tangency argument, §6](zh/proofs/dense_transfer.md) shows how sampling without replacement can reverse the sign at a contact of any order.

## Sharp stability

Return to $`r\to\infty`$ and $`r/t\to0`$. Suppose a sequence of lists satisfies

```math
\frac{F_r(t)-S_r(x)}{\binom t{r-1}}\longrightarrow\delta\lt\infty.
```

Sample uniformly among sets scoring at least one point. Let $`b`$ be the probability that the limiting score exceeds its smallest support point. Allow the budgets, including their phases, to vary freely. For $`0\le b\lt1`$ the [sharp loss formula, §§10–12](zh/proofs/linear_saddle.md) is

```math
\begin{aligned}
\Lambda&=-2\log(1-b),\qquad \gamma=(1+\log2)/2,\qquad
Z\sim\operatorname{Poisson}(\Lambda),\\
H_\Lambda(p)&=\mathbb E\!\left[p-2^{-Z}\lfloor2^Zp\rfloor\right],\\
\delta_{\min}(b)&=\Lambda/2-\gamma+
\min\{H_\Lambda(\gamma),H_\Lambda(7/8)\}
=\tfrac12b^2+O(b^3)\quad(b\downarrow0).
\end{aligned}
```

The minimizing phase changes from $`\gamma`$ to $`7/8`$ at $`\Lambda=1.929414634026\ldots`$. For $`b\gt0`$ equality determines a unique limiting score law, $`2^Y`$ with $`Y\sim\operatorname{Poisson}(-\log(1-b))`$.

The factor two in $`\Lambda`$ comes from the sampling rule. Under sampling proportional to score the Poisson means are $`\lambda_k`$. Reweighting by reciprocal score gives uniform sampling of positive sets and changes each mean to $`\lambda_k/k`$. Thus $`-\log(1-b)=\sum_k\lambda_k/k\le\frac12\sum_k\lambda_k`$. By [§10.1](zh/proofs/linear_saddle.md), replacing any multiplier $`k\ge3`$ by 2 saves at least $`(k-2)/2`$ in continuous cost and gives up strictly less in rounding gains. The resulting minimum increases strictly with total intensity. Hence only doubles can attain the bound, and §10.2 realizes it with ones, twos and at most one remainder. The uniqueness assertion concerns the limiting law.

## Open questions

Does $`\tau_r/r`$ converge, and if so is its limit $`c_1`$? The [transfer theorems, §§1 and 5–7](zh/proofs/dense_transfer.md) explain part of the difficulty. For $`c\gt2`$ let $`\mathcal A(c,p)`$ be the limiting table evaluated from the right at each phase boundary. A strict gap $`U\gt\mathcal A`$ forces a positive fractional gap near $`cr`$ for every sufficiently large order. Equality alone can miss a tangency.

Away from row boundaries, cutoffs, thresholds and their accumulation points, suppose the winning table score function is unique. For a template with integer class scores $`k_S`$ its score function is $`\sum_S k_S x^{|S|}(1-x)^{j-|S|}`$. [Theorem 3](zh/proofs/dense_transfer.md) gives a precise criterion. Local eventual exactness holds if and only if $`U=\mathcal A`$ throughout a neighborhood and every finite template attaining $`U`$ at the point has that same score function. Multiple leading functions and sequences approaching a jump from below still require additional control.

At a jump $`U\gt L`$ a finite template attains $`U`$ [by §4 of the variational proof](zh/proofs/dense_variation.md). The [attainment theorem](zh/proofs/dense_attainment.md) rules out any Gaussian variance in a generalized maximizer. Whether a finite template always suffices remains open.

This article summarizes an internal research draft. The linked proofs have not undergone external peer review.
