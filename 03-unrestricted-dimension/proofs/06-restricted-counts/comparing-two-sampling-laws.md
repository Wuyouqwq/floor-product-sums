# Comparing uniform sampling over targets and over optimizers

The [examples and numerical plots](../../06-random-sampling/sampling-targets-or-optimizers.md) compare two sampling schemes under the same restrictions. Using the classification of minimum sums and estimates for the number of exact optimizers with at most three distinct positive values, we determine when the ordering of the two probabilities reverses.

## 1. The problem and the formulas

Among the exact optimizers satisfying $T(x)=g(M)$ and having sum of floored pairwise products equal to $M$, there are $k=K_3(M)$ with at most three distinct positive values, of which $u=K_2(M)$ have at most two. We disregard permutations and zero entries, so $0\le u\le k$. Given $X,A\ge1$, retain the set of targets
```math
 \mathcal S=\{1\le M\le X:1\le k\le A\}.
```
First choose a target with weight $k^t$, then choose uniformly among its $k$ qualifying optimizers, where $0\le t\le1$. Conditional on the target, the probability of drawing an optimizer with at most two distinct positive values is $u/k$. Taking the weighted average over targets gives the overall probability, which we call the success probability,
```math
 P_t=\frac{\sum_{\mathcal S}u k^{t-1}}{\sum_{\mathcal S}k^t}.
```
At $t=0$ all targets are equally likely and $P_0$ is the arithmetic mean of the individual success probabilities $u/k$. At $t=1$ all qualifying optimizers are equally likely and $P_1=\sum u/\sum k$. We can compare the two directly using
```math
 P_1-P_0=\frac{\operatorname{Cov}_{\mathcal S}(k,u/k)}{\mathbb E_{\mathcal S}k},
```
where expectation and covariance are both taken uniformly over targets. Since $\mathbb E_{\mathcal S}[k(u/k)]=\mathbb E_{\mathcal S}u$, the identity holds even for finite samples. If targets with more qualifying optimizers tend to have higher success probabilities, uniform sampling over optimizers gives the higher overall success probability.

Write
```math
 a=\min(A,X^{1/2}),\quad b=\min(A,X^{3/8}),\quad c=\min(A,X^{1/4}),\qquad
 L_t(a)=1+\int_1^a x^{t-1}\,dx .
```

**Theorem.** The implied constants are uniform in $X,A\ge1$ and $0\le t\le1$. All sums and counts below are restricted to $\mathcal S$.
```math
\begin{aligned}
 \sum k^t&\asymp\sqrt X\left(a^{1+t}+b^{4/3+t}+c^{2+t}\right), \tag{1}\\[0pt]
 \#\{M:u>0\}&\asymp\sum u\asymp a\sqrt X, \tag{2}\\[0pt]
 \sum u k^{t-1}&\asymp\sqrt X L_t(a). \tag{3}
\end{aligned}
```
Consequently,
```math
\boxed{\displaystyle P_t\asymp
 \frac{L_t(a)}{a^{1+t}+b^{4/3+t}+c^{2+t}}.}
```

The three rows below distinguish existence from the probability of selection. For a given target the first row checks only whether $u>0$. The other two require drawing one of the $u$ successful optimizers out of $k$.
```math
\begin{array}{ll}
\text{Existence for a uniformly chosen target} &
 \displaystyle\asymp\frac{a}{\min(A^2,\sqrt X)},\\[4pt]
\text{Uniform target, then uniform optimizer} &
 \displaystyle P_0\asymp\frac{\log(2a)}{\min(A^2,\sqrt X)},\\[4pt]
\text{Uniform draw from all qualifying optimizers} &
 \displaystyle P_1\asymp\frac{a}{a^2+b^{7/3}+c^3}.
\end{array}
```
For $A\le X^{1/4}$ the first probability has order $1/A$. It then grows like $A/\sqrt X$ until it reaches constant order. Throughout the range $A\ge X^{1/4}$ the second probability already has order $\log(2X)/\sqrt X$. Only the third still goes through several regimes of growth and decay.

## 2. The ordering of the probabilities reverses at least four times

Let $X$ tend to infinity. The right column below gives the order of $P_1/P_0$. For each row we need only take the largest term in (1) at $t=1$. The first and last thresholds mark changes in the order of growth. Logarithmic factors also affect where the two probabilities actually coincide.

| Count bound $A$ | Dominant term in $a^2+b^{7/3}+c^3$ | Order of $P_1/P_0$ |
|---|---|---|
| $1\le A\le X^{1/4}$ | $A^3$ | $1/\log(2A)$ |
| $X^{1/4}\le A\le X^{9/28}$ | $X^{3/4}$ | $A/(X^{1/4}\log X)$ |
| $X^{9/28}\le A\le X^{3/8}$ | $A^{7/3}$ | $\sqrt X/(A^{4/3}\log X)$ |
| $X^{3/8}\le A\le X^{7/16}$ | $X^{7/8}$ | $A/(X^{3/8}\log X)$ |
| $X^{7/16}\le A\le X^{1/2}$ | $A^2$ | $\sqrt X/(A\log X)$ |
| $A\ge X^{1/2}$ | $X$ | $1/\log X$ |

At the five scales $X^{1/4}, X^{9/28}, X^{3/8}, X^{7/16}, X^{1/2}$ the ratio tends successively to zero, infinity, zero, infinity and zero. Taking integer parts leaves the conclusion unchanged. The four reversals can be localized to within constant factors of the following four quantities, respectively,
```math
 X^{1/4}\log X,\qquad
 \frac{X^{3/8}}{(\log X)^{3/4}},\qquad
 X^{3/8}\log X,\qquad
 \frac{\sqrt X}{\log X}.
```
More precisely, the ratio lies on opposite sides of 1 at sufficiently small and sufficiently large fixed multiples of each quantity. Since $A$ is an integer, a reversal need not involve equality. We make no claim that each range contains only one reversal.

These four reversals compare $P_1$ with $P_0$. Near $X^{9/28}$ and $X^{7/16}$ in the table, the class of targets contributing the most optimizers changes. For the effect of these two changes on the sampled number of exceptions and largest coordinate, see [two jumps in the medians under uniform sampling over optimizers](two-median-jumps.md).

**How large can the ratio of the probabilities be?** Allowing the bound $A$ to vary, we obtain
```math
 \max_A P_1/P_0\asymp X^{1/14}/\log X,\qquad
 \max_A P_0/P_1\asymp\log X.
```
The order of the first maximum is attained at $A\asymp X^{9/28}$. The second peak at $A\asymp X^{7/16}$ gives only $X^{1/16}/\log X$.

## 3. Why the denominator has three terms

We use the [pointwise classification of counts for at most three distinct positive values](counting-with-at-most-three-values.md) and the [pointwise square-root lower bound](three-values-square-root-lower-bound.md). In the usual case the minimum sum is $p/\sqrt d$, with $p=dn+j$ and deficit $h=d\binom n2+nj-M$. The first $X$ targets meet only $O(\sqrt X)$ plateaus, each with $h=O(\sqrt X)$. Positive offsets and bounded deficits contribute $O(\sqrt X)$ in total. Large deficits fall into three classes.

- Class A has $k\asymp h$. On each plateau we need only sum over $h\ll a$, for a total of at most $O(a^{1+t})$.
- Class B has $k\asymp h^{3/4}$. On each plateau we need only sum over $h\ll b^{4/3}$, for a total of at most $O(b^{4/3+t})$.
- Class C has $k\gg\sqrt h$. On each plateau we need only sum over $h\ll c^2$. By the [average upper bound for two numerators not divisible by the lattice parameter](counting-with-at-most-three-values.md), the sum of the counts over deficits up to $Y$ is $O(Y^{3/2})$. Jensen's inequality for the concave function $x^t$ bounds the sum of the powers with exponent $t$ by $O(Y^{1+t/2})$. Take $Y\asymp c^2$.

For the lower bound we need each case to occur on sufficiently many plateaus. It suffices to consider two types of plateaus, those with integer minimum sum and those with minimum sum on the square-root-of-2 lattice.

**Sufficiently long plateaus.** Take an integer $T$ in $[\sqrt X/2,\sqrt X]$. By the [error bound for the six basic constructions](../../../01-bounds/error-distribution.md), among vectors of sum strictly less than $T$ the maximum of $\Phi(x)$ exceeds the best value from those constructions by at most 3. On lattice $e$ the baseline for sums strictly less than $T$ is
```math
 \frac{T^2}2-\left(\frac{\sqrt e}2+
 \frac{\delta_e}{\sqrt e}\right)T+O(1),
 \qquad \delta_e=\sqrt e T-\lceil\sqrt e T\rceil+1\in(0,1].
```
This is obtained from $H_e(q)$ by setting $q=\lceil\sqrt e T\rceil-1$. For integer $T$, the coefficient for $e=1$ is $3/2$ and all other coefficients are at least $\sqrt2/2$. All exceed the coefficient $1/2$ of the current integer plateau by a fixed amount.

On the square-root-of-2 lattice take $T=(2n+j)/\sqrt2$ for each of $j=0,1$ and require the fractional part of $T$ to exceed $1/2$. Then the coefficient for $e=1$ exceeds 1, the coefficient for $e=2$ is $\sqrt2$, and those for the other lattices are at least $\sqrt3/2$. Again they all exceed the coefficient $\sqrt2/2$ of the current plateau by a fixed amount. For each $j$, at least one of every three consecutive values of $n$ qualifies, since the largest circular gap between the three fractional parts is $\sqrt2-1<1/2$.

Thus each of the two lattices has $\gg\sqrt X$ plateaus containing all deficits $1\le h\le\eta\sqrt X$ for some sufficiently small absolute constant $\eta>0$. In choosing $h$ we can also ensure $2h<T$.

**Choosing deficits on these plateaus.** Fix a sufficiently small $\epsilon>0$. On integer plateaus take $h\asymp\epsilon a$. On the square-root-of-2 lattice take $h\asymp\epsilon b^{4/3}$ when the numerator is odd, and only odd $h\asymp\epsilon c^2$ when the numerator is even. These choices belong to Classes A, B and C, respectively. For the first two the pointwise estimates immediately give the required lower bound. In the last class the average upper bound shows that at least half the candidates satisfy $k\le C\sqrt h$. Reducing $\epsilon$ ensures $k\le A$, and we then use the pointwise lower bound. Summing the contributions from the three types of plateaus gives (1). For bounded parameters it suffices to use triangular targets, where $u=k=1$.

## 4. Contributions from optimizers with at most two distinct positive values

We first prove the upper bound in (2). On each plateau we use the [counting formula for at most two distinct positive values](counting-with-at-most-two-values.md).

**Integer plateaus.** We have $h\ll a$. Optimizers using 1 and $b$ satisfy $\binom b2\mid h$. For $h>0$ the total number of occurrences is $O(a\sum_{b\ge2}b^{-2})$. Optimizers using 2 and $b\ge3$ satisfy $b(b-2)\mid L$ when $L=2h-p>0$, giving the same upper bound. The zero cases are counted separately. Half-integer optimizers with nonintegral entries satisfy
```math
 L=v(v-2)+2v r(r-1),\qquad v\ge1,\quad r\ge0 .
```
Thus $v=O(\sqrt a)$, with $O(1+\sqrt{a/v})$ choices of $r$ for each $v$, giving at most $O(a^{3/4})$ optimizers of this type. The total per plateau is $O(a)$.

**Noninteger plateaus.** After removing the numerator $d$ there is at most one distinct numerator $b$ left, with multiplicity $v$. Count the empty remainder separately once. If $d\mid b$, a nonempty remainder belongs to Class A and again leads to divisibility by a triangular number, giving $O(a)$ in total. If $d\nmid b$, the [congruence conditions for Classes A, B and C](counting-with-at-most-three-values.md) allow only A or B. Hence $h\ll a^{4/3}$. If $h\le Y$, the identity
```math
 v\{b(b-d)+(v-1)(b^2\bmod d)\}=2dh-j(d-j)
```
and $b^2\bmod d\ge1$ give $v\ll\sqrt Y$ and $b\ll1+\sqrt{Y/v}$. Each pair $(v,b)$ determines a single $h$, giving at most $O(Y^{3/4})$ possibilities. Taking $Y\asymp a^{4/3}$ again yields $O(a)$. The two off-lattice optimizers associated with the square-root-of-2 lattice occur at only one deficit per plateau. There are also finitely many small exceptions. The contribution of positive offsets is within the stated bound as well.

Conversely, on each integer plateau chosen in Section 3, for $1\le h\le\epsilon a$ there is an optimizer with $h$ copies of 2 and enough 1s to complete the sum. Reducing $\epsilon$ ensures $k\le A$. Including $h=0$ gives $\gg a\sqrt X$ distinct targets and proves (2).

**Weighted counts.** Group the values of $k$ in dyadic intervals. By (2), for $k\le 2D$ the sum of $u$ is at most $O(D\sqrt X)$. On $D\le k<2D$ multiply by $k^{t-1}\le D^{t-1}$. Since $k\ll\sqrt X$ we need sum only up to $D\ll a$. The sum of the terms $D^t$ is of order $L_t(a)$, uniformly in $0\le t\le1$. For the lower bound use the same integer plateaus as above, with $u\ge1$ and $k\ll1+h$, and sum $(1+h)^{t-1}$ term by term. This proves (3).

## 5. Targets with a prescribed count for at most two distinct positive values

Fix any integer $r\ge1$. For sufficiently large $X,A$ we can replace $u>0$ in (2) by $u=r$, allowing the implied constants to depend on $r$.

Take the deficit $h_r>0$ given by the [construction for any prescribed count](counting-with-at-most-two-values.md). When the minimum sum is a sufficiently large integer, $u$ is precisely the number of positive triangular divisors of $h_r$, namely $r$. Let $P$ be the product of all primes up to $Z$ and consider $h=h_r(1+P n)$. All original divisibilities persist. For a new triangular number $T$ to divide $h$, we need $m=T/\gcd(T,h_r)>1$ to divide $1+Pn$. If this is possible then $m>Z$ and it is coprime to $P$, so the relative density is $1/m\le h_r/T$.

Take $Z$ large enough that $\sum_{T>Z} h_r/T<1/2$, summing only over triangular numbers. In the range $h\le Y$ there are only $O(\sqrt Y)$ triangular numbers to consider, so the accumulated rounding error is at most $O(\sqrt Y)$. Thus the interval $1\le h\le\epsilon a$ still contains $\gg_r a$ deficits retaining precisely the original $r$ divisibilities. Pair them with each integer plateau from Section 3.

## 6. General sampling weights

Suppose a target's sampling weight depends only on $k$. As the number of qualifying optimizers increases, we require the target weight to be nondecreasing and the weight per optimizer to be nonincreasing. Thus for $1\le x\le y$,
```math
 1\le\frac{w(y)}{w(x)}\le\frac yx,\qquad w(x)>0.
```
We may specify weights only at the integers, or even at a subset of the possible counts. Interpolate between successive specified points by a power function of fixed exponent on each interval, and extend by constants at the two ends. The probability of drawing an optimizer with at most two distinct positive values is
```math
 P(w)=\frac{\sum_{\mathcal S}u\,w(k)/k}{\sum_{\mathcal S}w(k)}.
```
What is the supremum of the success probability under these constraints?

**A general choice of weights.** Write $a=\min(A,\sqrt X)$ and choose $s,m,r$ according to the table.

| Count bound | $s$ | $m$ | $r$ |
|---|---:|---:|---:|
| $A\le X^{1/4}$ | $A$ | $A^2$ | $A^2$ |
| $X^{1/4}<A\le X^{3/8}$ | $X^{1/4}$ | $\sqrt X$ | $A^{4/3}$ |
| $A>X^{3/8}$ | $X^{3/8}$ | $\sqrt X$ | $a$ |

Let $B=a/s$ and $R=\min(B,m/r)$. Give each target weight 1 for counts up to $s$. Above $s$, let the weight grow proportionally to the count until it reaches the cap $R$. Thus
```math
 w_*(k)=\min\{R,\max(1,k/s)\}.
```

**Theorem.** For all $X,A\ge1$ this rule attains the optimal success probability up to an absolute constant factor. More precisely,
```math
 \boxed{\displaystyle \max_w P(w)\asymp P(w_*)\asymp
 \frac{\log s+R+R\log(B/R)}{m}.}
```
This rule determines the order of magnitude. Section 8 gives the exact optimum for a given data set.

**Proof.** Replacing power weights in the calculations of Sections 3 and 4 by a general weight $w$ gives
```math
\begin{aligned}
 \frac{1}{\sqrt X}\sum_{\mathcal S}w(k)
 &\asymp a\,w(a)+b^{4/3}w(b)+c^2w(c)\\[0pt]
 &\asymp m\,w(s)+r\,w(a),\\[0pt]
 \frac{1}{\sqrt X}\sum_{\mathcal S}u\,w(k)/k
 &\asymp w(1)+\int_1^a w(x)\,\frac{dx}{x}.
\end{aligned}
```
For Classes A and B in the first line use monotonicity directly. In Class C each plateau has $O(c^2)$ targets, and the sum of $k$ is $O(c^3)$. Apply $w(k)\le w(c)(1+k/c)$ to these targets. For the lower bounds in Section 3 there are sufficiently many values of $k$ of orders $a,b,c$, respectively, so the corresponding weights are comparable as well. The second line follows by combining terms in each of the three cases in the table. For the upper bound in the last line, again sum over dyadic intervals. Each contributes at most a constant times the weight at its left endpoint. For the lower bound take $1\le h\le\epsilon a$ on integer plateaus, where $u\ge1$ and $k\asymp h$. Truncating at a fixed fraction of the range preserves the order because $w(\epsilon x)\ge\epsilon w(x)$. When $\epsilon a<1$, use triangular targets alone.

Rescale all weights so that $`m\,w(s)+r\,w(a)=m`$. Then $w(s)\le1$ and $w(a)\le m/r$. For $1\le x\le a$,
```math
 w(x)\le\min\{m/r,\max(1,x/s)\}=w_*(x).
```
Conversely, $`w_*`$ is admissible and $`m\,w_*(s)+r\,w_*(a)=m+rR`$ lies between $`m`$ and $`2m`$. Splitting the integral in the numerator at $`s`$ and $`sR`$ gives contributions $`\log s`$, $`R-1`$ and $`R\log(B/R)`$, respectively. Adding $`w_*(1)=1`$ proves the claim.

## 7. Comparison with the best power weights

The maximum ratio of the success probability for the piecewise weight to that for the best power weight is of order $\log X$. Even if the exponent can be chosen after $X,A$ are given, we still have
```math
 \max_{A\ge1}\frac{\max_w P(w)}{\max_{0\le t\le1}P_t}
 \asymp\log(2X).
```
The same estimate holds with $\max(P_0,P_1)$ in the denominator.

For the upper bound, substituting $w(k)=k$ gives $P_1\asymp R/m$, and the numerator on the right of the formula in Section 6 is at most $R(1+\log a)$.

For the lower bound take $A=X^{1/3}$. Then
```math
 s=X^{1/4},\quad B=X^{1/12},\quad R=X^{1/18},
 \qquad B/R=X^{1/36}.
```
By Section 6,
```math
 P(w_*)\asymp X^{-4/9}\log X.
```
For $1/2\le t\le1$, however, $L_t(a)\le 3a^t$, and using only $A^{4/3+t}$ in (1) gives $P_t\ll X^{-4/9}$. For $0\le t\le1/2$ use $L_t(a)\le a^t(1+\log a)$ and keep only $X^{1/2}s^t$ in the denominator to obtain
```math
 P_t\ll X^{-1/2}B^{1/2}\log(2X)=X^{-11/24}\log(2X)\ll X^{-4/9}.
```
Also $P_1\asymp X^{-4/9}$. Thus even a random mixture of power weights cannot match the success probability of this piecewise weight. If a weight is defined on all positive integers and is multiplied by the same constant each time the count doubles, comparison with adjacent powers of 2 shows that the weight is within a constant factor of the corresponding power function.

**The opposite direction.** A weighting scheme intermediate between the two uniform schemes may also have a lower success probability than either. The minimum success probability satisfies
```math
 \min_w P(w)\asymp \min\left\{\frac{1+\log B}{m},\frac1r\right\}.
```
In the integral use $w(x)\ge xw(s)/s$ for $1\le x\le s$ and $w(x)\ge w(s)$ for $s\le x\le a$. Adding $w(1)$ gives at least $(1+\log B)w(s)$. Similarly, working backwards from $a$ gives at least $w(a)$. Comparison with the denominator in Section 6 yields the lower bound. Taking $w(k)=\min(k,s)$ attains the order of the first term, and taking $w(k)=k$ gives at most a constant times the second term.

Since $P_0\asymp\log(2a)/m$ and $P_1\asymp R/m$, even comparison with the less successful of the two uniform schemes gives
```math
 \max_{A\ge1}\frac{\min(P_0,P_1)}{\min_w P(w)}
 \asymp \frac{\log X}{\log\log X}\quad(X\to\infty).
```
Indeed, $R\le B$ and $R\le m/r$, so the ratio is at most a constant times $1+\min(\log(2X),B)/(1+\log B)$. The fraction in this expression is largest at $B=\log(2X)$. This order is attained at $A=X^{1/4}\log X$, where $B=R=\log X$.

## 8. Optimal weights for finite samples

List the observed positive counts in increasing order as $k_1<\cdots<k_n$. Let $v_i$ be the number of targets in each group and $z_i$ the sum of $u$ over those targets. We start with a necessary and sufficient condition that is easy to check.

**Uniform sampling over targets is optimal if and only if its success probability on every proper initial segment is at least that on the full list.** Write $p$ for the success probability on the full list and put
```math
 C_i=\sum_{j\le i}(z_j/k_j-pv_j).
```
Since $C_n=0$, the weighted numerator minus $p$ times the denominator is
```math
 -\sum_{i \lt n} C_i\big(w(k_{i+1})-w(k_i)\big).
```
If every $C_i\ge0$, this expression is nonpositive. If some $C_i<0$, a strict improvement is possible by increasing the weight by a factor of $k_{i+1}/k_i$ at that step alone. If every $C_i>0$, the optimal weight must be constant on these points.

In the four data sets on the website, the success probability under uniform sampling over targets decreases strictly each time we include all targets for the next larger count. Thus uniform sampling over targets is optimal for every count bound. The following code verifies this with integer and rational arithmetic, skipping $k=0$. Run it in the lab directory.

~~~python
from fractions import Fraction
from math_ai.theory.three_counts import sampler_histograms
for X, rows in sampler_histograms().items():
    p = n = steps = 0
    for k, v, _, z in rows:
        if k == 0:
            continue
        if n:
            assert n*z < k*v*p
            steps += 1
        p += Fraction(z,k)
        n += v
    print(X, steps)
~~~

The four runs give 30, 129, 459 and 1,706 strictly decreasing steps, respectively. These comparisons concern the scheme that draws a target first. The probability curve for uniform sampling over optimizers sometimes rises within the first million targets, for example when the bound increases from 8 to 9.

**Weights minimizing the success probability.** Take the first million targets and restrict to $1\le k\le9$. Giving each target weight $w_0(k)=\min(k,8)$ yields the success probability
```math
 p=\frac{493\,778}{4\,557\,789}\approx10.8337\%.
```
Use $w_0$ as the reference weight and redefine $C_i=\sum_{j\le i}w_0(j)(z_j/j-pv_j)$. The data give positive values for the first seven terms, a negative eighth term and a zero final term. The ratio of any admissible weight $w$ to $w_0$ is nonincreasing up to 8 and nondecreasing from 8 to 9. Applying the summation formula above to this ratio makes every term nonnegative. Thus $w_0$ is the unique minimizing weight up to scaling. Run the following lines next to verify this. The last data set retained by the preceding loop is precisely the one for the first million targets.

~~~python
assert X == 1_000_000
T=[(k,v,z) for k,v,y,z in rows if 1<=k<=9]
assert [k for k,v,z in T] == list(range(1,10))
C=0
for k,v,z in T:
    C+=min(k,8)*(Fraction(z,k)-Fraction(493778,4557789)*v)
    assert (C>0 if k<8 else C<0 if k==8 else C==0)
~~~

**An algorithm for arbitrary finite data.** To determine whether the success probability can exceed $p$, compute backwards from the end,
```math
 D_n=z_n/k_n-pv_n,\qquad
 D_i=z_i/k_i-pv_i+\max\{D_{i+1},(k_{i+1}/k_i)D_{i+1}\}.
```
Indeed, once $w(k_i)=1$ is fixed, the next weight lies in $[1,k_{i+1}/k_i]$ and the optimal objective value on the remaining segment is proportional to that weight. We have $D_1>0$ if and only if the success probability can exceed $p$. At each step it suffices to take one endpoint of the interval. Thus some optimal weight is either constant or increases proportionally to the count at each step.

To obtain the exact value, start at $p=0$ and compute the actual success probability for the weights given by the endpoints selected in the recurrence. Replace $p$ by this value and repeat until $D_1=0$. Before termination the probability increases strictly at each step. Since there are only finitely many endpoint choices, the procedure must terminate. All calculations can use rational arithmetic. Replacing the maximum in the recurrence by a minimum and starting at $p=1$ gives the minimizing weights by the same method.

## 9. Reproducing the three probability curves on the website

Run the following Python code in the lab directory. The program [counts by plateau](../../../lab/math_ai/theory/three_counts.py), retaining for each $k$ only the number of targets, the number of these with $u>0$ and the sum of $u$. These three statistics determine the contributions of all targets with the same $k$ under both sampling schemes.

~~~python
from math_ai.theory.three_counts import sampler_histograms
table=sampler_histograms()[1_000_000]
for A in (1,3,11,32,100,2018):
    rows=[r for r in table if 1<=r[0]<=A]
    n=sum(t for k,t,y,z in rows)
    e=sum(k*t for k,t,y,z in rows)
    print(A,n,e,sum(y for k,t,y,z in rows)/n,
          sum(z/k for k,t,y,z in rows)/n,sum(z for k,t,y,z in rows)/e)
~~~

To speed up the calculation on integer plateaus, split the count into a part depending only on $h$ and a correction depending only on $L=2h-p$. Consider optimizers using 2 and $b\ge3$ with additional 1s. If $b$ has multiplicity $v$, completion with a positive number of 1s is impossible precisely when $b(b-2)v\le L$, so these cases must be removed from the count without a bound on the sum of numerators. Since $\binom b2 v\le L<h$ here, no case without a 2 is subtracted in error. Subtract the case with 2 as the only remaining value separately when $L\ge0$. Then add the integer optimizers without 1s and the half-integer optimizers with nonintegral entries. For all other plateaus, reuse the results for each denominator, residue and deficit, handling off-lattice exceptions separately.
