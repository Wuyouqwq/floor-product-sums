# Sampling a target first versus pooling all solutions

At each target $M$ consider only exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. Let $K_r(M)$ count those with at most $r$ distinct positive values. When sampling a solution with at most three distinct positive values, **what is the probability that it has at most two?**

- **Uniform sampling over targets.** Choose uniformly among targets with $K_3(M)>0$, then uniformly among the $K_3(M)$ solutions of that target.
- **Uniform sampling over pooled solutions.** Pool all admissible solutions across targets and give each solution equal probability.

Consider two targets first. [Target 1](../../reader.html#score/1) has only one solution $(1,1)$. [Target 408,811,900,901](../../reader.html#score/408811900901) has 133 admissible solutions, all with exactly three distinct positive values.

**Sampling the target first gives probability $1/2$. Pooling solutions gives $1/134$.** For the same 134 solutions the two probabilities differ by a factor of 67.

## Three probabilities for the first million targets

Among the first million targets 25 satisfy $K_3=0$ and are excluded by both schemes. The first row counts targets admitting a solution with at most two distinct positive values. The last two rows give the probability of sampling such a solution.

| Probability | Computation | Result |
|---|---|---:|
| A random target satisfies $K_2>0$ | 635,514 of 999,975 targets qualify | **63.55%** |
| Sample a target, then a solution | Average $K_2/K_3$ over targets | **3.03%** |
| Pool solutions | 1,282,606 of 185,142,154 solutions qualify | **0.69%** |

In the first row we may choose a solution after selecting the target. The other rows require a random solution. Even those two probabilities differ by a factor of about 4.38.

Let $A$ be the upper limit on the count per target in the [sampling plot](../../reader.html#page/draw). For instance, $A=11$ admits only targets satisfying $1\le K_3\le11$. For a target with $K_3>11$ we exclude all its solutions. The last three columns correspond to the three curves.

| $A$ | A qualifying solution exists | Sample target first | Pool solutions |
|---:|---:|---:|---:|
| 1 | 54.14% | 54.14% | 54.14% |
| 3 | 34.85% | 29.81% | 22.36% |
| 11 | **27.91%** | 14.17% | 8.57% |
| 32 | 32.04% | 8.37% | 4.10% |
| 100 | 40.80% | 5.11% | 1.98% |
| No limit | 63.55% | 3.03% | 0.69% |

As $A$ increases, the fraction of targets with $K_2>0$ first falls and then rises. For the first million targets the minimum is at $A=11$. The other two columns often move in a different direction.

## How the two schemes weight targets

Consider [target 2,038](../../reader.html#score/2038). It has $g(2038)=65$ and 361 exact optimizers. This is the [first target with K₃ = 54](../02-counts-and-inverse-questions/54-with-at-most-two-values.md), and $K_2=3$. Under uniform target sampling every target has equal weight and the desired conditional probability at this target is $3/54$. Under pooled sampling this target has weight 54, of which 3 qualify.

Let $`\mathcal S=\{1\le M\le X:1\le K_3(M)\le A\}`$ be the set of included targets. For each write $k=K_3(M)$ and $p=K_2(M)/k$. If $\mathcal S$ is nonempty, the probabilities under uniform target sampling and pooled sampling are respectively
```math
 P_0=\frac{\sum_{\mathcal S}p}{|\mathcal S|},\qquad
 P_1=\frac{\sum_{\mathcal S}kp}{\sum_{\mathcal S}k}.
```
Taking means and covariances under the uniform law on $\mathcal S$ gives
```math
 P_1-P_0=\frac{\operatorname{Cov}(k,p)}{\mathbb E k}.
```
Positive correlation between the count $k$ and conditional probability $p$ favors pooled sampling. Negative correlation favors sampling the target first. The repeated reversals below come from changes in the sign of this covariance.

## Which scheme gives the higher probability as the range grows?

Consider the first $X$ targets. Two quantities have the same order if their ratio has uniform positive upper and lower bounds. These asymptotic formulas do not directly predict which count limit minimizes the probability for the first million targets.

**No count limit.** Sampling the target first gives probability of order $\log X/\sqrt X$, while pooled sampling gives order $1/\sqrt X$. Their ratio tends to infinity as $X$ grows.

**A count limit can reverse the order.** Again keep only targets with $1\le K_3\le A$. For sufficiently large $X$ we obtain the following table.

| Count limit $A$ | Order for uniform target sampling | Order for pooled sampling | Higher probability asymptotically |
|---|---:|---:|---|
| $X^{1/4}$ | $\log X/\sqrt X$ | $X^{-1/2}$ | Uniform targets |
| $X^{9/28}$ | $\log X/\sqrt X$ | $X^{-3/7}$ | Pooled solutions |
| $X^{3/8}$ | $\log X/\sqrt X$ | $X^{-1/2}$ | Uniform targets |
| $X^{7/16}$ | $\log X/\sqrt X$ | $X^{-7/16}$ | Pooled solutions |
| $X^{1/2}$ | $\log X/\sqrt X$ | $X^{-1/2}$ | Uniform targets |

**For fixed sufficiently large $X$, increasing $A$ reverses the order of the two probabilities at least four times.** At the five limits in the table, as $X$ grows, $P_1/P_0$ tends successively to zero, infinity, zero, infinity and zero. Taking integer parts does not affect the conclusion. These five choices establish the reversals without locating them exactly. The first million targets do not yet exhibit all four.

The explanation lies in the [three growth rates](../05-few-distinct-values/ratios-at-adjacent-targets.md). Set $a=\min(A,X^{1/2})$, $b=\min(A,X^{3/8})$ and $c=\min(A,X^{1/4})$. The [counting theorem](../proofs/06-restricted-counts/comparing-two-sampling-laws.md) gives
```math
 P_1\asymp\frac{a}{a^2+b^{7/3}+c^3}.
```
The three denominator terms correspond respectively to targets with fast, intermediate and slow count growth. As $A$ increases, the slowest class saturates first, followed by the intermediate class. The dominant term changes from $c^3$ to $b^{7/3}$ and then to $a^2$, at scales $X^{9/28}$ and $X^{7/16}$ respectively. At these scales [the median exception count and median largest coordinate also change abruptly](effect-of-a-count-cutoff.md).

## Sampling weights for three targets

Restrict to the three targets below. Choose a target with the given weights and then sample uniformly among its $K_3$ solutions. Again seek the probability of obtaining a solution with at most two distinct positive values.

| Target $M$ | Count $K_3$ | Count with at most two distinct positive values $K_2$ |
|---:|---:|---:|
| [8](../../reader.html#score/8) | 1 | 0 |
| [2](../../reader.html#score/2) | 2 | 2 |
| [17](../../reader.html#score/17) | 4 | 0 |

**A constraint on weights.** When the count $k$ doubles, the weight ratio $w(2k)/w(k)$ may be chosen anywhere in $[1,2]$. The two doublings may use different ratios. Which choice maximizes the probability?

In the order $8,2,17$ of the targets in the table, uniform target sampling gives weights $(1,1,1)$ and probability $1/3$. Uniform sampling over solutions gives target weights $(1,2,4)$ and probability $2/7$. Using the same ratio $r$ twice gives probability $1/(1/r+1+r)$, again at most $1/3$.

**The optimal weights are $(1,2,2)$, giving probability $`2/5=40\%`$.** Only the middle target has qualifying solutions. Normalize its weight to 2. Then the first target has weight at least 1 and the last at least 2, giving the upper bound $2/(1+2+2)$.

## Optimal weights on a consecutive range of targets

In general let the target weight $w(k)>0$ depend only on the count $k$. As $k$ increases require $w(k)$ to be nondecreasing and the weight $w(k)/k$ of each solution to be nonincreasing. The desired probability is then $\sum w(k)p/\sum w(k)$.

- **The four ranges in the plot.** For the first thousand, ten thousand, hundred thousand or million targets, uniform target weights maximize the probability for every count limit. Any unequal weights among the included targets strictly decrease it. This is an exact check on the four data sets.
- **Sufficiently large ranges.** Among the first $X$ targets retain only those with $1\le k\le X^{1/3}$. Take $`w(k)=\min\{X^{1/18},\max(1,k/X^{1/4})\}`$. Start with equal weights. Once $k$ exceeds $X^{1/4}$ the weight grows proportionally to $k$ until reaching $X^{1/18}$, then stays constant. The resulting probability exceeds both $P_0,P_1$, and its ratio to $\max(P_0,P_1)$ has order $\log X$.

A stronger result holds. Even with the range and limit known in advance, optimizing the exponent in the power weights $k^t$ over $0\le t\le1$ still leaves a gap of this order. The key is to let the weights grow on only one interval. Sections 6–8 of the [general rule and proof](../proofs/06-restricted-counts/comparing-two-sampling-laws.md) explain how to locate its endpoints in each range.

### A cap on weights that minimizes the probability

Among the first million targets keep those with $1\le k\le9$ and use $w(k)=\min(k,8)$. This form of weighting also appeared in the three-target example. Here it minimizes the probability over all admissible weights.

| Weight rule | Probability |
|---|---:|
| Equal target weights $w(k)=1$ | 16.2934% |
| Equal solution weights $w(k)=k$ | 10.8394% |
| Weights capped at 8, so $w(k)=\min(k,8)$ | **10.8337%** |

For targets with exactly 9 solutions meeting the restriction on distinct values, the probability is about 11.09%, slightly higher than for pooled solutions over targets with $1\le k\le8$. Reducing the weight at $k=9$ from 9 to 8 reduces the share of this class with higher conditional probability. See Section 8 for the [exact comparison and proof of minimality](../proofs/06-restricted-counts/comparing-two-sampling-laws.md).

With free choice of solution after sampling a target, we may also study the [minimum number of exceptions under a restriction on distinct values](../proofs/06-restricted-counts/fixed-restricted-counts.md). Even at a fixed target the [gap between optimal and random choice](extremal-and-random-optimizers.md) can be large.
