# Extremal sums of floored pairwise products

English · [简体中文](#中文导读) · [Shifted products / 取整前平移](05-shifted-products/README.md) · [Higher products / 任意阶乘积](06-higher-products/README.md)

Let $n\ge2$, and let $x_1,\ldots,x_n$ be nonnegative real numbers with $x_1+\cdots+x_n=t$. **For fixed $t$, how large can the sum of the pairwise products be if we round each product down before adding? Which vectors attain the maximum?**

```math
\Phi(x)=\sum_{1\le i \lt j\le n}\lfloor x_i x_j\rfloor.
```

Write $F_n(t)$ for this maximum. First ignore the floors. The inequality $\sum_i x_i^2\ge t^2/n$ gives

```math
\sum_{i \lt j}x_ix_j=\frac{t^2-\sum_i x_i^2}{2}
\le\frac{n-1}{2n}t^2.
```

Equality holds when $x_1=\cdots=x_n=t/n$. Is this vector still optimal after rounding?

Try $t=4$. The last column rounds down the right-hand side of the bound above.

| Terms $n$ | Equal coordinates | $\Phi$ | Upper bound |
|---:|---|---:|---:|
| 2 | $(2,2)$ | 4 | 4 |
| 3 | $(4/3,4/3,4/3)$ | 3 | 5 |
| 4 | $(1,1,1,1)$ | 6 | 6 |

Equal coordinates are optimal with two or four terms. With three terms, can you raise $3$ to $5$?

## Can three numbers with sum 4 reach the upper bound?

Take $(2,1,1)$. All three products are integers, so $\Phi=2+2+1=5$. With equal coordinates each product is $16/9$, which contributes only $1$.

Increase one coordinate from $4/3$ to $2$ and decrease the other two to $1$. **The sum of the products falls from $16/3$ to $5$, but the sum of their floors rises from $3$ to $5$.** Moving away from the mean reduces the unrounded sum by just $1/3$ and eliminates a rounding loss of $7/3$. [A useful identity](00-problem-and-methods.md) separates these two effects.

Now allow any finite number of coordinates, and write $F(t)$ for the maximum. By the [merging lemma](00-problem-and-methods.md), at $t=4$ it suffices to consider at most four positive entries, so $F(4)=6$. The same lemma shows that for $t<4$ we have $F(t)\le4$. The vector $(2,2,1)/\sqrt2$ has sum less than $4$ and gives $\Phi=4$. Thus $F$ jumps at $t=4$ from $4$ to $6$.

To study the jumps, reverse the question. Given a positive integer $M$, what is the **minimum sum** for which $\Phi(x)\ge M$? Write

```math
T(x)=\sum_i x_i,\qquad g(M)=\min_{\Phi(x)\ge M}T(x).
```

Increasing any coordinate cannot decrease $\Phi$. Hence $F(t)\ge M$ if and only if $g(M)\le t$. The jump at a total of 4 gives $g(5)=g(6)=4$.

## Does every optimizer have all entries below 2?

Start at $M=1$. Each row gives one vector satisfying $\Phi(x)\ge M$ and $T(x)=g(M)$. We omit zero entries. Substitution verifies feasibility. For minimality, see the [proof for the first 30 targets](03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md).

| $M$ | $g(M)$ | One optimizer | Largest entry |
|---:|---:|---|---:|
| 1 | $2$ | $(1,1)$ | $1$ |
| 2 | $2\sqrt2$ | $(\sqrt2,\sqrt2)$ | $\sqrt2$ |
| 3 | $3$ | $(1,1,1)$ | $1$ |
| 4 | $5/\sqrt2$ | $(2,2,1)/\sqrt2$ | $\sqrt2$ |

**First guess.** For every target $M$, every entry of every optimizer is less than $2$.

We have already seen a counterexample. At $M=5$ the vector $(2,1,1)$ is optimal, and its largest entry is exactly $2$. Even if we weaken the bound to $\le2$, at [M = 11](reader.html#score/11) an optimizer $(3,2,2,1)/\sqrt2$ has an entry $3/\sqrt2>2$.

**Change one quantifier.** For every $M$, can we **choose at least one** optimizer whose entries are all below $2$?

Both counterexamples disappear. At $M=5$ take four copies of $1$, and at $M=11$ take four copies of $\sqrt2$. They give $\Phi=6$ and $\Phi=12$, respectively. Both meet the inequality constraint without increasing the sum.

[Checking through M = 36](04-computations/exact-results-through-381.md) supports this new guess. Then two consecutive targets break it.

| $M$ | Unique optimizer up to permutation and zeros | Largest entry |
|---:|---|---:|
| [37](reader.html#score/37) | $(2,2,2,3/2,3/2,2/3)$ | $2$ |
| [38](reader.html#score/38) | $(6,6,4,3,3,2)/\sqrt6$ | $\sqrt6$ |

At $37$ we might replace “less than $2$” by “at most $2$”. The next target, $38$, immediately refutes the revision. The decisive fact is [uniqueness](03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md). One optimizer with a large coordinate cannot rule out another with smaller entries.

## Does a single square root suffice for each optimizer?

Look again at the vectors above. Even at $M=38$ all entries are rational multiples of $\sqrt6$. In general, write $x_i=q_i\sqrt d$, with $q_i$ nonnegative and rational and $d$ a squarefree positive integer. Rational coordinates correspond to $d=1$.

List the values of $d$ in order of first appearance. Through $M=212$ every optimizer belongs to one of just five square classes.

| Square class $d$ | 1 | 2 | 3 | 6 | 5 |
|---|---:|---:|---:|---:|---:|
| First target $M$ | 1 | 2 | 7 | 8 | 31 |

No new class appears from 32 through 212. Will 7 be next?

Try six copies of $\sqrt2$ and six of $\sqrt5$. Pairs within the two groups contribute $30$ and $75$, and pairs between them contribute $36\lfloor\sqrt{10}\rfloor=108$. This gives exactly $\Phi=213$. Mixed radicals look promising here, but the [actual optimizer](03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md) still uses a single square root.

```math
x=\frac{(15^{[7]},21^{[4]},35)}{\sqrt{105}},
\qquad g(213)=\frac{224}{\sqrt{105}}<6\sqrt2+6\sqrt5.
```

Bracketed superscripts indicate repetition. The next value of $d$ is $105=3\cdot5\cdot7$. Multiply each pair of distinct numerators and divide by $105$. The three products are exactly $3,5,7$.

This also settles the largest-entry question. For every $M$ there is an optimizer whose largest entry is at most $\sqrt{35/3}$. Apply the [bound for exact optimizers](03-unrestricted-dimension/04-structure/smallest-possible-largest-coordinate.md) at the largest integer $m$ satisfying $g(m)=g(M)$. For target $213$ the optimizer is unique and its largest entry is $35/\sqrt{105}=\sqrt{35/3}$, so the constant cannot be reduced.

**Relax the conjecture once more.** Let $d$ be as large as necessary. Require only that all entries in any one optimizer share a common $d$. All 1,453 exact optimizers for the first 380 targets have this property. Here *exact* means that $\Phi(x)=M$ also holds.

This check covers the inequality constraint too. Since $g(380)=20\sqrt2<g(381)$, any optimizer for the first 380 targets satisfies $\Phi(x)\le380$. If $x$ is optimal at $M$ and $\Phi(x)=m\ge M$, then $g(M)\le g(m)\le T(x)=g(M)$. We have already counted it as an exact optimizer at $m$.

What happens if we ask for $1$ more? Twenty copies of $\sqrt2$ give $\Phi=2\binom{20}2=380$. Replace five of them by three copies of $\sqrt5$ and one of $2/\sqrt5$. For each remaining $\sqrt2$, the contribution from its pairs with the replaced entries is still $5\cdot2=3\cdot3+1$. Within the replacement, however, the contribution rises from $2\binom52=20$ to $5\binom32+3\cdot2=21$. We gain exactly $1$.

[This vector with mixed radicals is optimal at M = 381](03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md). Could another optimizer use a single square root? Its sum alone rules that out.

```math
g(381)=15\sqrt2+\frac{17}{\sqrt5},
\qquad g(381)^2=\frac{2539}{5}+102\sqrt{10}\notin\mathbb Q.
```

If every entry were a rational multiple of the same $\sqrt d$, the square of their sum would be rational.

## Can we attain the minimum sum and hit the target exactly?

Yes for the first 381 targets. Keep going, and the answer is still yes for the first 50,000. At [M = 58,324](03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md) the unique optimizer consists of 233 copies of $\sqrt2$ and 6 copies of $\sqrt5$. Substituting gives

```math
\Phi=2\binom{233}2+3\cdot233\cdot6+5\binom62=58\,325.
```

At the minimum sum, $\Phi$ overshoots by exactly $1$. If we impose $\Phi=M$ instead, the infimum of the sum is still $g(M)$ but is no longer attained.

Now the distinction between the two counts matters. Let $N(M)$ count exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and zeros. We just saw that $`N(58\,324)=0`$. In [another example](03-unrestricted-dimension/02-counts-and-inverse-questions/counting-exact-optimizers.md), $g(17)=g(18)=4\sqrt3$ and each target has four exact optimizers. Under the constraint $\Phi\ge17$ there are eight optimizers in all, while $N(17)=4$.

**Prescribe the count instead.** The function $N(M)$ is unbounded. For each $r=1,2,\ldots,53$ we can find a target $M$ with $N(M)=r$. Does every positive integer occur?

| Count $r$ | Targets with $N(M)=r$ |
|---:|---|
| [53](reader.html#inverse/53) | Infinitely many, starting at 906 |
| [54](reader.html#inverse/54) | [None](03-unrestricted-dimension/02-counts-and-inverse-questions/why-54-never-occurs.md) |
| [55](reader.html#inverse/55) | Only 445, 966, and 1,199 |

Change the question slightly. Keep the minimum sum fixed but count only exact optimizers with at most three distinct positive values. At [M = 2,038](reader.html#score/2038), exactly 54 of the 361 qualify. With at most two distinct positive values, the [first occurrence of 54](03-unrestricted-dimension/02-counts-and-inverse-questions/54-with-at-most-two-values.md) is at $`M=1\,360\,159\,208\,100`$.

**Why do counts repeat?** Only two targets have 97 exact optimizers. Their minimum sums are 62 and 64, and $\binom{62}{2}-1859=\binom{64}{2}-1984=32$. Among counts that occur at least twice but only finitely often, [almost all arise from a pair like this](03-unrestricted-dimension/02-counts-and-inverse-questions/why-counts-repeat.md).

**Open conjecture.** If $N(M)=r$ has only finitely many solutions for a fixed positive integer $r$, are there at most three? The row for $55$ shows that $3$ would be sharp. [Known cases and criteria for a counterexample](conjectures-and-results.md)

## What if we shift every product before rounding?

Replace each $\lfloor x_ix_j\rfloor$ by $\lfloor x_ix_j+c\rfloor$, with $0\le c\lt1$. Try to reach **at least 79** with the smallest possible sum. At $c=1/5$ there are exactly three minimizing vectors. They score **79, 80 and 91**.

Move $c$ slightly in either direction and none of the minimizers scores 79. In fact, [only this one positive shift](05-shifted-products/results.md#three-answers-at-the-same-sum) lets a minimizer hit 79 exactly.

[For the shifted problem](05-shifted-products/README.md), we can [find every minimizer for each positive shift below one](05-shifted-products/inverse/all-targets.md). At most 11 vectors can tie at the minimum for any such shift. To recover a minimizer with the highest score, [one integer parameter suffices](05-shifted-products/inverse/by-length.md) in each of 36 families. Given the target and the shift, that parameter is simply the number of positive entries.

To list the three vectors, run this command from the repository root with Python 3.11 or later.

~~~sh
python -B -X utf8 05-shifted-products/inverse/inverse.py 79 1/5 --ties
~~~

For the original problem, [six rows and three columns](05-shifted-products/forward/six-rows.md) now give both the maximum at a fixed total and the minimum total at a fixed target. For rational $c$ and rational $t^2$, the shifted maximum takes at most [six integer square roots](05-shifted-products/forward/six-roots.md).

A different surprise occurs when the shift varies. Let $\tau_1(M)$ be the first shift at which the winning label changes. Starting at $M=67$, list the targets satisfying $M\tau_1(M)\le1/8$. The first 242 contain no run of three consecutive integers. Then comes [a run whose length has 703 digits](05-shifted-products/inverse/sharp/critical.md).

## What if we multiply three coordinates at a time?

Allow any finite number of nonnegative coordinates with sum $t$. Add the floors of the products over all triples of distinct indices. Which maxima occur just before $t=5$?

| $t$ | 4.95 | 4.99999 | 5 |
|---|---:|---:|---:|
| Maximum over all lengths | 6 | 7 | 10 |

The maximum skips 8 and 9. The [first jumps](06-higher-products/README.md) have a formula for **every order**. For sufficiently large totals, [at most six branches](06-higher-products/higher-orders.md) give the maximum and an optimizer. One sequence of thresholds first appears at order **360**.

How large is sufficiently large? At order 1,000 and total $5600/3$, [a different construction](06-higher-products/linear.md) beats the table by more than 4.6%. The [finite algorithm](06-higher-products/higher-orders.md) covers the remaining range in principle. The [calculator](06-higher-products/reproduce.md) distinguishes exact answers from lower bounds.

### Further reading

[PDF introduction](floor-product-sums.pdf) · [Offline reader and calculator](reader.html) · [Guide to the proofs](03-unrestricted-dimension/proofs/README.md) · [Reproduce the examples](lab/README.md)

| Topic | Questions and results |
|---|---|
| [01 Bounds](01-bounds/bounds-in-unrestricted-dimension.md) | [Bounds and equality in fixed dimension](01-bounds/upper-bounds-and-equality.md), asymptotics for $g(M)$ in unrestricted dimension, and error estimates. |
| [02 Fixed dimension](02-fixed-dimension/when-dimension-matters.md) | When does a cap on dimension change the optimum? You can independently verify [M = 357 in dimension five](02-fixed-dimension/dimensions-5-to-7.md). In dimension seven, [infinitely many pairs of adjacent targets satisfy g₇(21m−1) = g₇(21m)](02-fixed-dimension/adjacent-equalities-in-dimension-7.md). |
| [03 Unrestricted dimension](03-unrestricted-dimension/README.md) | The [general formula](03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md) computes $g(M)$ by comparing 52 families of constructions, with one extra case at $M=213$. [Attainment](03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md) and [counting](03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) determine whether $N(M)$ vanishes and give its value. |
| [04 Computations](04-computations/corrections-through-one-trillion.md) | [Exact results for the first 381 targets](04-computations/exact-results-through-381.md) and statistics for $M\le10^{12}$. The original candidate table overestimated $g(M)$ at 1,141 targets. |
| [05 Shifted products](05-shifted-products/README.md) | [Maximum at a fixed sum](05-shifted-products/forward/README.md), [minimum at a fixed target](05-shifted-products/inverse/README.md), [proof guide](05-shifted-products/proofs.md) and [offline reader](05-shifted-products/reader.html). |
| [06 Higher products](06-higher-products/README.md) | [Waiting times](06-higher-products/gaps.md), [integer layers](06-higher-products/stars.md), [probability](06-higher-products/probability.md), [deductions](06-higher-products/deductions.md), [proof guide](06-higher-products/proof-guide.md) and [offline reader](06-higher-products/reader.html). |

### Verification

**AI contributed to the research and writing of this draft. It has not undergone external peer review.** The [proof guide](03-unrestricted-dimension/proofs/README.md) separates constructions, lower bounds, and the classification of all optimizers. It identifies the computer-assisted steps. The [results index](conjectures-and-results.md) starts with open questions and conjectures, followed by proofs, finite checks, conditional results, and counterexamples.

After extracting the reading package, open `reader.html` to compute $g(M)$ and $N(M)$ offline, find targets with a given count, or filter results by status.

From the project root, run the following commands with Python 3.11 or later. The example tests use only the standard library and do not require the historical data.

~~~sh
cd lab
python -B -X utf8 -m unittest -v tests.test_highlights
~~~

An `OK` result means the selected examples agree with the expected values. See [reproduction and maintenance](lab/README.md) for further checks and [historical data](lab/historical-data.md) for the inputs used by earlier enumerations.

---

## 中文导读

设 $n\ge2$，$`x_1,\ldots,x_n`$ 是非负实数，且 $x_1+\cdots+x_n=t$。**固定总和 $t$，试估计两两乘积分别向下取整后的和。它的最大值是多少？哪些向量能取到这个最大值？**

```math
\Phi(x)=\sum_{1\le i \lt j\le n}\lfloor x_i x_j\rfloor.
```

记这个最大值为 $F_n(t)$。先不取整。由 $\sum_i x_i^2\ge t^2/n$ 得

```math
\sum_{i \lt j}x_ix_j=\frac{t^2-\sum_i x_i^2}{2}
\le\frac{n-1}{2n}t^2.
```

等号在 $x_1=\cdots=x_n=t/n$ 时成立。逐项取整后，这个向量还最优吗？

先取 $t=4$。最后一列是把上式右端向下取整得到的上界。

| 项数 $n$ | 等分向量 | $\Phi$ | 整数上界 |
|---:|---|---:|---:|
| 2 | $(2,2)$ | 4 | 4 |
| 3 | $(4/3,4/3,4/3)$ | 3 | 5 |
| 4 | $(1,1,1,1)$ | 6 | 6 |

两项和四项时，等分已经最优。三项时，能否把表中的 $3$ 提高到 $5$？

### 三项之和为 4，怎样达到上界？

取 $(2,1,1)$ 即可。三个乘积都是整数，故 $\Phi=2+2+1=5$。相比之下，等分时每个乘积都是 $16/9$，取整后只剩 $1$。

把一个坐标从 $4/3$ 提高到 $2$，另两个降到 $1$，**未取整的和从 $16/3$ 减到 $5$，取整后的和反而从 $3$ 增到 $5$。** 这次偏离平均值只让乘积和少了 $1/3$，却消除了 $7/3$ 的取整损失。[一个恒等式](00-problem-and-methods.md)把这两种影响分开。

现在允许项数为任意有限值，记最大值为 $F(t)$。[合并引理](00-problem-and-methods.md)说明，$`t=4`$ 时只需考虑至多四个正项，故 $F(4)=6$。同一个引理还能证明，$`t<4`$ 时 $F(t)\le4$。取 $(2,2,1)/\sqrt2$，总和小于 $4$ 且 $\Phi=4$。所以 $F$ 在 $t=4$ 处从 $4$ 跳到了 $6$。

要研究这些跳跃，可以反过来问。给定正整数 $M$，使 $\Phi(x)\ge M$ 的**最小和**是多少？记

```math
T(x)=\sum_i x_i,\qquad g(M)=\min_{\Phi(x)\ge M}T(x).
```

增大任一坐标都不会使 $\Phi$ 减小，因此 $F(t)\ge M$ 当且仅当 $g(M)\le t$。上面的跳跃等价于 $g(5)=g(6)=4$。

### 最优解的每一项都小于 2 吗？

从 $M=1$ 开始算。每行先给出一个满足 $\Phi(x)\ge M$ 且 $T(x)=g(M)$ 的向量。表中省略零项。代入可核对构造，最小性另见[前 30 个目标的证明](03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md)。

| $M$ | $g(M)$ | 一个最优解 | 最大项 |
|---:|---:|---|---:|
| 1 | $2$ | $(1,1)$ | $1$ |
| 2 | $2\sqrt2$ | $(\sqrt2,\sqrt2)$ | $\sqrt2$ |
| 3 | $3$ | $(1,1,1)$ | $1$ |
| 4 | $5/\sqrt2$ | $(2,2,1)/\sqrt2$ | $\sqrt2$ |

**第一个猜想。** 对每个目标值 $M$，每个最优解的各项都小于 $2$。

其实反例已经出现过了。$`M=5`$ 时，$`(2,1,1)`$ 是最优解，最大项恰好为 $2$。即使把严格不等号放宽到 $\le2$，[M = 11](reader.html#score/11) 的最优解 $(3,2,2,1)/\sqrt2$ 仍有一项 $3/\sqrt2>2$。

**换一个量词。** 对每个 $M$，能否**选出一个**各项都小于 $2$ 的最优解？

前两个反例都消失了。$`M=5`$ 可以选四个 $1$，$`M=11`$ 可以选四个 $\sqrt2$。它们分别使 $\Phi=6$ 和 $\Phi=12$，仍满足原来的不等式约束，且总和没有增加。

[逐项核对到 M = 36](04-computations/exact-results-through-381.md)，这个猜想一直成立。随后出现了两个连续的反例。

| $M$ | 唯一最优解，忽略排列与补零 | 最大项 |
|---:|---|---:|
| [37](reader.html#score/37) | $(2,2,2,3/2,3/2,2/3)$ | $2$ |
| [38](reader.html#score/38) | $(6,6,4,3,3,2)/\sqrt6$ | $\sqrt6$ |

$37$ 迫使我们把“小于 $2$”放宽为“不超过 $2$”。紧接着，$`38`$ 就推翻了新猜想。这里的关键是[唯一性](03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md)。仅仅列出一个含有大坐标的解，还不能排除另一个更均匀的解。

### 每个最优解只需要一种根号吗？

再看表中的向量。哪怕是 $M=38$，各项仍是同一个 $\sqrt6$ 的有理倍数。把这种性质写成 $x_i=q_i\sqrt d$，其中 $q_i$ 为非负有理数，$`d`$ 为平方自由正整数。有理坐标对应 $d=1$。

按 $d$ 第一次出现的顺序列表，检查到 $M=212$，所有最优解都落在下面五类中。

| 平方类 $d$ | 1 | 2 | 3 | 6 | 5 |
|---|---:|---:|---:|---:|---:|
| 首次出现的 $M$ | 1 | 2 | 7 | 8 | 31 |

从 32 到 212，一直没有新的一类。下一个会是 7 吗？

试取六个 $\sqrt2$ 和六个 $\sqrt5$。两组内部的贡献分别是 $30$ 和 $75$，组间的贡献是 $36\lfloor\sqrt{10}\rfloor=108$，正好有 $\Phi=213$。这似乎是一个需要混用两种根号的例子。可是[真正的最优解](03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)仍然只用一种。

```math
x=\frac{(15^{[7]},21^{[4]},35)}{\sqrt{105}},
\qquad g(213)=\frac{224}{\sqrt{105}}<6\sqrt2+6\sqrt5.
```

方括号表示重复次数。新出现的 $d$ 竟是 $105=3\cdot5\cdot7$。不妨核对一下，三种不同分子两两相乘再除以 $105$，恰好得到 $3,5,7$。

这也是最大项问题的答案。对每个 $M$，总能选到一个最大项不超过 $\sqrt{35/3}$ 的最优解。要看这一点，可在满足 $g(m)=g(M)$ 的最大整数 $m$ 处使用[精确最优解的上界](03-unrestricted-dimension/04-structure/smallest-possible-largest-coordinate.md)。而 $213$ 的最优解唯一，最大项恰为 $35/\sqrt{105}=\sqrt{35/3}$，所以这个常数不能再小。

**再放宽一次。** 不限制 $d$ 有多大，只要求同一个解的所有坐标共用一个 $d$。前 380 个目标的 1,453 个精确最优解都符合这个猜想。所谓精确，是指还满足 $\Phi(x)=M$。

这也涵盖了不等式约束下的所有最优解。因为 $g(380)=20\sqrt2<g(381)$，前 380 个目标的最优解都满足 $\Phi(x)\le380$。若 $x$ 在目标 $M$ 处最优且 $\Phi(x)=m\ge M$，则 $g(M)\le g(m)\le T(x)=g(M)$，所以它已经计入目标 $m$ 的精确最优解。

再多要求 $1$ 会怎样？取二十个 $\sqrt2$，有 $\Phi=2\binom{20}2=380$。把其中五个换成三个 $\sqrt5$ 和一个 $2/\sqrt5$。对每个保留的 $\sqrt2$，与替换部分的乘积取整后之和仍是 $5\cdot2=3\cdot3+1$。替换部分内部的贡献却从 $2\binom52=20$ 变成 $5\binom32+3\cdot2=21$。恰好多了 $1$。

[这个混合根式向量在 M = 381 时最优](03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md)。能否另找一个只用一种根号的最优解？只看总和就能排除这种可能。

```math
g(381)=15\sqrt2+\frac{17}{\sqrt5},
\qquad g(381)^2=\frac{2539}{5}+102\sqrt{10}\notin\mathbb Q.
```

若所有坐标都是同一个 $\sqrt d$ 的有理倍数，总和的平方必为有理数，矛盾。

### 能取到最小和，就能同时取到等号吗？

前 381 个目标都可以。继续计算，前五万个目标也都可以。直到 [M = 58,324](03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md)，唯一的最优解由 233 个 $\sqrt2$ 和 6 个 $\sqrt5$ 组成，代入得到

```math
\Phi=2\binom{233}2+3\cdot233\cdot6+5\binom62=58\,325.
```

在这个最小和下，$`\Phi`$ 偏偏多了 $1$。若将约束改为 $\Phi=M$，总和的下确界仍是 $g(M)$，却无法取到。

这才需要认真区分两种计数。令 $N(M)$ 表示满足 $T(x)=g(M)$ 且 $\Phi(x)=M$ 的精确最优解数，忽略排列和补零。刚才的例子说明 $`N(58\,324)=0`$。[另一个例子](03-unrestricted-dimension/02-counts-and-inverse-questions/counting-exact-optimizers.md)中，$`g(17)=g(18)=4\sqrt3`$，两个目标各有四个精确最优解。约束 $\Phi\ge17$ 下共有八个最优解，而 $N(17)=4$。

**反过来指定解数。** $N(M)$ 没有上界。对 $r=1,2,\ldots,53$，都能找到 $M$ 使 $N(M)=r$。是否每个正整数都能这样出现？

| 指定的解数 $r$ | 满足 $N(M)=r$ 的目标值 |
|---:|---|
| [53](reader.html#inverse/53) | 有无穷多个，最小为 906 |
| [54](reader.html#inverse/54) | [不存在](03-unrestricted-dimension/02-counts-and-inverse-questions/why-54-never-occurs.md) |
| [55](reader.html#inverse/55) | 仅有 445、966、1,199 |

最后把问题改一点。仍取相同的最小和，只数至多含三种不同正值的精确最优解。[M = 2,038](reader.html#score/2038) 时，361 个解中恰有 54 个符合。若至多允许两种正值，[第一次恰有 54 个解](03-unrestricted-dimension/02-counts-and-inverse-questions/54-with-at-most-two-values.md)则要到 $`M=1\,360\,159\,208\,100`$。

**为什么不同目标会有相同的解数？** 恰有 97 个精确最优解的目标只有两个。它们的最小和分别为 62 和 64，恰好满足 $\binom{62}{2}-1859=\binom{64}{2}-1984=32$。把所有至少出现两次、又只出现有限次的解数从小到大排列，[由这样一对目标产生的解数所占的比例趋于 100%](03-unrestricted-dimension/02-counts-and-inverse-questions/why-counts-repeat.md)。

**一个仍然开放的猜想。** 若方程 $N(M)=r$ 对固定的正整数 $r$ 只有有限多个解，它是否至多有三个解？上表中的 $55$ 表明，如果猜想成立，常数 $3$ 不能再小。[已知范围与反例的条件](conjectures-and-results.md)

### 如果在每次取整前加上同一个数呢？

把 $\lfloor x_ix_j\rfloor$ 换成 $\lfloor x_ix_j+c\rfloor$，其中 $0\le c\lt1$。要使结果**至少为 79**，总和最小能是多少？当 $c=1/5$ 时，恰有三组最优解，得分分别是 **79、80 和 91**。

把 $c$ 稍微调大或调小，恰好得到 79 的那组解就消失了。事实上，在所有 $0\lt c\lt1$ 中，[只有这一个平移量](05-shifted-products/results.md#three-answers-at-the-same-sum)能让最优解恰好得到 79。

[平移问题](05-shifted-products/README.md#中文)给出了正平移时[求全部最优解的公式](05-shifted-products/inverse/all-targets.md)。正平移时，最优解至多有 11 组。如果只想求一组在最小总和下得分最高的解，给定目标和平移量后，[36 族构造都能用同一个整数参数表示](05-shifted-products/inverse/by-length.md)，这个参数就是正坐标的个数。

在项目根目录运行下面的命令，可以列出这三组解。更多算例见[复算说明](05-shifted-products/reproduce.md)。

~~~sh
python -B -X utf8 05-shifted-products/inverse/inverse.py 79 1/5 --ties
~~~

回到原题，[六行三列的表](05-shifted-products/forward/six-rows.md)就能同时求出固定总和时的最大值、固定目标时的最小总和。如果 $c$ 和 $t^2$ 都是有理数，求平移后的最大值至多需要[六次整数开方](05-shifted-products/forward/six-roots.md)。

平移量变化时还有一个意外。记 $\tau_1(M)$ 为最优类型第一次改变时的平移量。从 $M=67$ 开始找满足 $M\tau_1(M)\le1/8$ 的目标。前 242 个里连三个连续整数都找不到。紧接着就出现一段连续整数，[这段的长度有 703 位](05-shifted-products/inverse/sharp/critical.md)。

### 如果每次乘三个数呢？

设非负实数的总和为 $t$，项数任意。把每三个不同下标对应的乘积分别向下取整，再求和。总和快到 5 时，最大值是多少？

| $t$ | 4.95 | 4.99999 | 5 |
|---|---:|---:|---:|
| 项数不限时的最大值 | 6 | 7 | 10 |

最大值直接跳过了 8 和 9。[最初几个跳点](06-higher-products/zh/proofs/finite.md)的公式对**任意阶**都成立。总和充分大时，只需[比较至多六支](06-higher-products/zh/proofs/all_orders.md)，就能求出最大值和一组最优解。其中一列门槛直到**第 360 阶**才出现。

多大才算充分大？取第 1,000 阶，总和为 $5600/3$，[另一组构造](06-higher-products/zh/proofs/dense_order.md)能比这张表多得 4.6% 以上。[有限算法](06-higher-products/zh/proofs/finite.md)在理论上覆盖中间区间，[现有程序](06-higher-products/zh/verification.md)会区分精确值和构造下界。

#### 继续阅读

[数学导读 PDF](floor-product-sums.pdf) · [离线阅读与查询](reader.html) · [证明路线](03-unrestricted-dimension/proofs/README.md) · [复核算例](lab/README.md)

| 方向 | 主要内容 |
|---|---|
| [01　界的估计](01-bounds/bounds-in-unrestricted-dimension.md) | [固定维数下的界与取等条件](01-bounds/upper-bounds-and-equality.md)，以及不限维数时 $g(M)$ 的渐近估计和误差。 |
| [02　限制维数](02-fixed-dimension/when-dimension-matters.md) | 限制项数从何时开始改变极值？例如[五维的 M = 357](02-fixed-dimension/dimensions-5-to-7.md) 可独立复算。七维有[无穷多对相邻目标满足 g₇(21m−1) = g₇(21m)](02-fixed-dimension/adjacent-equalities-in-dimension-7.md)。 |
| [03　不限维数](03-unrestricted-dimension/README.md) | [统一公式](03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)将 $g(M)$ 的计算化为比较 52 类构造，另计 $M=213$ 的特例。[等式可行性](03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md)与[计数公式](03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md)分别回答 $N(M)$ 是否为零、具体是多少。 |
| [04　大计算表与发现](04-computations/corrections-through-one-trillion.md) | [前 381 个目标值的精确结果](04-computations/exact-results-through-381.md)与 $M\le10^{12}$ 的统计。旧候选表在 1,141 个目标值上高估了 $g(M)$。 |
| [05　取整前平移](05-shifted-products/README.md#中文) | [固定总和求最大值](05-shifted-products/forward/README.md)、[固定目标求最小和](05-shifted-products/inverse/README.md#中文)、[证明目录](05-shifted-products/proofs.md)与[离线阅读版](05-shifted-products/reader.html)。 |
| [06　任意阶乘积](06-higher-products/zh/README.md) | [最长等待](06-higher-products/zh/proofs/gaps.md)、[整数前的台阶](06-higher-products/zh/proofs/star_fixed.md)、[概率极值](06-higher-products/zh/proofs/iid_small.md)、[扣减问题](06-higher-products/zh/shift.md)、[中文证明目录](06-higher-products/zh/guide.md)与[离线读本](06-higher-products/reader.html)。 |

#### 如何复核

**本文为 AI 参与研究与写作的研究稿，尚未经过外部同行复核。** [证明路线](03-unrestricted-dimension/proofs/README.md)区分构造、下界证明和全部最优解的分类，标出计算机辅助的步骤。[进展表](conjectures-and-results.md)先列未解问题和猜想，再给出已证结论、有限验证、条件结果与反例。

解压阅读包后，打开 `reader.html` 可离线查询 $g(M)$、$`N(M)`$，按解数反查目标值，或按研究状态筛选条目。

使用 Python 3.11 或更新版本，在项目根目录依次运行以下两行。样例测试只依赖标准库，无需历史大表。

~~~sh
cd lab
python -B -X utf8 -m unittest -v tests.test_highlights
~~~

输出 `OK` 表示选定算例与预期相符。完整复核步骤见[复算与维护](lab/README.md)，早期枚举所需的材料见[历史数据说明](lab/historical-data.md)。
