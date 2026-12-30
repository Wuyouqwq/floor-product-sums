# Extremal sums of floored pairwise products

English · [简体中文](#中文导读) · [Shifted products / 取整前平移](../05-shifted-products/README.md) · [Higher products / 任意阶乘积](../06-higher-products/README.md)

Let $x_1,\ldots,x_n$ be nonnegative real numbers, with $n\ge2$ and $\sum_i x_i=t$. **For a fixed sum $t$, how large can the following expression be?**

```math
\Phi(x)=\sum_{1\le i \lt j\le n}\lfloor x_i x_j\rfloor.
```

Which vectors attain the maximum?

Before rounding, $\sum_{i<j}x_ix_j=(t^2-\sum_i x_i^2)/2$ is largest when all the coordinates are equal. Does that still work if we round each product down separately?

## Start with a sum of 4

Rounding down the maximum of the unrounded sum gives the upper bound $\lfloor (n-1)t^2/(2n)\rfloor$.

| Terms | Equal coordinates | $\Phi$ | Upper bound |
|---:|---|---:|---:|
| 2 | $(2,2)$ | 4 | 4 |
| 3 | $(4/3,4/3,4/3)$ | 3 | 5 |
| 4 | $(1,1,1,1)$ | 6 | 6 |

With two or four terms, equality already holds. **With three, can you raise 3 to 5?**

<details>
<summary>Try making all three products integers</summary>

Take $(2,1,1)$. The products are $2,2,1$. Their sum drops from $16/3$ to $5$, yet the sum of their floors rises from $3$ to $5$. Moving away from the mean reduces the unrounded sum by only $1/3$ and eliminates a rounding loss of $7/3$.

Even with arbitrarily many terms, every sum below $4$ gives $\Phi\le4$. At a sum of $4$ the maximum jumps straight to $6$. [Why is it enough to consider at most four positive terms?](../00-problem-and-methods.md)

</details>

## Reverse the question. What is the least sum needed to reach a target?

Allow any finite number of nonnegative real coordinates. For a positive integer $M$, let $g(M)=\min_{\Phi(x)\ge M}\sum_i x_i$. We call a feasible vector attaining this minimum an **optimizer**. We ignore permutations and zero entries.

| $M$ | $g(M)$ | One optimizer | Largest entry |
|---:|---:|---|---:|
| 1 | $2$ | $(1,1)$ | $1$ |
| 2 | $2\sqrt2$ | $(\sqrt2,\sqrt2)$ | $\sqrt2$ |
| 3 | $3$ | $(1,1,1)$ | $1$ |
| 4 | $5/\sqrt2$ | $(2,2,1)/\sqrt2$ | $\sqrt2$ |

<details>
<summary>First guess · Every optimizer has all entries below 2</summary>

We have already seen a counterexample. The vector $(2,1,1)$ gives $\Phi=5$ and its sum is precisely $g(5)=4$. What if we allow equality? At $M=11$, an optimizer $(3,2,2,1)/\sqrt2$ has an entry $3/\sqrt2>2$.

Both targets admit another choice. Four copies of $1$ give $\Phi=6$, and four copies of $\sqrt2$ give $\Phi=12$. Their sums are still $g(5)$ and $g(11)$, respectively. [Proof of minimality for the first 30 targets](../03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md)

</details>

<details>
<summary>Change one quantifier · Can we always choose at least one optimizer with all entries below 2?</summary>

Yes, through $M=36$. Now compute two more rows.

| $M$ | Unique optimizer | Largest entry |
|---:|---|---:|
| 37 | $(2,2,2,3/2,3/2,2/3)$ | $2$ |
| 38 | $(6,6,4,3,3,2)/\sqrt6$ | $\sqrt6$ |

At $37$ we might replace “below” by “at most”. The very next target, $38$, rules that out too. One example refutes “every”. To refute “at least one”, we must [rule out every optimizer satisfying the proposed bound](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md).

</details>

<details>
<summary>Second guess · In each optimizer, all entries are rational multiples of a single square root</summary>

Write $x_i=q_i\sqrt d$ with $q_i$ nonnegative and rational and $d$ a squarefree positive integer. For the first 212 targets, the only possibilities are $d=1,2,3,5,6$.

At $213$, six copies of $\sqrt2$ and six of $\sqrt5$ give exactly $\Phi=213$. Have we found a counterexample with mixed radicals? Almost. The unique optimizer has seven numerators equal to $15$, four equal to $21$, and one equal to $35$, all over $\sqrt{105}$. Its sum is smaller, since $224/\sqrt{105}<6\sqrt2+6\sqrt5$.

The conjecture holds through $380$. But [the next target](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md) has minimum sum $g(381)=15\sqrt2+\frac{17}{\sqrt5}$. Squaring gives $g(381)^2=\frac{2539}{5}+102\sqrt{10}\notin\mathbb Q$.

If all entries were of the form $q_i\sqrt d$, the square of their sum would be rational. The value of the minimum alone rules out every optimizer of this form.

</details>

## How many optimizers hit the target exactly?

Write $N(M)$ for the number of **exact optimizers**, those with $\sum_i x_i=g(M)$ and $\Phi(x)=M$.

<details>
<summary>The first 50,000 targets all have exact optimizers. Does every target have one?</summary>

The [first counterexample](../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md) is $`58\,324`$. Its unique optimizer consists of $233$ copies of $\sqrt2$ and $6$ copies of $\sqrt5$. Substitution gives $`2\binom{233}{2}+3\cdot233\cdot6+5\binom{6}{2}=58\,325`$. It overshoots by just $1$, leaving $`N(58\,324)=0`$.

</details>

<details>
<summary>The counts are unbounded and include every integer from 1 to 53. Do they include every positive integer?</summary>

The count $53$ occurs infinitely often. [The count 54 never occurs](../03-unrestricted-dimension/02-counts-and-inverse-questions/why-54-never-occurs.md). The count $55$ occurs at just three targets, $445$, $966$, and $`1\,199`$.

Keep the minimum sum fixed and count only exact optimizers with at most three distinct positive values. Now $54$ does occur. At $`M=2\,038`$ there are $361$ exact optimizers, of which exactly $54$ qualify. With at most two distinct positive values, the [first such target](../03-unrestricted-dimension/02-counts-and-inverse-questions/54-with-at-most-two-values.md) is $`1\,360\,159\,208\,100`$.

To check $`M=2\,038`$, run this from the repository root with Python 3.11 or later. It uses only the standard library.

~~~sh
python -B -X utf8 lab/math_ai/theory/prices.py 2038 --three --count
~~~

Expect $g=65$, $K_3=54$, and $N=361$. The command checks one target. Ruling out a count for every target takes the classification argument linked above.

</details>

**Why do counts repeat?** Only two targets have 97 exact optimizers. Their minimum sums are 62 and 64, and $\binom{62}{2}-1859=\binom{64}{2}-1984=32$. Among counts that occur at least twice but only finitely often, [almost all arise from a pair like this](../03-unrestricted-dimension/02-counts-and-inverse-questions/why-counts-repeat.md).

**Open question.** If a positive integer $r$ occurs only finitely often as a count, can $N(M)=r$ hold for more than three targets? [Known results and what a counterexample would require](../conjectures-and-results.md)

## What if we shift every product before rounding?

Replace each $\lfloor x_ix_j\rfloor$ by $\lfloor x_ix_j+c\rfloor$, with $0\le c\lt1$. Try to reach **at least 79** with the smallest possible sum. At $c=1/5$ there are exactly three minimizing vectors. They score **79, 80 and 91**.

Move $c$ slightly in either direction and none of the minimizers scores 79. In fact, [only this one positive shift](../05-shifted-products/results.md#three-answers-at-the-same-sum) lets a minimizer hit 79 exactly.

[For the shifted problem](../05-shifted-products/README.md), we can [find every minimizer for each positive shift below one](../05-shifted-products/inverse/all-targets.md). To recover a minimizer with the highest score, [one integer parameter suffices](../05-shifted-products/inverse/by-length.md) in each of 36 families. Given the target and the shift, that parameter is simply the number of positive entries.

For the original problem, [six rows and three columns](../05-shifted-products/forward/six-rows.md) now give both the maximum at a fixed total and the minimum total at a fixed target. For rational $c$ and rational $t^2$, the shifted maximum takes at most [six integer square roots](../05-shifted-products/forward/six-roots.md).

## What if we multiply three coordinates at a time?

Allow any finite number of nonnegative coordinates with sum $t$. Add the floors of the products over all triples of distinct indices. Which maxima occur just before $t=5$?

| $t$ | 4.95 | 4.99999 | 5 |
|---|---:|---:|---:|
| Maximum over all lengths | 6 | 7 | 10 |

The maximum skips 8 and 9. The [first jumps](../06-higher-products/README.md) have a formula for **every order**. For sufficiently large totals, [at most six branches](../06-higher-products/higher-orders.md) give the maximum and an optimizer. One sequence of thresholds first appears at order **360**.

How large is sufficiently large? At order 1,000 and total $5600/3$, [a different construction](../06-higher-products/linear.md) beats the table by more than 4.6%. The [finite algorithm](../06-higher-products/higher-orders.md) covers the remaining range in principle. The [calculator](../06-higher-products/reproduce.md) distinguishes exact answers from lower bounds.

[Full introduction](../README.md) · [Ten-page PDF](../floor-product-sums.pdf) · [Minimum-sum formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md) · [Guide to the proofs](../03-unrestricted-dimension/proofs/README.md) · [Corrections to the large table](../04-computations/corrections-through-one-trillion.md) · [Reproducing the calculations](../lab/README.md)

> This research draft has not undergone external peer review. AI contributed to the research, computation, and writing. We welcome specific proof objections, counterexamples, and references.

---

## 中文导读

设 $x_1,\ldots,x_n$ 是非负实数，$`n\ge2`$，且 $\sum_i x_i=t$。**固定总和 $t$，试估计**

```math
\Phi(x)=\sum_{1\le i \lt j\le n}\lfloor x_i x_j\rfloor.
```

最大值是多少？哪些向量能取到它？

去掉取整符号，$`\sum_{i<j}x_ix_j=(t^2-\sum_i x_i^2)/2`$ 在各项相等时最大。逐项取整以后呢？

### 先取总和为 4

将未取整的最大值再向下取整，得到上界 $\lfloor (n-1)t^2/(2n)\rfloor$。

| 项数 | 各项相等时的向量 | $\Phi$ | 整数上界 |
|---:|---|---:|---:|
| 2 | $(2,2)$ | 4 | 4 |
| 3 | $(4/3,4/3,4/3)$ | 3 | 5 |
| 4 | $(1,1,1,1)$ | 6 | 6 |

两项和四项时已经取到上界。**三项时，能把 3 提高到 5 吗？**

<details>
<summary>试着让三个乘积都取整数</summary>

取 $(2,1,1)$，三个乘积为 $2,2,1$。未取整的和从 $16/3$ 降到 $5$，逐项取整后的和却从 $3$ 升到 $5$。偏离平均值只损失 $1/3$，却消除了 $7/3$ 的取整损失。

即使允许任意有限个正项，总和小于 $4$ 时仍有 $\Phi\le4$，而总和达到 $4$ 时最大值直接跳到了 $6$。[为什么只需考虑至多四个正项？](../00-problem-and-methods.md)

</details>

### 反过来，给定目标值，最小和是多少？

现在允许任意有限个非负实数。给定正整数 $M$，记 $g(M)=\min_{\Phi(x)\ge M}\sum_i x_i$。达到最小和的可行向量称为最优解，忽略排列和补零。

| $M$ | $g(M)$ | 一个最优解 | 最大项 |
|---:|---:|---|---:|
| 1 | $2$ | $(1,1)$ | $1$ |
| 2 | $2\sqrt2$ | $(\sqrt2,\sqrt2)$ | $\sqrt2$ |
| 3 | $3$ | $(1,1,1)$ | $1$ |
| 4 | $5/\sqrt2$ | $(2,2,1)/\sqrt2$ | $\sqrt2$ |

<details>
<summary>猜想一　每个最优解的最大项都小于 2</summary>

刚才的 $(2,1,1)$ 就是反例。它满足 $\Phi=5$，总和正是 $g(5)=4$。若改成“不超过 2”，$`M=11`$ 时又有最优解 $(3,2,2,1)/\sqrt2$，其中 $3/\sqrt2>2$。

但这两个目标都能另选一个解。四个 $1$ 给出 $\Phi=6$，四个 $\sqrt2$ 给出 $\Phi=12$，总和分别仍为 $g(5)$ 和 $g(11)$。[前 30 个目标的最小性证明](../03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md)

</details>

<details>
<summary>换一个量词　每次至少能选出一个各项都小于 2 的最优解</summary>

一直到 $M=36$ 都可以。再往下算两行。

| $M$ | 唯一最优解 | 最大项 |
|---:|---|---:|
| 37 | $(2,2,2,3/2,3/2,2/3)$ | $2$ |
| 38 | $(6,6,4,3,3,2)/\sqrt6$ | $\sqrt6$ |

$37$ 让我们把“小于”改成“不超过”，$`38`$ 随即推翻了这个修正。否定“每个”只需举出一个解，否定“至少一个”需要[排除其余所有可能](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md)。

</details>

<details>
<summary>猜想二　一个最优解的各项总是同一个平方根的有理倍数</summary>

写成 $x_i=q_i\sqrt d$，其中 $q_i$ 为非负有理数，$`d`$ 是平方自由正整数。前 212 个目标只出现过 $d=1,2,3,5,6$。

到 $213$，六个 $\sqrt2$ 和六个 $\sqrt5$ 恰好给出 $\Phi=213$。这个混合根式向量会打破猜想吗？还差一点。唯一最优解的分子是七个 $15$、四个 $21$ 和一个 $35$，公分母是 $\sqrt{105}$，总和 $224/\sqrt{105}<6\sqrt2+6\sqrt5$。

直到 $380$，猜想依然成立。可是[下一个目标](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md)的最小和为 $g(381)=15\sqrt2+\frac{17}{\sqrt5}$。平方后得到 $g(381)^2=\frac{2539}{5}+102\sqrt{10}\notin\mathbb Q$。

若各项都能写成 $q_i\sqrt d$，总和的平方必为有理数。这个反例排除了所有只用一种根号的最优解。

</details>

### 最后数一数，有多少个最优解恰好达到目标？

记 $N(M)$ 为满足 $\sum_i x_i=g(M)$ 且 $\Phi(x)=M$ 的**精确最优解数**。

<details>
<summary>前五万个目标都有精确最优解。以后也总有吗？</summary>

[首个反例](../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md)是 $`58\,324`$。唯一最优解由 $233$ 个 $\sqrt2$ 和 $6$ 个 $\sqrt5$ 组成。代入得到 $`2\binom{233}{2}+3\cdot233\cdot6+5\binom{6}{2}=58\,325`$。只多了 $1$，却有 $`N(58\,324)=0`$。

</details>

<details>
<summary>解数没有上界，1 到 53 又都出现过。每个正整数都能出现吗？</summary>

$53$ 出现无穷多次。[54 一次也不出现](../03-unrestricted-dimension/02-counts-and-inverse-questions/why-54-never-occurs.md)。$`55`$ 只出现在 $445$、$`966`$、$`1\,199`$ 这三个目标。

仍在相同的最小和下，只数至多含三种不同正值的精确最优解，$`54`$ 却出现了。$`M=2\,038`$ 时，共有 $361$ 个精确最优解，其中恰有 $54$ 个符合。若至多允许两种正值，[首例](../03-unrestricted-dimension/02-counts-and-inverse-questions/54-with-at-most-two-values.md)要到 $`1\,360\,159\,208\,100`$。

在仓库根目录用 Python 3.11 或更新版本复算 $`M=2\,038`$，只需标准库。

~~~sh
python -B -X utf8 lab/math_ai/theory/prices.py 2038 --three --count
~~~

应得到 $g=65$、$`K_3=54`$、$`N=361`$。这条命令核对单个目标。排除所有目标仍需上面的分类证明。

</details>

**为什么不同目标会有相同的解数？** 恰有 97 个精确最优解的目标只有两个。它们的最小和分别为 62 和 64，恰好满足 $\binom{62}{2}-1859=\binom{64}{2}-1984=32$。把所有至少出现两次、又只出现有限次的解数从小到大排列，[由这样一对目标产生的解数所占的比例趋于 100%](../03-unrestricted-dimension/02-counts-and-inverse-questions/why-counts-repeat.md)。

**一个未解问题**　若某个正整数 $r$ 只在有限多个目标上满足 $N(M)=r$，这样的目标是否至多有三个？[已知结果和反例需要满足的条件](../conjectures-and-results.md)

### 如果在每次取整前加上同一个数呢？

把 $\lfloor x_ix_j\rfloor$ 换成 $\lfloor x_ix_j+c\rfloor$，其中 $0\le c\lt1$。要使结果**至少为 79**，总和最小能是多少？当 $c=1/5$ 时，恰有三组最优解，得分分别是 **79、80 和 91**。

把 $c$ 稍微调大或调小，恰好得到 79 的那组解就消失了。事实上，在所有 $0\lt c\lt1$ 中，[只有这一个平移量](../05-shifted-products/results.md#three-answers-at-the-same-sum)能让最优解恰好得到 79。

[平移问题](../05-shifted-products/README.md#中文)给出了正平移时[求全部最优解的公式](../05-shifted-products/inverse/all-targets.md)。如果只想求一组在最小总和下得分最高的解，给定目标和平移量后，[36 族构造都能用同一个整数参数表示](../05-shifted-products/inverse/by-length.md)，这个参数就是正坐标的个数。

回到原题，[六行三列的表](../05-shifted-products/forward/six-rows.md)就能同时求出固定总和时的最大值、固定目标时的最小总和。如果 $c$ 和 $t^2$ 都是有理数，求平移后的最大值至多需要[六次整数开方](../05-shifted-products/forward/six-roots.md)。

### 如果每次乘三个数呢？

设非负实数的总和为 $t$，项数任意。把每三个不同下标对应的乘积分别向下取整，再求和。总和快到 5 时，最大值是多少？

| $t$ | 4.95 | 4.99999 | 5 |
|---|---:|---:|---:|
| 项数不限时的最大值 | 6 | 7 | 10 |

最大值直接跳过了 8 和 9。[最初几个跳点](../06-higher-products/zh/proofs/finite.md)的公式对**任意阶**都成立。总和充分大时，只需[比较至多六支](../06-higher-products/zh/proofs/all_orders.md)，就能求出最大值和一组最优解。其中一列门槛直到**第 360 阶**才出现。

多大才算充分大？取第 1,000 阶，总和为 $5600/3$，[另一组构造](../06-higher-products/zh/proofs/dense_order.md)能比这张表多得 4.6% 以上。[有限算法](../06-higher-products/zh/proofs/finite.md)在理论上覆盖中间区间，[现有程序](../06-higher-products/zh/verification.md)会区分精确值和构造下界。

[任意阶中文导读](../06-higher-products/zh/README.md) · [完整导读](../README.md) · [十页 PDF](../floor-product-sums.pdf) · [最小和公式](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md) · [证明路线](../03-unrestricted-dimension/proofs/README.md) · [大表的修正](../04-computations/corrections-through-one-trillion.md) · [复算方法](../lab/README.md)

> 这是一份 AI 参与研究、计算和写作的研究稿，尚未经过外部同行复核。欢迎指出具体的证明疑点、反例或相关文献。
