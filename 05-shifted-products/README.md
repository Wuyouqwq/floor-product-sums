# Extremal sums of shifted floor products

[English](#english) · [简体中文](#中文) · [Offline reader / 离线阅读](reader.html) · [All proofs / 证明目录](proofs.md)

## English

Let $`x_1,\ldots,x_n`$ be nonnegative reals with $`\sum_i x_i=t`$.
Allow any finite $n$. For $0\le c\lt1$, how large can
```math
B_c(x)=\sum_{1\le i\lt j\le n}\lfloor x_ix_j+c\rfloor
```
be? Which lists attain the maximum? At $c=0$ this is the
[original problem](../03-unrestricted-dimension/README.md).

**Try $c=1/5$.** Measure the coordinates in units of $\sqrt{1-c}$.
Each row has normalized sum 14. This is the least normalized sum needed to score at least 79. How high can the score go at that same sum? A superscript in brackets gives a multiplicity.

| Normalized coordinates | Score |
|:---|---:|
| $`1^{[11]},(3/2)^{[2]}`$ | 79 |
| $`(3/2)^{[8]},(2/3)^{[3]}`$ | 80 |
| $`1^{[14]}`$ | 91 |

Only the last list maximizes the score at that sum. Among all shifts
in $(0,1)$, **only $1/5$** admits a least-sum list scoring exactly 79.

[Why is 14 minimal?](results.md#three-answers-at-the-same-sum) Just below 14 the best score is 78. At 14 the maximum jumps directly to 91.

**Two ways to compute the minimum.** For a positive shift and a target above 66, [seven tests](inverse/all-targets.md) recover all ties. For every positive target and $0\le c\lt1$, the [36-family formula](inverse/by-length.md) uses the length $L$ to determine both multiplicities in each family. It returns a minimizer with the largest score. In the example above it selects the last row.

Run these commands from the repository root with Python 3.11 or later. The first lists all three vectors. The second computes the last target with the same minimum.

~~~sh
python -B -X utf8 05-shifted-products/inverse/inverse.py 79 1/5 --ties
python -B -X utf8 05-shifted-products/inverse/by_length.py 79 1/5 --endpoint
~~~

Read [the main results](results.md) for the link between the two problems and examples where the maximizing vectors change while the maximum stays fixed.

| I want to… | Go to |
|:---|:---|
| Maximize the score at a fixed sum | [Forward formula](forward/19-main.md) from row 45 and [all rows](inverse/stability/uniform-catalogue.md#8-exact-arithmetic-and-the-finite-budget-distinction) |
| Minimize the sum for at least $M$ points, including every tie | [All targets](inverse/all-targets.md) and [worked queries](inverse/queries.md) |
| See why two extra points survive beyond $1/65$ | [The three-coordinate construction](inverse/stable-formula.md) and [short proof](forward/00-second.md) |
| Find all the graphs of pair scores | [Graph classification](forward/26-graphs.md) and [five values between two jumps](results.md#five-values-between-two-jumps) |
| Understand the numbers 53, 19 and 36 | [Zero shift](inverse/zero-shift.md), [positive shifts](inverse/closure.md) and [36 examples](inverse/sharp/coordinates.md#4-one-exact-example-from-each-of-the-36-families) |
| Recover both multiplicities from one integer | [The length formula](inverse/by-length.md) and [what happens without the target](inverse/length-limits.md) |
| Reproduce an example or check a proof | [Commands and expected results](reproduce.md) · [Proof guide](proofs.md) |
| Find a research question | [Open questions](results.md#open-questions) |

These research drafts share several lemmas. Some proofs use finite computations. AI contributed to the research, code and writing. The results have not undergone external peer review.

## 中文

固定非负实数的总和 $`t`$，允许任意有限多个变量。将每一项乘积
$`x_ix_j`$ 加上同一个 $c$ 再向下取整，求这些整数之和的最大值。

上表给出了一个小反例。取 $`c=1/5`$，把每个坐标除以 $`\sqrt{1-c}`$，
三组数的和都是 14。要得到至少 79 分，三组都使原始总和最小。
但固定这个总和，最高分是 91。更巧的是，在全部 $0\lt c\lt1$
中，只有 $1/5$ 能让某个最小总和解恰得 79 分。

上面的两条命令都在仓库根目录运行。第一条列出三组最优解，第二条求出最小总和相同的最后一个目标值 91。

**第一次读**，可以从[总论](results.md)开始。下载仓库后，打开[离线阅读版](reader.html)可以搜索目标数、公式和证明。

- [总论](results.md)从上面的三组数讲起，说明如何由固定总和转到固定目标，再转回全部最优解。
- [固定总和](forward/README.md)给出最高分公式、跳点、稳定起点和配对得分图。
- [固定目标](inverse/README.md#中文)给出最小总和、全部并列解、最少族数以及每组解需要多少项。
- [36 族的单参数公式](inverse/by-length.md)把正坐标总数 $L$ 作为共同参数。指定目标和族后，两个重数由 $L$ 直接确定。[为什么还要指定目标](inverse/length-limits.md)给出同样长的 264 组唯一最优解。
- [五种取值的例子](results.md#five-values-between-two-jumps)从 58,323 分讲起。首次达到这个分数只需三种值。在同一个平台内，若指定每一对的得分，使总和最小的解却可能需要五种值。
- [最优图的数量](results.md#stable-rows-and-the-global-peak)给出一个更剧烈的变化。归一化总和只增加 $`10^{-8}`$，最高分提高 1，至少 950,521 张图同时退出。
- [按问题查证明](proofs.md)把两条路线放在一起，标出哪些结论可以独立证明，哪些要调用另一边的结果。
- [复算示例](reproduce.md)区分原始总和与归一化总和，并列出可直接执行的命令。
- [尚未解决的问题](results.md#open-questions)集中在计数误差、极限及稀疏并列。

这份研究稿由 AI 参与研究、计算与写作。部分证明依赖有限计算，尚未经过外部同行评审。
