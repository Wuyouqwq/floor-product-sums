# Pairwise products with a shift · 取整前平移

[Joint overview / 总入口](../README.md) · [English](#english) · [中文](#中文) · [Main theorem](all-targets.md) · [Exact queries](queries.md)

## English

Fix $t\ge0$ and $`0<c<1`$. Among finite lists of nonnegative real
numbers of **arbitrary length** with $\sum x_i=t$, how large can
```math
B_c(x)=\sum_{i \lt j}\lfloor x_i x_j+c\rfloor
```
be? The equivalent inverse question asks for the least possible
sum $S_c(M)$ at score **at least** $M$. The forward answer is the
largest $M$ with $S_c(M)\le t$, taking $S_c(0)=0$.

**Start with [the complete formula](all-targets.md).** For every
$`M>66`$, at most seven tests suffice. One of them compares up to
three expressions. Each test uses at most two square roots of
rational functions. Short tables cover the first 66 targets.
The formula includes all minimizing lists, ignoring order and zeros.
This is a research draft with computer-assisted proofs.
It has not been independently peer reviewed.

At $M=381$ the whole answer is
```math
S_c(381)=\min\left\{15\sqrt{2-c}+\frac{17-4c}{\sqrt{5-c}},
                        \ 29\sqrt{1-c}\right\}.
```
At $c=0.02236715881712292831\ldots$ the two lists have identical
sums, but one scores 381 and the other 406. For a sharper distinction
try [target 79](queries.md#all-minimizers-at-a-switch).

| Question | Result and proof |
|:---|:---|
| When is a second extra point possible in sufficiently late intervals? | Precisely for $`c<(33-5\sqrt{41})/32`$ by [the stable formula](stable-formula.md). |
| How complicated is a fixed target? | [At most nine analytic pieces](sharp/pieces.md), [strict concavity](sharp/curvature.md) and [switches of degree at most 16](sharp/degrees.md). All bounds are sharp. |
| Can a winning label return? | [The labels descend](sharp/all-paths.md). Every descending path ending at 1 occurs infinitely often. Target 213 has one additional path. |
| How many lists can tie at one shift? | [At most 11](ties.md). At most eight hit the target exactly. |
| How many pairwise score patterns maximize the score at a fixed sum? | [At most six at a jump](sharp/coordinates.md#which-of-these-lists-also-maximize-the-score). On one plateau the count reaches 741,335 before falling to one. See also the [forward analysis](../forward/README.md). |
| How many scores can one target produce across all shifts? | [At most eight distinct scores](sharp/score-range.md). |
| When is the exact-score infimum attained? | [Up to three components](sharp/exact-components.md) of shifts. Only [about $1.45057 X^{3/4}$](sharp/exact-density.md) targets up to $X$ admit any such shift. |
| How many families are necessary if one multiplicity varies? | [Exactly 53 at zero](zero-shift.md). For positive shifts the minimum [grows like $8.26767654\ldots/\sqrt c$](plusone/family-count.md) as $c$ tends to zero. |
| What if two multiplicities vary independently? | [Exactly 19 at zero](zero-shift.md) and [at most 36 for every positive shift below one](closure.md). All 36 are necessary for sufficiently small positive shifts. |
| Can one parameter recover both counts? | [Yes, given the target and family](by-length.md). [Length alone](length-limits.md) requires asymptotically $A/\sqrt c$ rules with $A\approx0.70000777709$, even allowing arbitrary functions. |
| How many coordinates can a minimizer have? | [The smallest $K$ with $\binom K2\ge M$ always suffices](sharp/coordinates.md). Four distinct values suffice for one optimizer. A tied optimizer can have five. |
| When is the last family first required? | [At $c=10^{-6}$, target 76,952,194,972](sharp/first-thirty-six.md). The unique list has 392,305 entries of three sizes. |

For proofs, follow [the completeness argument](all-targets.md#4-proof-of-completeness-for-m66).
The large thresholds in [the first seven-row argument](seven-rows.md),
[the 1,000-row bound](thousand.md) and [the 300-row bound](three-hundred.md)
belong to intermediate proofs. They place no lower limit on the queries.

## 中文

原题固定非负实数之和 $`t`$，允许任意有限多项，求
$`\sum_{i<j}\lfloor x_ix_j+c\rfloor`$ 的最大值。也可以反过来问，给定正整数
$`M`$，至少要多大的总和，才能使这个式子达到或超过 $`M`$？

[主定理](all-targets.md)覆盖所有正整数 $M$ 与所有实数 $`0<c<1`$。
写 $`C(k)=\binom k2`$，取 $`C(k)<M\le C(k+1)`$，则
```math
k\sqrt{1-c} \lt S_c(M)\le(k+1)\sqrt{1-c}.
```
上界用 $k+1$ 个 $\sqrt{1-c}$ 达到对应的三角数。想进一步减小总和，
只需比较几种由 $M$ 决定的根式。最常见的一种是
$`(p-Nc)/\sqrt{d-c}`$，相应坐标为 $`(b_i-c)/\sqrt{d-c}`$，
其中 $b_i$ 是 $1$ 到 $d$ 之间的整数，$`p=\sum b_i`$，$`N`$ 是项数。
各个 $b_i$ 的重数可以直接算出。

**试一下 $`M=79`$。** 设 $`s_i=\sqrt{i-c}`$。两边的最小总和分别为
$(19-11c)/s_2$ 和 $`14s_1`$，在 $c=1/5$ 相等。

| 平移量 | 最优向量 | 实际得分 |
|:---|:---|---:|
| $`0<c<1/5`$ | 8 个 $`s_2`$，3 个 $(1-c)/s_2$ | 80 |
| $c=1/5$ | 上下两组都最优，还多出 11 个 $s_1$ 和 2 个 $s_2$ 组成的一组 | 80、91、79 |
| $`1/5<c<1`$ | 14 个 $s_1$ | 91 |

若要求**恰好**得 79 分，只有 $c=1/5$ 能取到这个最小总和。其余平移量下，
总和可以任意逼近它。证明见[下确界与最小值](tailopt/exact-targets.md)。
只有 46 和 79 这两个目标的精确命中只发生在一个孤立的平移量上。

### 为什么原题有 53 项，平移后却只要 36 族？

固定 $`c`$，要求每个正整数目标 $M$ 至少有一个最优解落在所列各族中。
原表每族只有一种数的重数可变。若允许两种数的重数独立变化，
原题的 53 项也能合并。例如 $\sqrt2$ 和 $\sqrt5$ 的重数都能变时，
原表中涉及这两个根号的八项只需两族，区别仅在于是否附加一个 $`2/\sqrt5`$。

| 每族可以改变几种数的重数 | [原题 $c=0$](zero-shift.md) | 充分小的正平移 $c$ |
|:---|:---|:---|
| 一种 | 恰好 53 族 | [最少族数渐近于 $8.26767654\ldots/\sqrt c$](plusone/family-count.md) |
| 两种 | 恰好 19 族 | [恰好 36 族](closure.md) |

### 到底需要多少个变量？

固定 $M$ 和所属族，把正坐标总数记为 $`L`$。在 [36 族的统一写法](by-length.md)里，
两种重数都是 $L$ 的分段一次函数。得分条件化成一元二次不等式，
可以直接求出允许的长度。若只告诉我们 $`L`$，不提供 $`M`$，
则连[任意函数形式的规则](length-limits.md)也需要越来越多条。

[坐标总数和不同取值数](sharp/coordinates.md)是两个问题。最小的满足
$\binom K2\ge M$ 的整数 $K$ 就是一个通用维数上界。总能找到一组最优解，
其中不同的正数至多四种。保留全部并列解时，还会看到第五种。
[36 族逐项示例](sharp/coordinates.md#4-one-exact-example-from-each-of-the-36-families)列出每一族的坐标、重数、总项数和不同取值数。

取 $`c=10^{-6}`$，从 1 开始逐个增加目标，直到
[$`M=76\,952\,194\,972`$ 才首次需要全部 36 族](sharp/first-thirty-six.md)。
这一组有 392,305 个坐标，其中 392,302 个都等于 $`\sqrt{1-c}`$。
另两个等于 $`\sqrt{5-c}`$，最后一个等于 $`(3-c)/\sqrt{5-c}`$。

还有一个相反的例子。$`M=623063`$ 时，原题有 30,487,224 组最优解。
只要 $`c>0`$，哪怕小到 $`10^{-100}`$，[就只剩一组](sharp/coordinates.md#what-a-positive-shift-reveals-about-the-original-problem)，
即 1117 个 $`\sqrt{1-c}`$，得分比目标多 223。

### 固定总和时，最高分有多少种实现方式？

把每对坐标的得分记在一条边上，忽略孤立点和顶点编号。
最高分刚刚增加时，[这样的最优图至多有 6 张](sharp/coordinates.md#which-of-these-lists-also-maximize-the-score)。
在最高分不变的区间里，新的图可以陆续加入。一个例子中，归一化总和
只增加 $`10^{-8}`$，最高分提高 1，最优图从 741,335 张减到 1 张。
[正向问题的研究稿](../forward/README.md)给出了最高分和最优图各自从何时开始服从稳定公式。

### 直接计算

在这个目录打开终端，逐行运行下面的命令。需要 Python 3.10 或更高版本，
只用标准库。前两条分别给出完整分段和指定平移量的全部最优解。
第三条按原始总和反查最大值。第四条给出覆盖所有目标所需的最少构造数，
这里允许两个坐标值的重复次数各自变化。

~~~powershell
python -B -X utf8 curves.py 79 --ties --exact
python -B -X utf8 inverse.py 381 1/65 --ties
python -B -X utf8 inverse.py 28.72 1/65 --forward
python -B -X utf8 family_count.py 1/65
~~~

指定平移量时，分数、有限小数和科学记数法都按有理数精确处理。
[分段程序](curves.py)用相邻两式的等式和有理隔离区间确定无理分界点，
在分界点上单独列出全部并列解。显示的小数仅供阅读。

还可以把第一条命令中的 79 换成以下目标。

| $M$ | 看点 |
|---:|:---|
| 125 | 同一公式给出两组 125 分和一组 126 分的向量 |
| 213 | 出现仅此一例的三组坐标，随后换成 216 分、231 分 |
| 15263 | 在很小的正平移量下有九组并列解，得分有三种 |
| 541008266011427745 | 平移量变化时出现八种实际得分，得分还会下降 |
| 1245856900930186831148 | 首个需要九段公式的目标 |
| 5885604698500715273318 | 能恰好命中的平移量分成三个互不相连的区间 |

[计算原理与复现](queries.md) · [全部分界与族数](closure.md) · [原题的第二个临界值](stable-formula.md)
