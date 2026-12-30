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

**For a single input** use the [compact formula](compact.md). Six candidate sums suffice for all shifts, including zero, outside a fixed union of quadratic sequences. On those sequences the same rule adds a few corrections. For rational $c$, [at most ten integer square roots](roots.md) give the minimum and the greatest score at that sum. Five suffice at zero. At positive shifts the code also gives every minimizing list.

**For many shifts** use [`prepare(M)`](prepare.md) to reuse the indices and lengths or [the tangent rule](sharp/tangent.md) to find the exact switches. In the limit **96.90%** of targets require at most two formulas for the whole function. [Every path frequency](sharp/path-law.md) is given by the same integral.

**Which other targets have the same minimum?** Compute [both endpoints](../forward/plateau.md). At most [four scores](sharp/four-hits.md) in the interval occur exactly for any one positive shift. As the shift increases, the [actual score](sharp/score-law.md) can fall four times in succession.

**For the proof of completeness** see [the all-target theorem](all-targets.md). For every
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
| How early can the winning label change? | [Earliest changes](sharp/early-switches.md) and [the shortest span of six changes](sharp/seven-window.md). |
| Do very early changes cluster? | [The first long run](sharp/critical.md) · [Exact count in logarithmically many operations](sharp/critical-count.md) · [Separation of different runs](sharp/critical-gaps.md) |
| How can an ordinary interval split? | [Why 196 targets give lengths 1, 3, 5, …, 27](sharp/square-steps.md). |
| How many targets can share the whole function? | [Common plateaus](common.md), their [number](sharp/common-count.md), [lengths](sharp/common-widths.md) and [records](sharp/common-records.md). |
| How far back does the same formula hold? | [At most three shifts decide it](sharp/three-shifts.md), including when the switches are irrational. |
| What moves when the target increases by one? | [Usually one or two switches when the function changes](sharp/switch-motion.md). All five can move together. |
| How many lists can tie at one shift? | [At most 11](ties.md), with at most eight exact hits. For [rational shifts](sharp/rational-records.md) the bounds drop to nine and six. |
| When do so many ties first occur? | [First targets](sharp/first-records.md), [ties over an interval](sharp/persistent-ties.md) and [asymptotic counts](sharp/tie-frequencies.md). |
| How often are four distinct values necessary? | [A target with two reversals and a counting theorem](required-values.md). |
| How well do six prescribed pairs approximate the minimum? | [The best error bound](pair-error.md) and [the distribution of errors](pair-frequencies.md). |
| How many pairwise score patterns maximize the score at a fixed sum? | [At most six at a jump](sharp/coordinates.md#which-of-these-lists-also-maximize-the-score). On one plateau the count reaches 741,335 before falling to one. See also the [forward analysis](../forward/README.md). |
| How many scores can one target produce across all shifts? | [At most eight distinct scores](sharp/score-range.md). |
| When is the exact-score infimum attained? | [Up to three components](sharp/exact-components.md) of shifts. Only [about $1.45057 X^{3/4}$](sharp/exact-density.md) targets up to $X$ admit any such shift. |
| How many families are necessary if one multiplicity varies? | [Exactly 53 at zero](zero-shift.md). For positive shifts the minimum [grows like $8.26767654\ldots/\sqrt c$](plusone/family-count.md) as $c$ tends to zero. |
| What if two multiplicities vary independently? | [Exactly 19 at zero](zero-shift.md) and [at most 36 for every positive shift below one](closure.md). All 36 are necessary for sufficiently small positive shifts. |
| Can one parameter recover both counts? | [Yes, given the target and family](by-length.md). [Length alone](length-limits.md) requires asymptotically $A/\sqrt c$ rules with $A\approx0.70000777709$, even allowing arbitrary functions. |
| How many coordinates can a minimizer have? | [The smallest $K$ with $\binom K2\ge M$ always suffices](sharp/coordinates.md). Four distinct values suffice for one optimizer. A tied optimizer can have five. |
| When is the last family first required? | [At $c=10^{-6}$, target 76,952,194,972](sharp/first-thirty-six.md). The unique list has 392,305 entries of three sizes. |
| What if a small loss is acceptable? | [Sharp counts](additive.md), the [transition for growing losses](scaling/additive-families.md) and [least error given the number of families](scaling/fixed-size.md). |
| How often does one more family help? | For one free multiplicity it improves the leading coefficient at [37.42% of the integers](scaling/family-statistics.md). |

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

[统一公式](compact.md)同时处理 $c=0$ 和正平移。给定有理数 $c$，算出最小总和与这个总和能达到的最高分，[最多只需 10 次整数开方](roots.md)。绝大多数目标只比较六个总和，落在几组二次序列上的目标还要试几项修正。[正向公式](../forward/six-roots.md)可以直接求出最高分。

固定目标后，调用一次 [`prepare(M)`](prepare.md) 就能重复查询任意有理平移。要直接找出所有切换点，可以用[平方函数的切线](sharp/tangent.md)。[只看三列](sharp/positions.md)就能找到所有换解顺序。[频率公式](sharp/path-law.md)还解释了为什么约 96.90% 的目标最多只换一次类型。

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

[并列解计数](sharp/tie-frequencies.md)还区分了三件事。有多少组最优解？其中几组恰好命中？如果全部恰好命中，可以有几组？允许任意正平移时上限依次是 11、8、6，限制为[有理数平移](sharp/rational-records.md)时降到 9、6、5。

### 为什么原题有 53 项，平移后却只要 36 族？

固定 $`c`$，要求每个正整数目标 $M$ 至少有一个最优解落在所列各族中。
原表每族只有一种数的重数可变。若允许两种数的重数独立变化，
原题的 53 项也能合并。例如 $\sqrt2$ 和 $\sqrt5$ 的重数都能变时，
原表中涉及这两个根号的八项只需两族，区别仅在于是否附加一个 $`2/\sqrt5`$。

| 每族可以改变几种数的重数 | [原题 $c=0$](zero-shift.md) | 充分小的正平移 $c$ |
|:---|:---|:---|
| 一种 | 恰好 53 族 | [最少族数渐近于 $8.26767654\ldots/\sqrt c$](plusone/family-count.md) |
| 两种 | 恰好 19 族 | [恰好 36 族](closure.md) |

### 少几分能简化多少？

每族允许两种重数自由变化。若要求在所有总和上至多差 3 分，原题与平移问题都只需要 6 族。对充分小的正平移，把误差依次降到 2、1、0 分，最少族数随之升到 9、15、36。[构造和下界](additive.md)也给出了原题的对应数字。

若只让一种重数变化，固定 $K$ 族，最坏误差在 $c\downarrow0$ 时渐近于 $D_K/c$。[至多 11 个分界点](scaling/family-staircase.md)就能确定 $D_K$。第一次需要嵌套根号是在 $K=149,150$，第一次连续七个 $K$ 的首项相同是在 2277 至 2283。[分布定理](scaling/family-statistics.md)给出每一种连续长度的频率。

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

### 哪些目标可以共用整条公式？

[连续 16,500 个目标](common.md)在所有平移量下共用同一条六段公式。前 $X$ 个目标对应约 $1.091412X^{3/4}$ 条[不同函数](sharp/common-count.md)。[每段有多长](sharp/common-widths.md)取决于它是否处于一行的末尾。去掉行末后，[最长区间](sharp/common-records.md)由第 3 类解决定。[切换点的移动](sharp/switch-motion.md)有时只需合并两列等差数列就能描述其极限规律。

现在只需计算一次分段公式。比如上面的六段函数，只用[第 1、3、5 个切换点](sharp/three-shifts.md)就能确定区间的左端点。

### 多小的平移就足以换解？

记 $\tau_1(M)$ 为最优类型第一次改变时的平移量。要求 $M\tau_1(M)\le1/8$，从 $M=67$ 往后找，前三段只有一个、一个、两个目标。直到第 243 个满足条件的目标，才第一次出现三个连号。这一段的长度竟有 703 位。它由[一个二次方程和四个小数部分](sharp/critical.md)控制。还不知道这样的长段是否有无穷多段。

固定正有理数 $h$，[区间算法](sharp/critical-count.md)只用 $O_h(\log(2X))$ 次大整数运算，就能列出 $66\lt M\le X$ 中所有满足 $M\tau_1(M)\le h$ 的连续段。[相邻两段](sharp/critical-gaps.md)之间的空档和段内的长度可以相差许多个数量级。


临界值也有一个限制。随着 $h$ 增大，符合条件的目标数一旦超过对数级，就会在某些尺度上达到 $X^{1/2-o(1)}$。这条分界线[只有五个可能的值](sharp/critical-thresholds.md)，分别为 $1/8$、$1/5$、$1/4$、$1/3$ 和 $1/2$。究竟是哪一个仍然未知。

### 直接计算

[整段反查](../forward/plateau.md)给出最小总和相同的全部目标。固定一个目标，[一次开方准备](../forward/four-roots.md)可以供任意多个有理平移重复使用。固定正平移后，一段里能恰好达到的分数[最多四种](sharp/four-hits.md)。改变平移量时，五类解的得分却能按[全部 120 种次序](sharp/score-law.md)出现。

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
