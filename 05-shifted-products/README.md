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

**Could there be four different scores?** At rational positive shifts three is the limit. At one quadratic irrational shift, the 138 targets from 15,263 to 15,400 share a minimum sum. Only **15,263, 15,264, 15,265 and 15,400** are attained exactly there. [Four is sharp](inverse/sharp/four-hits.md).

**How much do we lose by allowing just two values?** Even if we choose them from [six prescribed pairs](inverse/six-pairs.md), the loss is at most **three points**. At the [first sharp example](forward/few-values.md), two freely chosen values give 1,896 points, three give 1,897, and four give 1,899.

At $c=0$ a single [six-row table](forward/six-rows.md) answers both questions. For rational $c$ and $t^2$ the [calculator](forward/six-roots.md) obtains the exact maximum in at most six integer square roots. For rational $t$, [four fixed radicals](forward/four-roots.md) suffice. The [inverse formula](inverse/compact.md) uses [at most ten roots](inverse/roots.md) for the minimum and the highest score there, five at zero shift. At positive shifts it can also recover every minimum-sum list.

Run these commands from the repository root with Python 3.11 or later. The first lists the three vectors above. The second starts at 380 and finds the exact maximum 381.

~~~sh
python -B -X utf8 05-shifted-products/inverse/compact.py 79 1/5 --ties
python -B -X utf8 05-shifted-products/inverse/compact.py 28.72 1/65 --forward
~~~

Read [the main results](results.md) for the link between the two problems and examples where the maximizing vectors change while the maximum stays fixed.

| I want to… | Go to |
|:---|:---|
| Maximize the score at a fixed sum | [Direct formula](forward/six-roots.md) and [independent proof from row 45](forward/19-main.md) |
| Find all targets with the same minimum sum | [Both endpoints at one shift](forward/plateau.md) and [which scores occur](inverse/sharp/four-hits.md) |
| Reuse one formula over a range of targets | [16,500 targets, one function](inverse/common.md) · [Three shifts determine the start](inverse/sharp/three-shifts.md) · [How many functions?](inverse/sharp/common-count.md) · [The longest intervals](inverse/sharp/common-records.md) |
| Compute the minimum for many shifts | [One preparation per target](inverse/prepare.md) · [An exact interval for each switch](inverse/sharp/tangent.md) |
| How often does the winning formula change? | [96.90% need at most two pieces](inverse/sharp/path-law.md) · [Three positions give every path](inverse/sharp/positions.md) |
| Can a tiny shift change the answer for consecutive targets? | [242 isolated or paired targets, then a run of length about $5.37\times10^{702}$](inverse/sharp/critical.md) · [Counting the runs](inverse/sharp/critical-count.md) |
| How can one minimum split? | [196 targets split into groups of lengths 1, 3, 5, …, 27](inverse/sharp/square-steps.md) |
| See why five decreasing labels can give 120 score orders | [Two opposite examples](inverse/sharp/score-law.md) and [one progression for all 120](inverse/sharp/score-windows.md) |
| Minimize the sum for at least $M$ points, including every tie | [Compact formula](inverse/compact.md), [all targets](inverse/all-targets.md) and [worked queries](inverse/queries.md) |
| Find the first elevenfold tie | [The two crossing functions](inverse/sharp/first-records.md) and [why rational shifts stop at nine](inverse/sharp/rational-records.md) |
| See how a single point changes the number of necessary values | [A jump from two to four](inverse/required-values.md) and [how often this happens](forward/few-values-density.md) |
| See why two extra points survive beyond $1/65$ | [The three-coordinate construction](inverse/stable-formula.md) and [short proof](forward/00-second.md) |
| Find all the graphs of pair scores | [Graph classification](forward/26-graphs.md) and [five values between two jumps](results.md#five-values-between-two-jumps) |
| Understand the numbers 53, 19 and 36 | [Zero shift](inverse/zero-shift.md), [positive shifts](inverse/closure.md) and [36 examples](inverse/sharp/coordinates.md#4-one-exact-example-from-each-of-the-36-families) |
| See how 36 families reduce to 15, 9 and 6 | [The last three points](inverse/additive.md) and [the least error at a fixed size](inverse/scaling/fixed-size.md) |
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

**同一个最小总和还能对应四种得分吗？** 正有理数平移下，三种已经到顶。取一个二次无理数作为平移量，从 15,263 到 15,400 的 138 个目标所需的最小总和完全相同。其中恰好能取到的只有 **15,263、15,264、15,265 和 15,400**。[四种就是上限](inverse/sharp/four-hits.md)。

**如果只许坐标取两种正值，最多会损失多少分？** 即使预先只给[六对数](inverse/six-pairs.md)，从中选一对，重数任意，离最高分也只差 0 到 3 分。第一次差满 3 分时，允许自由选两种值也只能得 1,896 分，三种值能得 1,897 分，四种值才达到 [1,899 分](forward/few-values.md)。

原题 $c=0$ 的正反两问共用[一张六行三列表](forward/six-rows.md)。只要 $c$ 和 $t^2$ 是有理数，[计算器](forward/six-roots.md)至多六次整数开方就能算出最大值。若 $t$ 本身是有理数，[四个固定根号](forward/four-roots.md)就够。反过来，给定目标后，[至多十次整数开方](inverse/roots.md)就能求出最小总和及此时的最高分，原题只需五次。还可以求出[与它有相同最小总和的整个区间](forward/plateau.md)。

上面两条命令都在仓库根目录运行。第一条列出表中的三组解，第二条从 380 分算到精确最大值 381 分。

**平移量增加时，最小总和解的实际得分也会增加吗？** 有一例连续下降四次。即使五类解的出场顺序固定，得分的 [120 种次序](inverse/sharp/score-law.md)也都会出现。[同一个等差数列](inverse/sharp/score-windows.md)的前 3,000 项就凑齐了全部次序。

**第一次读**，可以从[总论](results.md)开始。下载仓库后，打开[离线阅读版](reader.html)可以搜索目标数、公式和证明。

- [总论](results.md)从上面的三组数讲起，说明如何由固定总和转到固定目标，再转回全部最优解。
- [连续 16,500 个目标](inverse/common.md)共用同一条函数，平移量任取，最小总和始终相同。[不同函数的数量](inverse/sharp/common-count.md)、[区间长度](inverse/sharp/common-widths.md)和[刷新长度纪录的条件](inverse/sharp/common-records.md)各有规律。
- [196 个目标怎样拆成 14 段](inverse/sharp/square-steps.md)解释了为什么区间长度依次为 $1,3,5,\ldots,27$。
- 固定目标后可用 [`prepare(M)`](inverse/prepare.md) 重复查询平移量。[每种顺序的出现频率](inverse/sharp/path-law.md)给出一个简单结论，约 96.90% 的目标至多换一次最优类型。要见到所有顺序，只需看各行[第 2、3、5 个目标](inverse/sharp/positions.md)。
- 平移量从零增至 $1/(8M)$ 时，哪些目标 $M\gt66$ 已经换过最优类型？最先出现的 242 个目标只会单独或成对出现。紧接着，[约 $5.37\times10^{702}$ 个连续目标](inverse/sharp/critical.md)都从第 7 类换到第 3 类。
- [固定总和](forward/README.md)给出最高分公式、跳点、稳定起点和配对得分图。
- [固定目标](inverse/README.md#中文)给出最小总和、全部并列解、最少族数以及每组解需要多少项。
- [第一次出现 11 组并列解](inverse/sharp/first-records.md)时，其中一组比目标多得 2,251 分。[有理数平移](inverse/sharp/rational-records.md)最多只能让 9 组解并列。
- [同一目标下最少要用几种值](inverse/required-values.md)也会随平移反复变化。有一个例子先从 3 降到 2，再升到 4，最后降到 1。
- [36 族的单参数公式](inverse/by-length.md)把正坐标总数 $L$ 作为共同参数。指定目标和族后，两个重数由 $L$ 直接确定。[为什么还要指定目标](inverse/length-limits.md)给出同样长的 264 组唯一最优解。
- [最后三分需要多少族](inverse/additive.md)给出允许误差后的最少族数。正平移下，统一保证少得至多 3、2、1、0 分分别需要 6、9、15、36 族。[固定族数](inverse/scaling/family-staircase.md)时，误差的首项还会出现八次代数数。
- [五种取值的例子](results.md#five-values-between-two-jumps)从 58,323 分讲起。首次达到这个分数只需三种值。在同一个平台内，若指定每一对的得分，使总和最小的解却可能需要五种值。
- [最优图的数量](results.md#stable-rows-and-the-global-peak)给出一个更剧烈的变化。归一化总和只增加 $`10^{-8}`$，最高分提高 1，至少 950,521 张图同时退出。
- [按问题查证明](proofs.md)把两条路线放在一起，标出哪些结论可以独立证明，哪些要调用另一边的结果。
- [复算示例](reproduce.md)区分原始总和与归一化总和，并列出可直接执行的命令。
- [尚未解决的问题](results.md#open-questions)集中在计数误差、极限及稀疏并列。

这份研究稿由 AI 参与研究、计算与写作。部分证明依赖有限计算，尚未经过外部同行评审。
