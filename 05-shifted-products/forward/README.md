# The maximum at a fixed sum · 固定总和求最大值

[Joint overview](../README.md) · [Proof index](../proofs.md) · [Verification](../reproduce.md)

## English guide

Maximize $`\sum_{i<j}\lfloor x_i x_j+c\rfloor`$ over finite nonnegative lists of total mass at most $\sqrt{1-c}(k+u)$, with $`0<c<1`$, $k$ integral and $`0\le u<1`$. Put $C(k)=k(k-1)/2$. At each fixed shift the eventual gain over $C(k)$ is at most two, uniformly in $u$. Two is possible exactly for $`0<c<(33-5\sqrt{41})/32`$.

| Question | Where to start |
|---|---|
| Can I compute the maximum without searching through scores? | [Six integer square roots](six-roots.md), [four fixed radicals for rational sums](four-roots.md) and [both ends of a plateau](plateau.md). At zero shift use [one table for both directions](six-rows.md). |
| What if there are only two or three distinct coordinate values? | [Sharp losses](few-values.md), [the first example](first-four-values.md) and [frequencies](few-values-density.md). |
| How do the two stable jumps arise? | [Self-contained proof of the second threshold](00-second.md) and [full stable diagram](01-stable.md). |
| What is the maximum at a given sum? | [Direct forward proof from row 45](19-main.md), [all rows, §8](08-effective.md) with the [inverse theorem](../inverse/all-targets.md), and [exact queries](shifted.py). |
| When does stabilization begin? | [Last exceptional row](04-last.md), [inversion](05-inversion.md) and [onset for all maximizing graphs](03-graph-onset.md). |
| What changes as the shift vanishes? | [Joint limit](02-transition.md), [original sums](06-original.md), [moving boundary](14-line.md) and [three competing lines](18-sharp.md). |
| How often does the score change? | [Compressed queries](20-query.md), [maximum counts](21-max.md), [jump heights](22-height.md) and [the zero-shift singularity](23-zero.md). |
| Which targets are attained exactly at the minimum sum? | [Counting over all shifts](24-count.md), [three intervals](25-products.md) and the [upper bound](25-grouped.md). |
| How many optimizers coexist? | [Graphs and connected components](26-graphs.md), [the peak](27-peak.md), [the finite tables and five-value bound](28-lists.md). |

The value and the first stable row are effective. The short graph tables and the 26-row peak theorem hold for sufficiently large rows and sufficiently small shifts respectively, with no explicit common cutoff. Some exceptional limits still depend on the distribution of particular Pell sequences. The order of the three-interval count remains open.

## 归一化与记号

给定非负实数 $`t`$，在所有总和为 $t$ 的有限非负向量中，求 $`\sum_{i<j}\lfloor x_i x_j+c\rfloor`$ 的最大值。以下除标明原始总和外，一律用 $`x_i=\sqrt{1-c}\,y_i`$，把归一化总和写成 $`k+u`$，$`0\le u<1`$。设 $`C(k)=k(k-1)/2`$，$`a_j=(j-c)/(1-c)`$，$`z_j=\sqrt{a_j}`$。

## 主要结论

**直接求最大值。** 原题用[六行三列表](six-rows.md)，同一张表可以反求最小总和。对平移版，若 $c$ 和 $t^2$ 是有理数，至多[六次整数开方](six-roots.md)即可得到精确最大值。若 $t$ 本身是有理数，可以只用[四个固定根号](four-roots.md)。给定目标，还可以一次求出[与它有相同最小总和的全部目标](plateau.md)。

**先试六对数。** 取 $`d\in\{1,2,3,5,6,7\}`$，只用 $\sqrt{d-c}$ 和 $(1-c)/\sqrt{d-c}$，两个重数任意。六组中的最高分记为 $b$。真正的最高分在 $b$ 到 $b+3$ 之间，[比较两次](../inverse/six-pairs.md)就能确定。即使允许自由选择两种值，[最坏也会差三分](few-values.md)。首次达到这一差距的最高分是 1,899。

**第二临界值为 $`(33-5\sqrt{41})/32=0.03076183790111739\ldots`$，端点不取。** 尾项 $`(z_2,z_2,a_3/z_2)`$ 对 1 的标签为 $`1,1,2`$，三条边得 $2,3,3$ 分，故超过 $C(4)$ 两分。$`c=1/65`$ 时，这组三项的归一化总和比 4 只多 $`113/(2\sqrt{129})-4=0.9745476207\ldots`$，四个相同的 $z_5$ 此时已经不能用。只要归一化总和增加不到 1，即便允许尾项为任意非负实数，也无法多得三分。[独立短证](00-second.md)覆盖任意实数尾项，并证明归约对整行一致有效。[第一篇](01-stable.md)还给出所有得两分的图型。

**稳定相图至多跳两次。** 固定 $`0<c<1`$，对全部 $`k\ge k_0(c)`$，同时对所有 $u$ 有
```math
\widehat F_c(k+u)=C(k)+\mathbf1_{\{u\ge\tau_1\}}+\mathbf1_{\{u\ge\tau_2\}},
```
```math
\tau_1=\min(2z_2-2,\ 2z_5+a_3/z_5-5),\qquad
\tau_2=\min(4z_5-8,\ 2z_2+a_3/z_2-4).
```
阈值达到 1 时，对应的跳跃消失。使第二跳最早出现的构造在 $c\approx0.0027503031$ 切换，第一跳在 $c\approx0.0100962693$ 切换。两个切换点各有两个总和最小的尾项，其余有效参数上每个跳点的总和最小的尾项唯一，均忽略排列、补零和补 1。$`c\ge1/5`$ 时没有跳跃。平台内部的最优解仍会发生无穷多次结构变化。例如固定 $`5/6<u<4\sqrt5-8`$ 时，一分平台上最优尾项里标签至少为 2 的最大项数满足 $`cN_{\max}\to u-5/6`$。

**任给总和都能精确求出最大值。** 第 45 行起可直接在三类得分中取最大值。第一类用稳定公式，第二类用 $d=2,3,5,6,7$ 的整数标签 $`a_b/z_d`$，第三类给 28 个固定尾项分别补入尽可能多的主值。第二类只查 $\lfloor d(k+u)/z_d\rfloor$ 和下一个整数作为标签总和。[第十九篇](19-main.md)给出独立的正向证明。小行还需要额外构造，例如目标 213 的三组坐标。[第八篇第八节](08-effective.md)利用[覆盖所有目标的反向定理](../inverse/all-targets.md)，把正向求值补齐到每一行。反向定理还给出达到指定分数的最小总和及所有使总和最小的向量。总和在平台内部时，可能有更多最优解。

**最小稳定起点能逐个平移精确计算。** 令 $`\Lambda=6-2\sqrt2`$。只要 $k\ge5$ 且 $ck\ge\Lambda$ 就已稳定，乘法常数最优。最后一个例外行只需两种坐标，末行为 4 时另用二元得分构造。[第四篇](04-last.md)和[第五篇](05-inversion.md)给出全参数算法，$`c\le0.01`$ 至多测试 68 个整数。$`c=1/65`$ 时 $`k_0=203`$，第 202 行的 141 个 $z_2$ 与 4 个 $1/z_2$ 得 20304 分。写 $`G=\Lambda/c-k_0(c)`$，则
```math
\liminf_{c\downarrow0}G=\frac{99-44\sqrt2}{14},\qquad
\limsup_{c\downarrow0}\sqrt c\,G=1+2\sqrt2 .
```

**最优得分图可能晚于极值稳定。** 令 $k_{\rm gr}$ 为每个最优得分图都能由稳定尾项生成的起点。它也满足 $`ck_{\rm gr}\to\Lambda`$。但把 $`k_{\rm gr}-k_0`$ 乘上 $`\sqrt c`$，全部聚点恰为
```math
\{0\}\ \cup\ [\sqrt2-1,\,2+\sqrt2].
```
足够小的 $c$ 下，正的整数差只能是佩尔分母或相邻两个佩尔分母之和。这来自恰得两分的并列最优解。[第三篇补充](03-graphs.md)证明极限规律，[全参数判据](03-graph-onset.md)精确计算每个平移的图起点。$`c=1/65`$ 时两个起点都是 203。$`c=.04987`$ 时极值从 58 开始稳定，全部最优图到 63 才稳定。$`7/16\le c<1`$ 时两个起点分别是 5 和 7。

**稳定前有一条全局最优的移动边界。** 写 $`\beta_d=(\sqrt d-1)/2`$，令
```math
D_d=\max_{nz_d+\ell/z_d\le k+u}\bigl(dC(n)+n\ell\bigr)
```
其中 $n,\ell$ 为非负整数。$`u\le\beta_2`$ 时全体整数行均无增分。$`u\le\beta_3`$ 时全体整数行的答案为 $`\max(C(k),D_2)`$，只需一次奇偶取整，右端点最优。进一步，对所有 $`k\ge5,\ 0\le c<1`$，有
```math
\boxed{u\le\beta_3+\frac{ck}3+\frac{20/9-5\beta_3}{k}
\quad\Longrightarrow\quad
\widehat F_c(k+u)=\max\{C(k)+P_c(u),D_2\}.}
```
斜率和 $1/k$ 项系数都不能增大。后者由第 5 行 $c\uparrow1/3$ 的非对称五项解逼出。特别地，$`ck\ge (9-3\sqrt3)/2`$ 时整个第 $k$ 行只需以上两种得分。边界外确有第三主值严格胜出。例如 $`k=413,\ c=413^{-3},\ u=.383`$ 增益为 7。令 $`u_*`$ 是两种得分首次同时不够的总和小数部分，空集取正无穷。对任意 $`kc_k\to0`$，
```math
\liminf_{k\to\infty}k(u_*-\beta_3-kc_k/3)=11/12 .
```

**加入 $D_3$ 后，下一条边界由三条直线竞争。** 令 $`\lambda=ck`$，则对 $`k\ge200`$，在 $u\le .56+3\lambda/8-67/(8k)$ 内，答案是 $`\max(C(k)+P_c(u),D_2,D_3)`$。令 $kc_k\to\lambda$ 时，这个公式的渐近失效边界是
```math
U(\lambda)=\min\left\{\frac{\sqrt5-1}{2}+\frac{2\lambda}{5},\
\frac2{\sqrt3}-\frac12+\frac{\lambda}{3},\
\frac{\sqrt2-1}{2}+\frac{17\sqrt{10}/5-10}{\sqrt2}+\frac{\lambda}{4}
\right\}.
```
每个固定 $`U(\lambda)<u<1`$ 都有正下密度的整数行使公式失效。有限行的 $u\le U(ck)-18/k$ 保证精确。随 $\lambda$ 增加，最先能胜出的依次是第五主值、第三主值混合尾项、第二主值混合尾项，切换约在 $`.54999824,1.00763465`$，边界在 $1.04531963$ 左右到达 1。例如 $k=398,c=1/500,u=.93$ 尚未到第五主值直线，混合尾项已得 79006 分，超过两组倒数构造一分。

**过渡区的增分可远大于 2。** 固定 $`\beta_2<u<1`$，最大增益渐近于 $`(u-\beta_2)^2/c`$，在 $k\sim2(u-\beta_2)/c$ 达到。这个 $u$ 的最后例外行却在 $`k\sim4(u-\beta_2)/c`$。若把整行所有 $u$ 都算上，$`k_0(c)`$ 之前约 $`59.58536\%`$ 的行有例外。允许自由选 $k$ 时，最早增分由范数 $-7,-9$ 的佩尔方程及第 2 行的二元构造决定。例如 $c=2/1683$ 时，第 62 行的 43 个 $z_2$ 和 2 个 $1/z_2$ 比两个相邻候选各省 $`1/2378`$。

**回到原题有两种极限。** 固定原始总和 $`t`$，充分小的正平移给出 $`F_0(t)`$。固定非整数归一化总和 $`t`$，极限为 $`F_0(t^-)+\mathbf1_{\{t=2\sqrt2\}}`$。对增长的总和，即使 $`kc\to0`$，也有子列与原题相差线性量级。联合相图的主尺度是 $`ck`$，在取整格点附近还要分辨 $c\sqrt k$ 量级的相位差。

## 同一总和上的全部最优解

**一分之差可以让 95 万张最优图同时退出。** 把每对坐标的得分写在边上，去掉孤立点并忽略排列。固定总和后，每张最优图恰对应排序后最优解空间的一个连通分支。取 $`c=10^{-6}`$，$`k=836742`$ 或 $`836745`$。在 $u=0.81377888$ 时最高分仍是 $`C(k)`$，至少有 $418371+418370+113777+3=950521$ 个分支。把 $u$ 增到 $`0.81377889`$，最高分只提高一分，上述图全部退出。[第 27 篇第七节](27-peak.md)给出逐项核验。

固定 $c$ 后对单个总和上的图数取最大，记作 $`G_{\rm graph}(c)`$。定 $`t_1=13/\sqrt5-5`$，$`\lambda_0=8(t_1-1/2)/3`$，$`\nu=t_1-7/10`$。当 $`c\downarrow0`$，
```math
G_{\rm graph}(c)=\frac{\lambda_0+\nu}{c}+O(1),\qquad
\lambda_0+\nu=0.9505147188\ldots .
```
图数达到峰值时恰好没有增分，且 $`k=\lambda_0/c+O(1)`$，$`u=t_1+O(c)`$。去掉主项后，误差的下极限是 $`\mathcal C-16/3=3.0539995994\ldots`$。若平移在 $`[s,2s]`$ 均匀抽取并令 $`s\downarrow0`$，误差的极限分布支撑是 $`[\mathcal C-16/3,\mathcal C]`$。个别佩尔序列能把上极限至少再抬高 $`0.90606`$。

**给定一张最优图，使总和最小的向量可能需要五种正值。** 每张图的最小总和实现唯一。对所有充分大的行，五种是锐界。五个非平方主值的普通分支合计有 222 种固定尾项，分别有 32、39、63、41、47 种。[一个五值例子](28-two.md)出现在 $c=10^{-6}$ 时的 58323 分平台内部。下一次直接跳到 58325 分。

这里有三个不同的问题。只要求达到最高分，总能选到至多四种正值的解。恰在正分跳点时，每个最优解都至多四种正值，图数至多六，此时图数等于**跳后最高分**的最小总和解数。若目标被跳过，最小总和解还可能含得分较低的列表。若总和在平台内部，更多图可能依次出现，允许使用余量时最优解的正值种数也没有统一上界。见[反向坐标定理](../inverse/sharp/coordinates.md)、[并列计数](../inverse/ties.md)及[正向图的五值定理](28-lists.md)。

## 行内跳跃与精确取分

**零平移是奇点。** 对目标 $`M`$，先求得分至少为 $M$ 所需的最小总和，再问能否在这个总和上恰得 $M$ 分。原题前 $X$ 个目标只漏掉 $O(\sqrt X)$ 个。若 $X\to\infty$ 且 $`0<c\sqrt X\to0`$，恰好取到的目标却只有
$1.419738867251\ldots X^{3/4}$ 个（渐近等价）。先对每个目标令 $c\downarrow0^+$ 后再计数，下一项为 $`1.286630943998\ldots\sqrt X`$。原题的所有漏值在整个正平移区间仍然漏掉，包括首例 58,324。它和 58,325 的最低原始总和始终相同，恰为
```math
\min\{233\sqrt{2-c}+6\sqrt{5-c},\ 343\sqrt{1-c}\}.
```
只有在 $`0<c\le 0.000818067800445\ldots`$ 时，58,325 还能在这个最小总和上恰取。精确端点是上式两项的交点。

**跳跃次数与恰取目标数可以相差很多。** $J_c(k)$ 计开区间 $`k<T<k+1`$ 内极值上升的次数，$`B_c(k)`$ 只计跳高至少 2 的次数。$`A_c(k)`$ 计 $`C(k)<M<C(k+1)`$ 中能在最小总和上恰取的目标数，允许最小总和等于 $`k+1`$。若有多组解取到相同的最小总和，其中两个不同的得分都可能高于前一平台的最大值。例如 $`k=58614,\ c=k^{-2}`$ 时 $`J=245,\ B=242,\ A=389`$。下表给出 $c\downarrow0$ 的极限。第三列是使单行计数达到渐近最大值的 $`ck`$。

| 计数 $N$ | $`\lim\sqrt c\,\max_k N_c(k)`$ | 最优 $ck$ | 依次领先的主值编号 | $`\lim c^{3/2}\sum_{1\le k\le\Lambda/c}N_c(k)`$ |
|---|---:|---:|---|---:|
| $J$ | 1.256510638876 | 0.380293068578 | 7、6、5、3、2 | 0.869525607265 |
| $B$ | 1.018837639054 | 1.477928826155 | 3、2 | 0.863286419166 |
| $A$ | 1.834288300623 | 0.564366576530 | 6、5、3、2 | 1.016785283313 |

最优次序里的主值都在行末附近依次接手，较早的主值若被后一条上升曲线提前超过，就会丢掉一段跳跃。$`J`$ 的最优情形很少见，当平移在 $`[s,2s]`$ 均匀取样且 $s\downarrow0$ 时，归一化最大次数 $`\sqrt c\,\max_k J_c(k)`$ 与极限的差通常是 $`s^{2/11+o(1)}`$，同一窗口内最大的差是 $`s^{1/6+o(1)}`$，最小的差是 $`s^{2/9+o(1)}`$。

**最大的单次跳高又在别处。** 排除整数总和，最大跳高渐近于 $`(3-\sqrt2)/\sqrt c`$，所在行满足 $`ck\to3-\sqrt2`$。在 $`[s,2s]`$ 内，除相对测度 $O(s^{1/18})$ 的平移外，最大跳高恰为
```math
\left\lfloor \frac{3-\sqrt2}{\sqrt c}+\frac{3\sqrt2-4}{2}\right\rfloor .
```
有无穷多个平移会比这个取整值少两分。若看前 $N$ 行且 $`cN\to0`$，每个固定跳幅 $h\ge3$ 都约出现 $0.89416672N$ 次。跳幅 2 另有三个来源，约出现 $0.91410419N$ 次。

**允许为每个目标单独选平移，恰取数会多出一个对数修正。** 记 $E_M$ 为能在最小总和上恰得 $M$ 分的正平移集合，$`N_i(X)`$ 为前 $X$ 个目标里这个集合恰有 $i$ 个连通分支的个数。分支数最多为三。现得到
```math
\begin{aligned}
 X-N_0(X)&=K_*X^{3/4}-C_*\sqrt X\log X+O(\sqrt X),\\
 N_2(X)&=C_2\sqrt X\log X+O(\sqrt X),\\
 X^{1/4}(\log X)^4&\ll N_3(X)\ll_\epsilon X^{15/32+\epsilon},
\end{aligned}
```
其中 $`K_*\approx1.450567136886`$，$`C_*\approx0.00762451383437`$，$`C_2\approx0.00005628742577`$。重复恰取大多发生在相邻两个主值上，只有被未恰取的主值隔开才分成两段。三段下界由七、五、二三个主值分别命中，中间六、三两个主值超额得分的构造给出。每行第一个目标 $C(k)+1$ 不会出现三段，第二个目标 $C(k)+2$ 单独贡献的三段数渐近于 $`0.00000176246919966X^{1/4}\log X`$。全部目标三段数的精确阶仍待确定。

## 英文定理与证明

| 研究问题 | 证明与范围 |
|---|---|
| 两个跳点和所有稳定尾项 | [I](01-stable.md) 给出独立手证和总和最小的尾项。[零分平台](01-zero.md)、[一分尾项](01-one.md)给出全部图型。一分尾项有 14 种固定图及 5 个任意重数族，两个图的最低代价只能逼近。 |
| 联合变化的 $k,c,u$ | [II](02-transition.md) 给出充分大行的精确候选、相位分布和误差至多 3 分的简式。主值 $1,\sqrt2,\sqrt3,2,\sqrt5,\sqrt6,\sqrt7$ 均能胜出。[VIII](08-effective.md) 量化了原规则的充分起点。第八节证明加上补足尾项和小行构造的规则全参数有效。 |
| 最后一个例外行 | [III](03-onset.md) 求两种波动尺度、全部聚点、分布与行内上升曲线。[得分图](03-graphs.md)和[全参数判据](03-graph-onset.md)处理并列。[IV](04-last.md)、[有限附录](04-windows.md)、[V](05-inversion.md)给出全参数精确算法。 |
| 原始总和与归一化总和 | [VI](06-original.md) 求原始整数总和首次增分所需平移。[VII](07-discrepancy.md) 研究两种总和的罕见跳变、最大偏差及 $k^{-5/2}$ 过渡层。 |
| 首增与固定小数部分 | [IX](09-first.md) 求使得分首次增加所需的最小增量。[锐界](09-sharp.md)覆盖全部 $u\le\beta_3$ 的行。[X](10-fraction.md)研究 $u-\beta_2$ 与 $\sqrt c$ 同阶、较大或固定时的过渡。 |
| 例外行的密度 | [XI](11-counting.md)求任意固定小数部分和整行的计数、均值次项及算术振荡。[典型计数](11-typical.md)证明 $`\beta_2<u\le\beta_3`$ 时的概率极限。 |
| 最大增益及其位置 | [XII](12-peak.md)证明极值、聚点和固定 $u$ 时的例外。[立方根尺度](12-law.md)、[分布](12-distribution.md)、[临界矩](12-critical.md)、[稀有偏差](12-rare.md)给出随机平移下的细节。 |
| 任意有限行的界 | [XIII](13-growth.md)研究最低质量随平移的增长。[对角估计](13-middle.md)、[需求图转移](13-transfer.md)、[第三主值下界](14-front.md)给出逐个目标分数的排除条件。 |
| 双值解的移动边界 | [XIV A](14-line.md)和[小行补充](14-small.md)证明最优的一次项及 $1/k$ 项。第 2、4 行在未加修正的直线上有两处二元例外。 |
| 第三主值何时胜出 | [XV](15-line.md)和[标签替换](15-replacement.md)求边界外的窄带。[XVI](16-boundary.md)和[内部区间](16-interior.md)研究二阶修正，将其归约为具体佩尔轨道的相位判据。 |
| 图的普通取整误差 | [XVII A](17-second.md)手证第二主值首个额外增益的奇偶代价，[B](17-third.md)处理第三主值，[C](17-rounding.md)给出有限行排除条件和三条完整阶梯，[D](17-gap.md)排除一整段误差。 |
| 两组倒数构造何时不够 | [XVIII A](18-fourth.md)给出有限行公式和上界，[B](18-sharp.md)给出三段极限边界、失效密度和固定增益的佩尔构造。 |
| 第 45 行起的直接证明 | [XIX A](19-main.md)同时估计紧边的普通得分与平移所需的总和增量。局部证明依次处理[第二根](19-two.md)、[第三根](19-three.md)、[第四与第八根](19-even.md)、[第五根](19-five.md)、[第六根](19-six.md)、[第七根](19-seven.md)。 |
| 行内跳数与恰取数 | [XX A](20-hits.md) 处理并列最优解、交错和截断。[B](20-law.md) 给出联合分布、累积计数以及 $X\asymp c^{-3}$ 的第二次计数过渡。[C](20-mean.md) 认证积分常数，[D](20-local.md) 求每种整数跳幅出现多少次。[窗口](20-window.md)与[全区间](20-full.md)证明线性修正仍有算术振荡。[G](20-query.md) 给出压缩查询。 |
| 哪一行跳得最多 | [XXI A](21-collisions.md) 把重合情况归约到分离格点，[B](21-max.md) 求三个极值，[C](21-local.md)刻画接近极值的行。[D](21-rates.md) 给出收敛速度、两端概率和矩，[E](21-large.md)求非单位跳数的加法上极限。 |
| 跳幅与原题漏值 | [XXII](22-height.md) 给出最大跳幅的主项、通常取整公式及极限集判据。[XXIII](23-zero.md) 证明原题漏值在所有正平移下保持，求右极限恰取数和跳数的二阶项。 |
| 同一目标的多段恰取 | [XXIV A](24-count.md) 给出总数的对数修正与两段数的主项，[B](24-pairs.md) 计两个主值同时命中的目标，[C](24-constants.md) 认证积分常数。[XXV A](25-products.md) 构造三段恰取的目标，[B](25-determinant.md) 给出行列式估计，[C](25-two.md) 解出每行前两个目标，[D](25-equal.md) 讨论三种偏移相同的情况，[E](25-grouped.md) 改进一般上界。 |
| 给定总和的全部最优图 | [XXVI A](26-graphs.md)给出连通分支、对所有总和的有限程序、$`k\ge10^{12}`$ 的显式分类和极限形状。[B](26-mixed.md)处理五个混合族，[C](26-four.md)处理第四根，[D](26-ordinary.md)与[E](26-extra.md)处理普通和额外整数标签和。 |
| 哪个总和上最优图最多 | [XXVII A](27-peak.md)给出主项、26 行算法与典型分布，[B](27-returns.md)给出候选行的间距。[C](27-two.md)、[D](27-three.md)处理第二、第三根并列，[E](27-sparse.md)和[H](27-determinant.md)证明稀疏性。[F](27-pell.md)与[G](27-cluster.md)处理佩尔轨道、上极限与聚点集。 |
| 固定最优图所需的正值种数 | [XXVIII](28-lists.md)汇总五值锐界、有限表和各列同时可取数。分证见[第二根](28-two.md)、[第三根](28-three.md)、[第四根](28-four.md)、[第五根](28-five.md)、[第六、七根](28-high.md)。 |

## 依赖与未决范围

临界值、稳定尾项分类、$`u\le\beta_3`$ 的值公式均有手证。最小稳定起点和跨行首增的有限部分使用整数或有理数核验。大行精确公式的普通取整分类用到仓库旧证明，入口在第二篇第三节。第八篇第五至八节及第十四篇小行补充列出同一研究目录下采用的独立证明和数值核验。较强的计数误差及第十六篇的部分相位判据使用[施密特子空间定理](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3)。

第十九篇从第 45 行起直接证明正向极值，不依赖反向分类。第二十六篇的显式图分类另用了相邻研究线的[总和估计](../inverse/seven-rows.md)、[主块](../inverse/maxgain/first-anchor.md)、[混合尺度](../inverse/maxgain/mixed-rescaling.md)和[整数分类](../inverse/maxgain/integer-catalogue.md)。第二十四、二十五篇沿用[恰取集合分支定理](../inverse/sharp/exact-components.md)。第二十七篇稀疏并列的分离使用子空间定理。第二十八篇的短表和五值界对充分大行一致成立，不能把前文的 $10^{12}$ 直接当作短表的生效阈值。

图数峰值的上极限仍含算术问题。扣除主项和 $\mathcal C=8.3873329327\ldots$ 后，上极限落在 $`[b,3]\cup[3+b,5]`$，$`b=2/3+2\nu/(\lambda_0+\nu)`$。是否落入第二段，等价于[指定佩尔序列](27-pell.md)是否无穷多次命中特定区间。额外标签和的并列行是否无穷多也未确定。

**指定佩尔轨道究竟选中哪些二阶系数仍待确定。** 例如对整行最后一次需要第三主值的平移，第十六篇第三节的下极限只剩 $6.67597114\ldots$ 和 $6.87212356\ldots$ 两种可能。文中没有假定稀疏轨道均匀分布。这不影响任何单个总和或目标的精确求解。

另一个尚未定值的量是 $`\mu=\liminf_{q\to\infty}q\min_{\pm}\{q\sqrt2\pm\sqrt3\}`$，花括号取普通小数部分。第二十二篇证明，最大跳幅减去主项的误差有界当且仅当 $`\mu>0`$。文中没有假定这一条件成立。本文是研究稿，其中的计算机辅助证明已做复算，尚未经外部同行评审。

## 复现与查询

在本目录的 PowerShell 中运行，使用 Python 3.10 或更新版，无需第三方库。前四条分别查询极值与得分图稳定起点、归一化总和、全局首增和原始总和。总和和平移可用分数或有限小数。总和查询也接受 $`c=0`$。

```powershell
python -B shifted.py onset 1/65
python -B shifted.py row 202 999/1000 1/65
python -B shifted.py first 2/1683
python -B shifted.py original 50 1/65

python -B two_value.py
python -B finite_moments.py
python -B window.py
python -B pell_phase.py
python -B gaps.py
python -B graph_last.py
python -B shifted.py verify

python -B root_two.py
python -B root_three.py
python -B root_five.py
python -B phase.py
python -B crosscheck.py
```

计算器对构造按“重数、归一化坐标的平方”压缩，用精确算术重验实际总和与得分。正向与原始总和查询均给出精确值和一个构造。原题查询和部分上界使用[原题 52 族及特例 213](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)。

第二组七条核验分别覆盖 38 段阈值和 16 项修正、两轮 1,031 与 154 组计数、两轮 87,414 与 307,890 个区间、佩尔相位及等号排除、四个相位禁区、图起点的 58,344 个区间与 523 组计数、448,139 个标签列表及 236 组模板与余数对照。

上方最后五条先核验第二、第三、第五根的局部分类，再核验四组权重、第七根的 6,380 个整数和最后的 6,823 个区间，最后一条独立对照 448 个固定尾项总和、60,143 个整数标签总和和 1,218 组反问题的最小总和两侧的正向得分。第四根按[第十九篇 D](19-even.md)列出的参数复用原题证书。交叉对照需要保留相邻的 `inverse` 目录。所有核验都要保留 Python 断言。

下方第一条逐个列出两格精确重合的实例。第二条报告第 58,614 行的四个统计量，第三条直接读取万亿行的第 123 跳。输出 `T` 是归一化总和，`H` 是本行最大跳幅，`last` 是行末左极限，`runs` 是压缩段数。若跳数很多，宜用 `--at` 指定序号。`--hits` 只用于正平移，它与 `--inverse` 均需要相邻的 `inverse` 目录。

```powershell
python -B jumps.py 62 6/23765 --list --hits
python -B jumps.py 58614 1/3435600996 --hits
python -B jumps.py 1000000000000 1/1000000000000 --at 123

python -B jump_short.py
python -B jump_mean.py
python -B jump_max.py
python -B jumps.py verify --inverse
python -B components.py
```

前四项复核依次检查 69 个端点修正与 54 个短块大跳、18 个宽度为 $10^{-24}$ 的积分常数区间、三组各 586 种主值次序、63 行的 5,918 次逐项跳跃和另一次 74 行共 771 次的反问题的最小总和对照。最后一项把重复恰取、两段恰取、两者之和及第二目标三段恰取的系数分别夹在宽度 $10^{-20}$ 的区间里。第 $10^{50}+3$ 行在 $c=10^{-50}$ 时有 8,377,146,292,161,310,153,071,730 次跳跃，压缩后只需 15 段。

下方前六条复核图的候选与有限表。第七条检查峰值程序，包括九个小行上的逐项比较和三个很小的平移。最后一条输出示例的 26 个候选行，列顺序见程序首行。对给定的有理数 $`0<c\le10^{-6}`$，输出是图数峰值的可证下界。对充分小的正平移，第二十七篇证明它等于真实峰值，尚无显式生效阈值。

```powershell
python -B graph_templates.py
python -B lowlist-graphs.py
python -B threelist_search.py
python -B fourlist.py
python -B fivelist.py
python -B highlist.py
python -B graph_peak.py verify
python -B graph_peak.py 1/1000000 --list
```
