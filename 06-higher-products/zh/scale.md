# 每一分越来越便宜时，应该把总量分成多少份？

[研究稿首页](README.md) · [临界尺度](critical.md) · [常数扣减的精细估计](rigidity.md)

取非递减函数 $`f:[0,\infty)\to\mathbb Z_{\ge0}`$，满足 $`f(0)=0`$ 和 $`f(u)\le u`$。对任意有限个非负实数，记

```math
F_f(t)=\max_{\sum x_i=t}\sum_{i<j}f(x_ix_j).
```

所有可行得分都是 $`[0,t^2/2]`$ 中的整数，所以最大值存在。只讨论 $`t\to\infty`$。

## 一条定律

把一对数的相对损失记成 $`h(u)=1-f(u)/u`$，其中 $`u>0`$。假设

1. 对每个有限的 $`B>0`$，有 $`\inf_{0<u\le B}h(u)>0`$。
2. 存在 $`a,\gamma>0`$，使 $`\liminf_{u\to\infty}u^\gamma h(u)=a`$。
3. 对每个趋于无穷的实参数 $`v`$，都能选到 $`u=u(v)`$，满足 $`u/v\to1`$ 且 $`u^\gamma h(u)\to a`$。

第三条只要求在每个大尺度附近有足够好的乘积，不要求整个台阶上的损失一致。令

```math
s=(2\gamma a t)^{1/(2\gamma+1)}.
```

**定理。** 有

```math
\boxed{\ \frac{t^2}{2}-F_f(t)\sim\frac{2\gamma+1}{4\gamma}\,t s\ }.
```

取约 $`t/s`$ 个等大的数并用一项补足余量，便能达到这个渐近式。这里要把等项的平方选在第三条给出的好位置。

反过来，对任何达到这一渐近式的向量，以及任意固定 $`\epsilon>0`$，都有

```math
\frac1t\sum_{|x_i/s-1|>\epsilon}x_i\longrightarrow0.
```

所以几乎全部总量都分给了大小约为 $`s`$ 的坐标。这个结论按质量计数，容许另有许多极小的坐标。

## 例子

低于第一道门槛得零分。令第 $`k`$ 分的门槛为 $`b_k=k+a k^\theta`$，其中 $`0<a<1`$，$`\theta<1`$。达到门槛 $`b_k`$ 即可得 $`k`$ 分，在相邻门槛之间取已达到的最高分。门槛严格递增，$`b_{k+1}/b_k\to1`$。在左端

```math
b_k^{1-\theta} h(b_k)=a(k/b_k)^\theta\longrightarrow a.
```

在 $`[b_k,b_{k+1})`$ 上，$`h`$ 以及 $`u^{1-\theta}`$ 都不减。故三条假设成立，$`\gamma=1-\theta`$。由此得到

| 门槛 | 单项大小的量级 | 承载主要总量的项数的量级 | 损失的量级 |
|---|---|---|---|
| $`k+a/k`$ | $`t^{1/5}`$ | $`t^{4/5}`$ | $`t^{6/5}`$ |
| $`k+a`$ | $`t^{1/3}`$ | $`t^{2/3}`$ | $`t^{4/3}`$ |
| $`k+a\sqrt k`$ | $`t^{1/2}`$ | $`t^{1/2}`$ | $`t^{3/2}`$ |

原题在每个正整数处都能零损失地得分，第一条假设即告失效。原题可用 $`\lfloor t\rfloor`$ 个 1 取得距 $`t^2/2`$ 仅 $`O(t)`$ 的分数。这解释了为什么任意固定的正扣减都能改变指数，即使门槛只提高 $`a/k`$。

## 达到主项的构造

先证 $`f(u)/u\to1`$。固定 $`0<\eta<1`$，由第三条在 $`(1-\eta)u`$ 附近选到 $`w\sim(1-\eta)u`$，则对大 $`u`$ 有 $`w\le u`$，且 $`f(u)\ge f(w)\sim w`$。让 $`\eta`$ 下降到零即可。由此

```math
\sup_{0\le w\le U}(w-f(w))=o(U).
```

在 $`s^2`$ 附近选第三条给出的 $`u`$，令 $`z=\sqrt u`$。取 $`m=\lfloor t/z\rfloor`$ 个 $`z`$ 及余数 $`b=t-mz`$。总损失恰为

```math
\frac{mz^2+b^2}{2}+\binom m2 u h(u)+m(bz-f(bz)).
```

第一项等价于 $`ts/2`$，第二项等价于 $`a t^2/(2s^{2\gamma})=ts/(4\gamma)`$，最后一项是 $`o(ts)`$。这给出了所需的损失上界。

## 把损失写成随机抽一对坐标的代价

下面的恒等式不要求前三条假设，甚至容许 $`f(u)>u`$，因此也适用于[向两个方向平移的临界尺度](critical.md)。

以概率 $`x_i/t`$ 独立抽取下标 $`I,J`$，令 $`X=x_I`$、$`Y=x_J`$。记 $`D=t^2/2-\sum_{i<j} f(x_i x_j)`$。展开期望即得

```math
\frac Dt=\mathbb E\left[\frac{X+Y}{4}
+\mathbf 1_{\{I\ne J\}}\frac t2\left(1-\frac{f(XY)}{XY}\right)\right]. \tag{*}
```

第一项的期望恰为 $`\sum_i x_i^2/(2t)`$。零坐标不会被抽中。在 $`I\ne J`$ 时，括号内等于

```math
\ell_t(XY)+\frac{(\sqrt X-\sqrt Y)^2}{4},\qquad
\ell_t(u)=\frac{\sqrt u}{2}+\frac t2\left(1-\frac{f(u)}u\right).
```

所以，从一对数改为只看它们的乘积时，丢掉的恰是一个平方。令 $`L_t=\inf_{u>0}\ell_t(u)`$，并假设它是有限的。对 $`I=J`$ 单独结算，得到

```math
\boxed{D\ge tL_t+\frac1t\sum_i x_i^2(x_i/2-L_t)
\ \ge\ tL_t-\frac{(L_t)_+^2}{2}.} \tag{**}
```

最后一步用 $`x(x/2-L_t)\ge-(L_t)_+^2/2`$。如果 $`f`$ 是阶梯函数，$`f(u)=d`$ 的区间内 $`\ell_t`$ 严格递增，所以只需比较各段的左端值或右极限。

## 定理的下界与集中性

回到前三条假设。令 $`w=\sqrt u/s`$。在第三条提供的好位置试 $`u\sim s^2`$，可知 $`L_t=O(s)`$。反过来，凡 $`\ell_t(u)=O(s)`$，必有 $`u\to\infty`$，否则第一条与 $`s=o(t)`$ 矛盾。由第二条和 $`\ell_t`$ 的两项得 $`w`$ 有界且远离零，并且

```math
\frac{\ell_t(u)}s\ge\frac w2+\frac{1-o(1)}{4\gamma w^{2\gamma}}.
```

右边的极限函数在 $`w=1`$ 处唯一取到最小值 $`(2\gamma+1)/(4\gamma)`$，好位置也给出相同上界。因此 $`L_t\sim (2\gamma+1)s/(4\gamma)`$。由 (**) 及 $`s^2=o(ts)`$ 得到定理的下界。

若某列向量达到这一渐近式，则 $`\Pr(I=J)=\sum_i x_i^2/t^2\le 2D/t^2=o(1)`$。由 (*) 和 (**) 中第一步丢掉的非负项，其在 $`I\ne J`$ 上的期望满足

```math
\mathbb E\left[\mathbf 1_{\{I\ne J\}}
\left(\ell_t(XY)-L_t+\frac{(\sqrt X-\sqrt Y)^2}4\right)\right]=o(s).
```

由唯一极小点可知，凡 $`|\sqrt u/s-1|\ge\epsilon`$，$`\ell_t(u)-L_t`$ 都至少为 $`c_\epsilon s`$，对充分大的 $`t`$ 成立。否则可取违反此式的序列，和上一段的极小值分析矛盾。于是 $`\sqrt{XY}/s\to1`$ 且 $`(\sqrt X-\sqrt Y)/\sqrt s\to0`$，均为依概率收敛。两个非负数的积趋于 1 且差趋于 0，故 $`X/s\to1`$ 依概率成立。这恰是所需的按质量计的集中性。
