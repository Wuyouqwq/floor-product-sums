# 从原题向两边走，什么时候第一次换掉 1？

[研究稿首页](README.md) · [随机抽一对坐标的恒等式](scale.md) · [固定扣减](rigidity.md)

固定实数 $`\lambda`$，令 $`t\to\infty`$。对任意有限个非负实数、总和为 $`t`$，逐对计

```math
f_{t,\lambda}(u)=\max(0,\lfloor u-\lambda/t\rfloor).
```

把最高分记为 $`G_\lambda(t)`$。$`\lambda=0`$ 是原题，$`\lambda<0`$ 对应项目中的正平移，$`\lambda>0`$ 是扣减。只讨论 $`t>|\lambda|`$。

## 定理

```math
\boxed{\ \liminf_{t\to\infty}\frac{t^2/2-G_\lambda(t)}t
=\min_{d=1,2,\ldots}\left(\frac{\sqrt d}{2}+\frac{\lambda}{2d}\right)=:L(\lambda).\ } \tag{1}
```

这个下极限刻画所有足够大的实数总和中，最有利的一批能做到什么程度。它不保证每个总和都能达到右端。

定义

```math
\lambda_d=\frac{d(d+1)}{\sqrt d+\sqrt{d+1}}\quad(d\ge1),\qquad
\lambda_0=-\infty .
```

当 $`\lambda_{d-1}<\lambda<\lambda_d`$ 时，唯一获胜的是 $`d`$。在 $`\lambda=\lambda_d`$ 处恰有 $`d,d+1`$ 两个获胜者。第一道分界为 $`2(\sqrt2-1)\approx0.828427`$。

**刚性。** 沿任何实现 (1) 下极限的向量序列，每行都可以选一个获胜标签 $`d`$，使得对每个固定 $`\epsilon>0`$，该行中 $`|x_i-\sqrt d|>\epsilon`$ 的坐标所占的总量比例趋于零。即使在分界点上，也不能让两种获胜大小各承载一个正比例的总量。允许随行切换。

## 证明

沿用[抽样恒等式 (*) 和不等式 (**)](scale.md)。在得分为 $`d\ge1`$ 的一段，函数

```math
\ell_t(u)=\frac{\sqrt u}2+\frac t2(1-d/u)
```

严格递增。因此这一段的最低代价在 $`u=d+\lambda/t`$ 处，等于

```math
L_{t,d}=\frac{\sqrt{d+\lambda/t}}2+\frac{\lambda}{2(d+\lambda/t)}.
```

零分段的下确界为 $`t/2`$。对固定 $`\lambda`$，所有足够大的 $`t`$ 只需比较有界多个 $`d`$，因为 $`L_{t,d}`$ 随 $`d\to\infty`$ 一致趋于无穷。因此 $`L_t=\inf_{u>0}\ell_t(u)=L(\lambda)+O_\lambda(t^{-1})`$。由 (**) 得到

```math
t^2/2-G_\lambda(t)\ \ge\ tL(\lambda)-O_\lambda(1).
```

反过来，任选获胜的 $`d`$。对每个充分大的整数 $`n`$，解

```math
z_n^2=d+\frac{\lambda}{n z_n},\qquad z_n\to\sqrt d .
```

存在性可对 $`z^3-dz=\lambda/n`$ 使用介值定理，左边在 $`\sqrt d`$ 附近严格递增。取 $`t_n=n z_n`$ 和 $`n`$ 个 $`z_n`$，恰得 $`d\binom n2`$ 分，且

```math
\frac{t_n^2/2-d\binom n2}{t_n}=\frac{d}{2z_n}+\frac{\lambda}{2z_n^2}\longrightarrow L(\lambda).
```

这就证明了 (1)。相邻两条直线的交点为 $`\lambda_d`$，而 $`\lambda_d^{-1}=1/(d\sqrt{d+1})+1/((d+1)\sqrt d)`$ 严格递减。因此相邻比较已决定全局最小值。

## 为什么打平时仍然不能混用

沿达到下极限的序列，用 $`x_i/t`$ 为概率独立抽两次，记抽到的下标为 $`I,J`$，值为 $`X,Y`$。因为 $`\ell_t\ge L_t`$ 且 $`L_t=O_\lambda(1)`$，由 (*) 得

```math
\sum_i x_i^3/(2t^2)=\mathbb E[\mathbf1_{\{I=J\}}X/2]=O_\lambda(1).
```

柯西不等式给出 $`\Pr(I=J)=\sum x_i^2/t^2\le(\sum x_i^3/t^3)^{1/2}=o(1)`$。于是 (*) 中非对角项超出 $`L_t`$ 的总期望趋于零。特别地，

```math
\ell_t(XY)-L_t\longrightarrow0,\qquad \sqrt X-\sqrt Y\longrightarrow0
```

均依概率成立。第一式迫使 $`XY`$ 到获胜整数集合的距离趋于零。确实，零分段和无界的标签代价趋于无穷，有限个非获胜标签有固定正差距；对固定获胜标签 $`d`$，只要离开左端固定正距离，代价就随 $`t`$ 趋于无穷。

结合第二式，$`(X,Y)`$ 依概率靠近有限点集 $`\{(\sqrt d,\sqrt d):d\text{ 获胜}\}`$。在两个获胜值周围各取一个互不相交的小邻域。若两个邻域所占质量分别为 $`p_1,p_2`$，则独立抽到不同邻域的概率为 $`2p_1p_2\to0`$，且 $`p_1+p_2\to1`$。选质量较大的那个即可。任意更小的固定邻域也满足同一结论，因为落在两个更小邻域之外的质量趋于零。

## 两种尺度相接的地方

若先固定 $`\lambda`$ 让 $`t`$ 趋于无穷，再让 $`\lambda\to+\infty`$，获胜标签满足 $`d\sim(2\lambda)^{2/3}`$，且 $`L(\lambda)\sim3(2\lambda)^{1/3}/4`$。这与[固定扣减 $`a`$ 的主项](rigidity.md)在量纲上吻合。两个极限的顺序不同，不能用 (1) 直接代入 $`\lambda=at`$ 来证明固定扣减的结论。

仍然值得问的是，在任意固定的 $`\lambda>0`$ 下，若总和 $`t`$ 从 $`[T,2T]`$ 均匀抽取，$`(t^2/2-G_\lambda(t))/t`$ 有怎样的极限分布？下极限只记录了最便宜的那一批总和。
