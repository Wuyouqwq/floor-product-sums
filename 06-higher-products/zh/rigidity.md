# 从任意实向量到一个整数的搜索

[研究稿首页](README.md) · [整数行的三种结果](arithmetic.md) · [半单位扣减](half.md)

以下固定 $`a>0`$，允许任意有限个非负实数，令

```math
f_a(u)=\max(0,\lfloor u-a\rfloor),\qquad
F_a^-(t)=\max_{\substack{n\ge1,\ x_i\ge0\\ \sum_{i=1}^n x_i=t}}\sum_{i<j} f_a(x_i x_j).
```

采用尺度参数 $`N=(t^2/(2a))^{1/3}`$，故 $`t=N\sqrt{2aN}`$。这里 $`N`$ 可以是实数。记

```math
B(n)=\frac{t^2}{2n}+\frac{a n(n-1)}2,\quad
A=\frac{t^2}2-B(N)=\frac a2 N(N-1)(2N-1),\quad E=A-F_a^-(t).
```

$`N`$ 为正整数时 $`E\ge0`$。对一般实数 $`N`$，下文给出 $`E\ge-a/4`$。本文所有渐近式均指 $`N\to\infty`$，隐含常数允许依赖固定的 $`a`$。

## 1　结论

对所有固定 $`a>0`$，有 $`E=o(N)`$。换回 $`t`$，得到

```math
F_a^-(t)=\frac{t^2}{2}
-\frac{3}{4}(2a)^{1/3}t^{4/3}
+\frac a2\left(\frac{t^2}{2a}\right)^{1/3}
+o_a(t^{2/3}).
```

若 $`a=p/q`$ 为既约正分数，定义

```math
r=qd+p-2pN,\qquad z_d=\sqrt{d+a},\qquad
M=\min_{d\in\mathbb Z_{\ge1}}
\left[\frac{3r^2}{32pq}+\frac Nq\{qt z_d\}\right].
```

花括号表示 $`[0,1)`$ 中的分数部分，必须保留方向。则

```math
\boxed{\quad M=O_a(N^{5/6}),\qquad
E=M+O_a\left(\sqrt N+\frac{M^{3/2}}{\sqrt N}\right).\quad} \tag{1}
```

当 $`M/\sqrt N\to\infty`$ 时，这就确定了 $`E`$ 的等价量。在 $`M`$ 很小时，下面的结构引理比式 (1) 更有用。对于整数 $`N`$，另见[三分律](arithmetic.md)。

## 2　损失的精确拆分

一对数若得零分，可把两项合并。它们对任何第三项的得分之和不会下降，因为 $`f_a(u+v)\ge f_a(u)+f_a(v)`$。两边原来都得正分时用取整的超可加性和 $`a>0`$，否则用单调性。反复合并并去掉零，便能选到一个最优向量，其中每对都得正分。大 $`t`$ 时至少有两项。以下讨论这样的向量，不对合并前的项数作断言。

若其长度为 $`n`$，记 $`\mu=t/n`$，$`V=\sum_i(x_i-\mu)^2`$，$`r_{ij}=\{x_i x_j-a\}`$，$`R=\sum_{i<j}r_{ij}`$。直接展开得

```math
E=B(n)-B(N)+\tfrac12 V+R,\qquad
B(n)-B(N)=a(n-N)^2\left(\frac Nn+\frac12\right)-\frac a2(n-N). \tag{2}
```

当 $`N`$ 为整数时右端第二式非负，且只在 $`n=N`$ 时为零。对一般 $`N`$，它至少为 $`a(n-N)^2/4-a/4`$。若不截断，直接给每对计 $`\lfloor x_ix_j-a\rfloor`$，最大值也相同。截断只会提高得分，而上述合并后的最优向量两种计分完全一致。

## 3　构造。让大量互相作用的数对只损失一点点

选 $`z=\sqrt{d+a}\asymp\sqrt N`$，$`d`$ 为正整数。取 $`n\le t/z`$，使 $`t/z-n`$ 有界。记

```math
u=tz-nz^2,\quad \delta=\{u\}=\{tz-na\},\quad
c=\lceil z\rceil,\quad j=\lfloor u/c\rfloor,\quad b=u-jc.
```

从 $`n`$ 个 $`z`$ 出发，把 $`j`$ 个各增加 $`c/z`$，再把另一项增加 $`b/z`$。总和恰为 $`t`$。由于 $`0\le u=O(N)`$，只改动 $`O(\sqrt N)`$ 项，故 $`V=O(\sqrt N)`$。

- 两个未动项之间及未动项与增加 $`c/z`$ 的项之间，取整余数全为零。
- 两个都增加 $`c/z`$ 的项之间，余数为 $`c^2/z^2-1=O(N^{-1/2})`$，因为 $`1\le c^2/z^2<2`$。这样的对有 $`O(N)`$ 个。
- 最后一项对未动项的余数为 $`\delta`$，对其他改动项的总余数为 $`O(\sqrt N)`$。

由 (2) 得

```math
E\le B(n)-B(N)+n\delta+O(\sqrt N). \tag{3}
```

若 $`a`$ 无理，取 $`d`$ 为离 $`2aN-a`$ 最近的整数。对任意固定 $`\epsilon>0`$，总能在 $`\lfloor t/z\rfloor`$ 及其前面有界多个整数中选 $`n`$ 使 $`\delta<\epsilon`$。的确，抽屉原理给出 $`j_0`$ 使 $`0<\|j_0a\|_{\mathbb R/\mathbb Z}<\epsilon`$，沿步长 $`j_0`$ 退到转满一圈即可。此时 $`n=N+O_{a,\epsilon}(1)`$，先令 $`N`$ 趋于无穷再令 $`\epsilon`$ 趋于零，得到 $`E=o(N)`$。

若 $`a=p/q`$，在 $`\lfloor t/z\rfloor`$ 起往前连续 $`q`$ 个整数中，可以取到 $`\delta=\{qtz\}/q`$。给定 $`r=qd+p-2pN=o(\sqrt N)`$，有

```math
\frac tz=N\left(1+\frac{r}{2pN}\right)^{-1/2}
=N-\frac r{4p}+O_a(r^2/N).
```

代回 (2)、(3)，得

```math
E\le \frac{3r^2}{32pq}+\frac Nq\{qtz\}+O_a(\sqrt N). \tag{4}
```

## 4　任意实数 $`N`$ 的有理扣减。寻找一个好的 $`d`$

设 $`H=N^{1/3}`$。先取最近的 $`d_0`$ 使 $`|r_0|=|qd_0+p-2pN|\le q/2`$，再试 $`d=d_0+16p j`$。对 $`0\le j\le 6H`$，以 $`r=r_0+16pqj`$ 展开

```math
qtz=2pN^2+\frac{Nr}{2}-\frac{r^2}{16p}
+\frac{r^3}{64p^2N}+O_a(r^4/N^2). \tag{5}
```

二次项中 $`j^2`$ 的系数为整数。舍掉整数，再把三次项中含 $`r_0`$ 的各项吸收入误差，得到

```math
qtz\equiv\beta+\alpha j+\lambda j^3/N+O_a(H^{-1})\pmod1,
\qquad \lambda=64p q^3.
```

由抽屉原理取整数 $`1\le l\le\sqrt H`$ 及 $`v`$ 满足 $`|l\alpha-v|\le 2/\sqrt H`$。令 $`j=l i`$，$`m=\lceil H/l\rceil`$。在 $`0\le i\le3m`$ 上考察

```math
G(i)=\beta+(l\alpha-v)i+\lambda l^3 i^3/N.
```

相邻值之差为 $`O_a(H^{-1/2})`$，而
$`G(3m)-3G(2m)+3G(m)-G(0)=6\lambda(lm)^3/N\ge6\lambda`$。
故值域跨度至少 $`6\lambda/4>2`$。在最大最小值之间选一条形如整数加 $`2C_a/H`$ 的水平线，$`C_a/H`$ 控制上面的展开误差。沿相邻点找一次跨越，取线上方的那个点。即使计入展开误差，仍有 $`0\le\{qtz\}=O_a(H^{-1/2})`$。

由此 $`M=O_a(N^{5/6})`$。其最小值存在，因为第一项随 $`d`$ 趋于无穷。最小点满足 $`r=O_a(N^{5/12})`$，可用 (4)，所以 $`E\le M+O_a(\sqrt N)=o(N)`$。

## 5　结构引理。为什么绝大多数边必须得同一分

令 $`W=1+\max(E,0)=o(N)`$。由 (2) 得 $`n=N+O(\sqrt W)`$，$`V+R=O(W)`$。以下证明存在正整数 $`d`$ 和 $`z=\sqrt{d+a}`$，以及一个含 $`m=n-O(\sqrt{NW})`$ 项的集合 $`C`$，满足

```math
\begin{gathered}
\lfloor x_i x_j-a\rfloor=d\quad(i,j\in C,\ i\ne j),\qquad
\sum_{j\in C}|z(x_j-z)|=O(W/N),\\
|t-nz|=O(W),\qquad
R\ge m\{tz-na\}-O(W/N). \tag{6}
\end{gathered}
```

**四点差分。** 删去 $`|x_i-\mu|>1/10`$ 的点，以及所有 $`r_{ij}>1/100`$ 的边的端点。共删去 $`O(W)`$ 个点，留下集合 $`I`$。在 $`I`$ 内取四个互异指标，有

```math
(x_i-x_j)(x_k-x_l)=r_{ik}-r_{il}-r_{jk}+r_{jl}.
```

两边相差一个整数，且绝对值分别不超过 $`0.04`$，故相等。记 $`S=\sum_{i,j\in I}|x_i-x_j|`$。上式取绝对值并求和，每条余数至多出现 $`O(N^2)`$ 次。$`S^2`$ 中指标重复的项总计 $`O(NS)`$，因为固定第一对后第二对只剩 $`O(N)`$ 种选择，且差有界。于是

```math
S^2=O(N^2 W+NS),\qquad S=O(N\sqrt W).
```

因此存在 $`c_0\in\{x_i:i\in I\}`$ 满足 $`\sum_I|x_i-c_0|=O(\sqrt W)`$。保留 $`|x_i-c_0|\le\eta/\sqrt N`$ 的点构成 $`C`$，只再删去 $`O_a(\sqrt{NW})`$ 个点。取固定的充分小的 $`\eta=\eta(a)>0`$，使这些点的两两乘积变化不到 $`1/2`$。所有余数都不超过 $`1/100`$，所以它们的整数得分相同，记为 $`d`$。有 $`z=\sqrt{d+a}\sim\sqrt{2aN}`$，在 $`C`$ 上 $`u_j=z(x_j-z)=O(1)`$。

**把主群的中心钉在门槛上。** 对所有下标定义 $`u_i=z(x_i-z)`$。记 $`U=\sum_C u_j`$，$`Q=\sum_C u_j^2`$。在 $`C`$ 中至多一项 $`u_j`$ 为负。若该项为 $`-b`$，其他各项至少为 $`b/(1-b/z^2)\ge b`$，因为每对乘积至少为 $`z^2`$。所以 $`U\ge0`$ 且 $`\sum_C|u_j|\le(1+2/(m-2))U`$。主群内部的总余数为

```math
R_{CC}=(m-1)U+\frac{U^2-Q}{2z^2}.
```

由 $`Q=O(U)`$ 知 $`U=O(W/N)`$，这证明了 (6) 的第一行。由 $`\sum_C|x_i-c_0|=O(\sqrt W)`$ 再得 $`|c_0-z|=O(\sqrt W/N)`$。在 $`I`$ 外，柯西不等式给出 $`\sum_{i\notin I}|x_i-\mu|=O(W)`$，且 $`|c_0-\mu|\le 1/10`$。合并三部分即得 $`\sum_i|x_i-z|=O(W)`$，特别是 $`|t-nz|=O(W)`$。

**分数部分为什么只能从一侧接近。** 全部 $`x_i/z=O(1)`$，因为 $`V=O(W)`$。对任意 $`i`$ 和 $`j\in C\setminus\{i\}`$ 有

```math
r_{ij}=\{u_i+(x_i/z)u_j\}.
```

取其中余数最小的 $`j`$，它的余数为 $`O(W/N)`$，故 $`u_i`$ 到最近整数的距离为 $`O(W/N)`$。写 $`u_i=p_i+v_i`$，$`p_i`$ 是最近整数，$`v_i=O(W/N)`$。在 $`C`$ 内有 $`p_i=0`$。

对每个 $`i`$，除去 $`r_{ij}>1/2`$ 的 $`O(W)`$ 个 $`j`$，仍可在 $`C\setminus\{i\}`$ 中选到 $`|u_j|=O(U/N)`$ 的一项。由于 $`v_i+(x_i/z)u_j=o(1)`$ 且它的分数部分不大于 $`1/2`$，该数必非负。因此 $`v_i\ge-O(U/N)`$。于是

```math
L=\sum_i v_i\ge U\big(1-O((n-m)/N)\big)\ge0,\qquad
L\ge\{L\}=\{tz-na\}.
```

最后，对所有 $`j\in C`$ 和 $`i\ne j`$ 用 $`r_{ij}\ge v_i+(x_i/z)u_j`$，因为右边小于 1。求和时扣除重复的 $`R_{CC}`$，得到

```math
R\ge mL+(t/z-m-1)U-\frac{U^2+Q}{2z^2}
\ge m\{tz-na\}-O(W/N).
```

最后一步用 $`t/z\ge\sum_C x_j/z=m+U/z^2`$。这证明了 (6)。只知道到最近整数的距离很小，无法推出这一方向的估计。

## 6　完成一维化

回到 $`a=p/q`$。由 $`|t-nz|=O(W)`$ 和 $`n=N+O(\sqrt W)`$，先得 $`z^2-2aN=O(\sqrt W)`$，因而 $`r=O_a(\sqrt W)`$。展开 $`t/z`$ 得

```math
n=N-\frac{r}{4p}+O_a(W/\sqrt N).
```

由 (2) 和 (6)，

```math
\begin{aligned}
B(n)-B(N)&=\frac{3r^2}{32pq}
       +O_a(\sqrt W+W^{3/2}/\sqrt N),\\
R&\ge \frac Nq\{qtz\}-O_a(W^{3/2}/\sqrt N).
\end{aligned}
```

第二行用到 $`\{tz-na\}\ge\{qtz\}/q`$ 和 $`\{tz-na\}=O_a(W/N)`$。相加可得 $`M\le E+O_a(\sqrt W+W^{3/2}/\sqrt N)`$。再用第 4 节已证的 $`E\le M+O_a(\sqrt N)`$ 消去 $`W`$，便得 (1)。
