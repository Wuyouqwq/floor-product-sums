# 当 $`t/r`$ 趋于无穷时的整数标签与半项

写 $`h=r-1`$，$`r\ge3`$，$`z=r/t\to0`$。本稿的常数不随 $`r,t`$ 变化。第 1 节是独立的抽样引理，供[主群集中](linear_bulk.md)使用。第 2 节起接收该稿的结论，再用[连续得分比较](linear_saddle.md)证明标签二阶矩与半项计数。主群允许微小的带符号偏差，控制的是**偏差总和**及随机子组的偏差，无须先断言每个坐标都在格点右侧。

## 1　主群的非负偏差与小样本估计

设有 $`n`$ 个实数 $`y_i`$，$`r/n\asymp z`$。记 $`Y_j`$ 为其中均匀无放回抽取 $`j`$ 项之和。假设
```math
 \mathbb P(Y_r<0)=O(z).
 \tag{1}
```

**引理一。** 至多删去 $`O(1)`$ 个坐标后，以同一记号表示余下总体和抽样和，令 $`\mu=\mathbb E Y_r`$，则
```math
 \mu\ge0,\qquad
 \max_{0\le j\le r}\mathbb E|Y_j|\le C\mu,\qquad
 \sum_i y_i^2\le C(\mu/z)^2,\qquad
 \min_i y_i\ge-C\mu.
 \tag{2}
```
删除规则为删去所有满足 $`\mathbb P(Y_r<0\mid i\text{ 被抽中})\ge1/3`$ 的坐标。此后还可任意删去 $`o(1/z)`$ 项，(2) 对新总体及其新均值仍成立。若初始还有 $`\mathbb E|Y_r|=O(z)`$、$`\max|y_i|=o(1)`$，则每次删除后均有 $`\mu=O(z)`$，且对任意固定 $`c>0`$、$`K>0`$、$`b>0`$，
```math
 \sup_{0\le j\le r}\mathbb E|e^{Y_j}-1|\le C\mu,\qquad
 \sup_{0\le j\le r}\mathbb E[e^{b|Y_j|}\mathbf1_{\{|Y_j|>c\}}]=o(z^K).
 \tag{3}
```

**删除与矩估计。** 写 $`\rho=r/n`$。若一开始有 $`a`$ 个需删除的坐标，只取其中 $`d\le a`$ 个，以容斥前两项对被抽中且负和的事件求并，
```math
 \mathbb P(Y_r<0)\ge d\rho/3-\binom d2\rho^2.
```
由 (1) 得 $`a=O(1)`$，否则取 $`d=\min(a,\lfloor\rho^{-1/2}\rfloor)`$ 即矛盾。总共删去 $`o(1/z)`$ 个坐标后，均匀抽样等同于条件化在没有抽中被删坐标的事件上。该事件概率为 $`1-o(1)`$，即使指定一个保留点被抽中也一样。故 (1) 仍成立，每个剩余坐标满足
```math
 \mathbb P(Y_r<0\mid i\text{ 被抽中})\le1/2 .
 \tag{4}
```
同理，若原有 $`\mathbb E|Y_r|=O(z)`$，删除后也保留。以下 $`n,\rho`$ 均指删除之后。

令 $`b_i=y_i-\mu/r`$，$`\sigma^2=\sum b_i^2`$，$`Z=Y_r-\mu`$。若 $`\sigma=0`$，由 (1) 知 $`\mu\ge0`$，(2) 直接成立。否则由[均匀无放回抽样的二、四阶矩](left_gap.md)式 (8) 和插值，
```math
 \tfrac12\rho\sigma^2\le\mathbb E Z^2\le 2\rho\sigma^2,\qquad
 \mathbb E Z^4\le\rho\sum b_i^4+3\rho^2\sigma^4,\qquad
 \mathbb E|Z|\gtrsim z\sigma .
 \tag{5}
```

**排除负尾承担主要偏差。** 若 $`\mu\ge c_0\mathbb E|Y_r|`$ 对任何固定 $`c_0>0`$ 都不一致成立，可沿反例列令 $`\mu\le o(1)\mathbb E|Y_r|`$。写 $`Y_-=\max(-Y_r,0)`$，则 $`\mathbb E Y_-\gtrsim\mathbb E|Y_r|\gtrsim z\sigma`$。另一方面，
```math
 \mathbb E Y_-\le
 (\mathbb E Z^2)^{1/2}\mathbb P(Y_r<0)^{1/2}
 +|\mu|\mathbb P(Y_r<0)
 \le O(z\sigma)+O(z)\mathbb E|Y_r|.
```
从而 $`|\mu|=O(z\sigma)`$。又
$`\mathbb E[(-Z)_+\mathbf1_{\{Y_r<0\}}]\ge\mathbb E Y_- -|\mu|\mathbb P(Y_r<0)\gtrsim z\sigma`$，由 Hölder 不等式得
```math
 \mathbb E(-Z)_+^4\gtrsim z\sigma^4.
 \tag{6}
```

这迫使某个 $`b_i\le-c_1\sigma`$，其中 $`c_1>0`$ 为固定常数。否则沿子列有 $`\max(-b_i/\sigma)=o(1)`$。把 $`-b_i/\sigma`$ 在 $`-\sqrt z`$ 处从下截断，总增加量至多 $`1/\sqrt z`$。抽样和的均值至多 $`O(\sqrt z)`$，中心化后总体平方和至多 1，最大绝对值为 $`o(1)`$。再用 (5) 的四阶矩上界，中心化抽样和的四阶矩为 $`o(z)`$。截断只会增大原和，故 $`\mathbb E(-Z/\sigma)_+^4=o(z)+O(z^2)`$，与 (6) 矛盾。

取上述 $`b_i\le-c_1\sigma`$ 的点。在指定它被抽中时，$`Y_r`$ 的条件均值为 $`\mu+(n-r)b_i/(n-1)`$，至多 $`-c_1\sigma/2`$，条件方差至多 $`O(z\sigma^2)`$。于是条件负概率趋于 1，与 (4) 矛盾。故 $`\mu\gtrsim\mathbb E|Y_r|`$，再由 (5) 知 $`\sigma\le C\mu/z`$。

在随机排列下，给定前 $`j`$ 项有
```math
 \mathbb E[Z\mid \text{前 }j\text{ 项}]
 =\frac{n-r}{n-j}(Y_j-j\mu/r).
```
故 $`\mathbb E|Y_j|\le C\mu`$ 对 $`j\le r`$ 一致成立。若指定 $`i`$ 被抽中，其余 $`r-1`$ 项的和的绝对值期望至多 $`C\mu`$，因为只需在 $`Y_{r-1}`$ 上条件化不抽中 $`i`$。由 (4) 即得 $`y_i\ge-C'\mu`$。结合 $`\sum y_i^2=\sigma^2+n\mu^2/r^2`$，(2) 得证。

**指数矩。** 以下取 $`\mu=O(z)`$，$`\max|y_i|=o(1)`$。对任意实数 $`a`$，由初等对称多项式的均值上界，
```math
 \mathbb E e^{a(Y_j-j\mu/r)}
 \le\left(\frac1n\sum_i e^{ab_i}\right)^j
 \le \exp\left(C a^2 e^{|a|\max|b_i|}z\sigma^2\right).
```
取 $`a=1`$，由 $`z\sigma^2=O(\mu^2/z)=O(\mu)`$，得 $`\mathbb E(e^{Y_j}-1-Y_j)=O(\mu)`$，与 (2) 合用即得 (3) 第一式。取 $`a=\pm L\log(1/z)`$，$`L`$ 为任意固定正常数，上式 $`\exp`$ 内的量为 $`O(z^{1-o(1)})`$，故矩母函数为 $`1+o(1)`$。先取 $`L>(K+1)/c`$，再令 $`z\to0`$，即得第二式。

## 2　集中定理提供的标签与本稿结论

沿[主群集中证明](linear_bulk.md)取出的子列，记
```math
 q\in\{1,\ldots,6\},\quad s_q=q^{1/r},\quad a_q=s_q/q,\quad
 u_i=x_i/a_q,\quad T=t/a_q=J+p,\quad J=\lfloor T\rfloor.
```
真实得分为 $`S=\sum_{|I|=r}\lfloor\prod_{i\in I}u_i/q^h\rfloor`$，取最优向量。以下接口也可由[独立伯努利抽样的证明](linear_saddle.md)第 3 至 8 节提供。两条路线调用本稿时都只需先用独立的第 1 节。

* 有主群 $`M`$，$`|M|\asymp t`$，$`\sum_{i\notin M}u_i=o(1/z)`$。$`y_i=\log(u_i/q)`$ 在 $`M`$ 内一致为 $`o(1)`$。主群均匀抽样有 $`\mathbb E|Y_r|=O(z)`$ 及 (1)，已按引理一删过坏点，使每个保留点满足 (4)。删除前以 $`1/3`$ 为阈值，故此后即使另删 $`o(1/z)`$ 项，(4) 仍成立。
* 非负整数标签 $`v_i`$ 满足 $`\sum_i v_i=J`$，$`M`$ 上 $`v_i=q`$。均匀抽取 $`M`$ 的 $`h`$ 元组，以概率 $`1-o(1)`$ 同时有
```math
 \lfloor u_i e^{Y_h}\rfloor=v_i\qquad(i\notin M).
 \tag{7}
```
若只知外部读数之和以概率 $`1-o(1)`$ 等于 $`J-q|M|`$，(7) 同样成立。所有读数都是 $`Y_h`$ 的非减整数函数，两个测试组的总读数相同就逐项相同。

设 $`A=\sum_{i\in M}(u_i-q)`$。由 (2) 和 $`e^y-1\ge y`$，
```math
 A\ge q\sum_{i\in M} y_i\ge0,\qquad
 \mu\le C z A .
```
可在 (7) 的好组中同时要求 $`|Y_h|\le C\mu\le C' z A`$，因为 (2) 和 Markov 不等式使前一个不等式有至少一半概率。若 $`A=0`$ 则 $`Y_h=0`$ 几乎处处。于是
```math
 \sum_{i\notin M}(v_i-u_i)_+=o(A),\qquad
 \sum_{i\notin M}(u_i-v_i)_+\le p-(1-o(1))A .
 \tag{8}
```
第一式的含义是上界为 $`\epsilon A`$，$`\epsilon\to0`$，因为每项至多 $`O(zA)u_i`$，且 $`\mu=O(z)`$ 保证所选组有 $`|Y_h|=O(z)`$。第二式由总和相减得到。特别地 $`A\le2p`$，$`\sum_{i\notin M}v_i=o(1/z)`$。

若再将任意 $`o(1/z)`$ 个主群点移至外部，(8) 对缩小后的新主群及其新 $`A`$ 仍成立。确实，在原外部同时读对的概率仍趋于一。若某个移出的坐标 $`i`$ 有 $`u_i<q`$，只把它放回新主群，带符号总偏差 $`A_i=A+u_i-q`$ 介于 0 和 $`A`$ 之间。对这个增广群应用 (2) 的最小值下界，得 $`q-u_i\le-qy_i\le C z A_i\le C z A`$。故新移出的点合计只增加 $`o(A)`$ 的负偏差。

写
```math
 N=J/q,\quad B=\binom Nh,\quad
 \lambda=h/N,\quad \lambda_*=\frac h{N-h+1},\quad
 \lambda_2=(h-1)/N,\quad
 D=\frac{S-q\binom Nr}{B}.
```
这里 $`\lambda,\lambda_*,\lambda_2\asymp z`$。二项式系数按实上标定义。以下控制的是标签，不要求原实数的每个偏差非负。

**定理二。** 在上述条件下，令 $`m`$ 为 $`q=1,4`$ 时的标签 $`2`$ 的个数，其他支取 $`m=0`$。则
```math
 \sum_{\substack{i:v_i\ne q\\
        \text{不计 }q=1,4\text{ 时的标签 }2}}v_i^2=O(1).
 \tag{9}
```
若 $`q=1`$，则 $`m=O(\lambda^{-1/2})`$。若 $`q=4`$，则
```math
 m=\begin{cases}
 O(\lambda^{-1/3}), &J\text{ 奇},\\
 m_*+O(\lambda^{-1/4}),\quad m_*=\sqrt{2/\lambda_2}, &J\text{ 偶}.
 \end{cases}
 \tag{10}
```
此外，
```math
 D=\mathbf1_{\{q=4,\ J\text{ 偶}\}}\frac{\lambda m_*}{3}
 +O(\lambda),\qquad m_*=\sqrt{2/\lambda_2}.
 \tag{11}
```
(9) 对零标签不给个数界。(8) 只给出了主群的带符号总偏差。将这些结论用于精确舍入时仍需单独处理这两件事。

## 3　对多少个外项逐一取整

### 3.1　重新分组

固定充分大的常数 $`L>12`$，再固定充分小的常数 $`c,\tau>0`$，使 $`1\le j\le3`$ 时
```math
 e^c(L+\tau)^j-L^j<1 .
 \tag{12}
```
后文还会按 $`c`$ 缩小 $`\tau`$。对 $`i\notin M`$ 取 $`d_i=(u_i-v_i)_+`$，用 $`v_i+d_i`$ 作上界。令
```math
 P=\{i\notin M:v_i>L\text{ 或 }d_i>\tau\},\quad
 V=\sum_P v_i,\quad d=\sum_P d_i.
```
其余外项中，将 $`v_i=q`$ 的并入主群，记这批为 $`Q`$，新主群为 $`M'=M\cup Q`$，剩余外项记作 $`C`$，可能有零标签。写
```math
 n=|M'|,\qquad W=V+\sum_C v_i=J-qn=o(1/\lambda),
 \qquad a=A+\sum_Q d_i .
```
由 (8) 有
```math
 d+\sum_C d_i\le p-a/2,\qquad
 0\le a\le2,\qquad
 V\le \sum_{v_i>L}v_i+L/\tau .
 \tag{13}
```

在 $`M'`$ 内用原来的 $`y_i`$ 和 $`Q`$ 上的 $`\log(1+d_i/q)`$，取均匀 $`j`$ 元组，仍记对数和为 $`Y_j`$。对 $`0\le j\le r`$ 一致有
```math
 \mathbb E|e^{Y_j}-1|=O(\lambda a),\qquad
 \mathbb E[e^{Y_j}\mathbf1_{\{Y_j>c\}}]=O(\lambda^6).
 \tag{14}
```
第一式的隐常数与 $`L,c,\tau`$ 无关。事实上给定抽到多少个 $`Q`$ 项，原主群部分有 (3) 和 $`\mu\le C z A`$。$`Q`$ 上指数因子之积的无条件均值至多 $`(1+\sum_Q d_i/(qn))^j\le e^{O(\lambda\sum_Qd_i)}`$，由此得第一式。第二式可沿用引理一最后的指数矩估计。新总体平方和 $`O(1)`$，总和 $`O(1)`$，单项最大绝对值至多 $`\tau+o(1)`$。取指数参数 $`10\log(1/\lambda)/c`$，只要 $`20\tau<c/2`$，中心化及未中心化的指数矩都为 $`O(1)`$，于是得到所需尾界。

### 3.2　取整修正的统一上界

令 $`S_{\rm cont}=e_r(v)/q^h`$。给定若干外项 $`I`$，其余 $`r-|I|`$ 个下标在 $`M'`$ 中均匀抽取。所得真实边分数至多为
```math
 \left\lfloor e^{Y_{r-|I|}}\prod_{i\in I}(v_i+d_i)/q^{|I|-1}\right\rfloor .
```
记
```math
 \theta_j=\binom n{h-j}/B\quad(0\le j\le h),\qquad
 g_V(b)=\lceil(V+1)b\rceil-1-Vb\quad(b>0),\quad g_V(0)=0.
```
由[连续比较](linear_saddle.md)式 (3)，
```math
 0\le\theta_j\le\lambda_*^j,\quad
 \theta_1=\lambda_*(1+O(\lambda W)),\qquad
 \theta_2=\lambda\lambda_2(1+O(\lambda(W+1))).
 \tag{15}
```
另有 $`\binom nr/B\le1/\lambda`$。定义
```math
 \begin{aligned}
 G&=\sum_{j=1}^2\theta_j
       \sum_{\substack{I\subset C\\|I|=j}}g_V\left(\prod_{i\in I}v_i/q^j\right),\\
 R&=\theta_1\sum_{\substack{I\subset C\\|I|=2}}\left\{\prod_{i\in I}v_i/q\right\}
 +\theta_2\sum_{\substack{I\subset C\\|I|=3}}\left\{\prod_{i\in I}v_i/q^2\right\}.
 \end{aligned}
```
我们将用到
```math
 \boxed{\displaystyle
 \frac{S-S_{\rm cont}}B\le
 G-R+C_0\lambda(V+1)+O\big(\lambda^3(W+1)^3\big).}
 \tag{16}
```
这里 $`C_0`$ 可在选取 $`L`$ 前固定，末项允许依赖已固定的 $`L,c,\tau`$。以下分四类证明。

**不含 $`P`$，外项至多三个。** 若 $`Y_{r-|I|}\le c`$，(12) 使取整结果至多为全用标签时的取整结果。分母 $`q^{|I|-1}`$ 为正整数，分子增加不足一就够。无外项时另要求 $`qe^c<q+1`$。故从连续值至少扣掉 $`R`$。遇到 (14) 的例外事件，直接用未取整上界。因 $`\sum_C(v_i+d_i)\le W+1`$，对 $`j=1,2,3`$，这一误差至多为
$`O(\lambda^6)\theta_{j-1}(W+1)^j`$，无外项时至多 $`O(\lambda^5)`$。合计 $`O(\lambda^5)`$。

**恰有一个 $`P`$，另有 $`j=0,1,2`$ 个 $`C`$。** 固定这些 $`C`$ 的下标集合 $`I`$，写
```math
 b=\prod_{i\in I}v_i/q^j,\qquad
 w=\left(e^{Y_{h-j}}\prod_{i\in I}(v_i+d_i)/q^j-b\right)_+ .
```
空乘积为 1。把所有 $`P`$ 中的得分合并取整，有
```math
 \lfloor(V+d)(b+w)\rfloor-Vb
 \le g_V(b)+(1+q^2)(V+1)w/(1-d).
 \tag{17}
```
若 $`b>0`$ 且 $`(V+1)w<(1-d)b`$，取整自变量严格小于 $`(V+1)b`$。其他 $`b>0`$ 的情况用 $`b\ge1/q^2`$，误差项足以支付 $`1+(V+1)w`$。$`b=0`$ 时直接成立。由 $`g_V(1)=0`$，第一项总贡献为 $`G`$。

对第二项，$`j=0`$ 时 $`\mathbb Ew=O(\lambda a)`$。$`j=1,2`$ 时，区分主群指数增量及 $`C`$ 上标出一个 $`d_i`$ 的增量，得
```math
 \sum_{\substack{I\subset C\\|I|=j}}\mathbb Ew
 \le C_1\left(\lambda a(W+1)^j+
             (\sum_Cd_i)(W+1)^{j-1}\right).
```
因 $`a/2+\sum_C d_i\le1-d`$，乘 $`\theta_j`$ 再合计，(17) 的误差为 $`O(\lambda(V+1))`$，隐常数与 $`L,c,\tau`$ 无关。

**至少两个 $`P`$，外项总数至多三个。** 直接与未取整的标签乘积比较。在 $`s=2,3`$ 个外项的增量中，若标出一个 $`d_i`$，则还有一个来自 $`P`$ 的因子，其总量至多 $`V+1`$。若只计主群指数增量，也能标出一个 $`P`$ 因子。于是总误差至多为常数乘
```math
 \sum_{s=2,3}\theta_{s-1}(V+1)
 \left((W+1)^{s-2}+\lambda a(W+1)^{s-1}\right)
 =O(\lambda(V+1)).
```

**至少四个外项。** 此时只估计未取整乘积比标签连续值增加的部分。把一个增量标出后，其余因子之和用初等对称多项式的均值上界，得到误差至多为常数乘
```math
 \sum_{s=4}^r\lambda_*^{s-1}\left(
 \frac{(W+1)^{s-1}}{(s-1)!}
 +\lambda a\frac{(W+1)^s}{s!}\right)
 =O(\lambda^3(W+1)^3).
```
因此 (16) 成立。只逐项处理到三个外项使 (12) 的阈值和 (17) 的分母界均不依赖 $`r`$。

## 4　标签二阶矩与半项计数

由[连续比较](linear_saddle.md)式 (2)，
```math
 D\le-\frac{\lambda_*}{2q}\sum_i v_i(v_i-q)
 +G-R+C_0\lambda(V+1)+O(\lambda^3(W+1)^3)
 +O_L(\lambda^2 W)+o(\lambda Z_L),
 \quad Z_L=\sum_{v_i>L}v_i^2 .
 \tag{18}
```
对任意支，用若干 $`q`$ 和一个不足 $`q`$ 的整数凑成 $`J`$，给出 $`D\ge-O(\lambda)`$。以下把 $`L`$ 选得足够大，使 $`v_i>L`$ 的负二次项足以支付 $`C_0\lambda V`$ 中来自这些坐标的部分，并可多支付 $`2\lambda V`$ 中的对应部分。$`P`$ 内 $`v_i\le L`$ 的标签总量至多 $`L/\tau`$，全部影响可计入 $`O(\lambda)`$。这就解释了为什么要让 (16) 中的 $`C_0`$ 与 $`L`$ 无关。

### 4.1　第一支

若 $`q=1`$，正的 $`b`$ 为整数时 $`g_V(b)=b-1`$，故 $`G`$ 中所有项非负。可将它扩充到还含有更多 $`C`$ 项的全部 $`h`$ 元组。写
```math
 W'=V+\sum_{i\in C,\ v_i>0}(v_i-1),
 \qquad W'\le W\le2W'.
```
除去 $`P`$，正标签恰有 $`J-W'`$ 项。把每个整数标签拆成同样多的 1，只会增加初等对称多项式，所以
```math
 G\le\frac{e_h(v_{M'\cup C})-\binom{J-W'}h}B
 \le1-\frac{\binom{J-W'}h}{\binom Jh}
 \le\lambda_*W'-\frac18\lambda^2(W')^2 .
 \tag{19}
```
末步对 $`u=1,\ldots,W'`$ 求和，使用
```math
 \frac{\binom{J-u}{h-1}}{\binom J{h-1}}
 \le e^{-(h-1)u/J}\le1-\lambda u/4 .
```
此处 $`\lambda W'=o(1)`$ 且 $`h\ge2`$。

式 (19) 中的线性项与 (18) 里每个属于 $`C`$ 的 $`2`$ 的负项精确相抵。$`C`$ 中 $`b\ge3`$ 的每项还余下负量 $`\lambda_*(b-1)(b-2)/2`$。按前述方式吸收 $`P`$ 中的大项，且 $`\lambda^3(W+1)^3=o(\lambda^2(W')^2)+O(\lambda^3)`$，故有绝对正常数 $`c_1`$ 使
```math
 -O(\lambda)\le D
 \le O(\lambda)-c_1\lambda\left(Z_L+\sum_{i\in C,\ v_i\ge3}v_i^2\right)
       -c_1\lambda^2(W')^2 .
```
于是 $`W'=O(\lambda^{-1/2})`$，所有 $`v_i\ge3`$ 的平方和有界，(9)、(11) 及第一支的计数结论成立。

### 4.2　第二至第六支

设 $`N_b=\#\{i\in C:v_i=b\}`$。只计 $`1\le b\le L`$，定义
```math
 \mathcal B=\{b:q\nmid b^2\},\qquad
 B_0=\sum_{b\in\mathcal B}N_b,\quad
 H=\sum_{b>q,\ q\mid b^2} N_b,\quad
 m_0=\mathbf1_{\{q=4\}} N_2,\quad
 Z_L'=Z_L+H+B_0^2 .
```
当 $`1\le b<q\le6`$ 且 $`q\mid b^2`$ 时只有 $`(q,b)=(4,2)`$。故 $`|m-m_0|=O(1)`$ 且 $`W\le V+L(H+B_0+m_0)`$。

$`G`$ 内包含两个 $`C`$ 项的部分，由 $`g_V(b)\le b`$ 得到上界 $`O(\lambda^2 W^2)`$。单个 $`C`$ 项的系数 $`\theta_1`$ 可先换成 $`\lambda_*`$，误差为 $`O_L(\lambda^2 W^2)`$，因为 $`|g_V(b/q)|\le1+b/q`$。对 $`b>q`$ 且 $`q\mid b^2`$，有 $`b\ge q+2`$ 和 $`qg_V(b/q)\le b-1`$，故
```math
 \frac{b(b-q)}{2q}-g_V(b/q)\ge 1/q .
```
对 $`b\in\mathcal B`$，同一式有绝对常数下界，而 $`R`$ 中两个相同的 $`b`$ 造成的损失至少为 $`\theta_1/q`$。因此合计这些 $`b`$ 后，此部分对 (18) 右侧的贡献至多
```math
 O(\lambda)B_0-\frac{\theta_1}{q}\sum_{b\in\mathcal B}\binom{N_b}2
 \le O_L(\lambda)-c_L\lambda B_0^2
```
其中 $`c_L>0`$。

再看 $`q=4`$。每个标签 2 给连续得分项贡献 $`\lambda_*/2`$。因为 $`g_V(1/2)=-\tfrac12\mathbf1_{\{V\text{ 奇}\}}`$，$`V`$ 奇时单项抵消。若 $`J`$ 奇且 $`V`$ 偶，$`C`$ 内必有奇标签，取它和任意一个 2 作一对，恰好损失半分，也能抵消。这里用 $`\theta_1`$ 代替 $`\lambda_*`$ 的误差仍为 $`O(\lambda^2W^2)`$。三个 2 则对应另外的损失 $`\tfrac12\theta_2\binom{m_0}3`$。这些计入 $`R`$ 的边互不重复。

合并可得
```math
 \begin{aligned}
 D\le{}&O(\lambda)-c_2\lambda Z_L'
 +\frac{\lambda_*m_0}{2}\mathbf1_{\{J\text{ 偶}\}}
 -\frac{\theta_2}2\binom{m_0}3
 +O(\lambda^2(W+1)^2).
 \end{aligned}
 \tag{20}
```
其中 $`c_2>0`$，各常数允许依赖已固定的 $`L,c,\tau`$。由 (13) 及 $`\lambda W=o(1)`$，有
```math
 \lambda^2(W+1)^2\le o(\lambda)(Z_L+H+B_0^2)+O(\lambda^2(1+m_0^2)).
```
确实 $`V,H\le W`$，且 $`V\le Z_L+L/\tau`$。代回 (20)，用 $`\theta_2\asymp\lambda^2`$ 和 $`D\ge-O(\lambda)`$ 先得 $`m_0=O(\lambda^{-1/2})`$，否则负三次项压倒其余可为正的项。然后得 $`Z_L'=O(\lambda^{-1/2})`$，从而 $`W=O(\lambda^{-1/2})`$。再以 (15) 细化 (20)，得到
```math
 D\le O(\lambda)-c_3\lambda Z_L'
 +\frac{\lambda m_0}{2}\mathbf1_{\{J\text{ 偶}\}}
 -\frac{\lambda\lambda_2}{12}m_0^3 .
 \tag{21}
```
这里 $`\lambda^2m_0^2=O(\lambda)`$，而 $`\theta_2/(\lambda\lambda_2)=1+O(\sqrt\lambda)`$，替换三次项系数的误差也是 $`O(\lambda)`$。若 $`q\ne4`$ 或 $`J`$ 奇，已得 $`Z_L'=O(1)`$，第四支奇数行还得到 $`m_0=O(\lambda^{-1/3})`$。

### 4.3　第四支的偶数行

设 $`q=4`$ 且 $`J`$ 偶。令
```math
 \Phi(b)=\lambda b/2-\lambda\lambda_2 b^3/12,\qquad
 m_*=\sqrt{2/\lambda_2}=\sqrt{\frac{J}{2(r-2)}}.
```
取与 $`J/2`$ 同奇偶、最接近 $`m_*`$ 的非负整数 $`b`$，有 $`|b-m_*|\le1`$。用 $`b`$ 个 2 和 $`(J-2b)/4`$ 个 4 作构造。由[连续比较](linear_saddle.md)式 (2)，其未取整的 $`D`$ 值为 $`\lambda b/2+O(\lambda^2b)`$。恰好含三个 2 的边每条损失半分，依 (15) 对本构造的 $`n=(J-2b)/4`$ 代入，其总损失除以 $`B`$ 得 $`\lambda\lambda_2 b^3/12+O(\lambda)`$。含至少四个 2 的边总损失除以 $`B`$ 至多
```math
 \sum_{j=4}^r\lambda_*^{j-1}\binom bj=O(\lambda^3 b^4)=O(\lambda).
```
于是
```math
 D\ge\Phi(m_*)-O(\lambda),\qquad
 \Phi(m_*)-\Phi(b)=
 \frac{\lambda\lambda_2}{12}(b-m_*)^2(b+2m_*).
```
后一恒等式适用于任意 $`b`$。与 (21) 比较得 $`Z_L'=O(1)`$ 及 $`|m_0-m_*|=O(\lambda^{-1/4})`$。因为 $`\Phi(m_*)=\lambda m_*/3`$，(9) 至 (11) 成立。这也给出 $`\max v_i=O(1)`$，由 (8) 还有 $`\max u_i=O(1)`$。

## 5　分支相位

令 $`\eta_q=(r-1)(s_q-1)/2`$。由 (11) 及[连续比较](linear_saddle.md)式 (4)，
```math
 \frac{\binom tr-F_r(t)}{\binom th}
 =\eta_q+a_q p
 -\mathbf1_{\{q=4,\ J\text{ 偶}\}}\,
     a_q\frac{\lambda m_*}{3}+O(r/t).
 \tag{22}
```
对全部候选支，普通构造与第 4.3 节的构造都给出 (22) 右侧的相应上界。因此左侧也等于这些表达式的最小值加 $`O(r/t)`$。这里使用 $`\binom th`$ 归一化，允许 $`r^2/t`$ 不趋于零。

用第二支普通构造给出的 $`\eta_2+a_2+O(r/t)`$ 作上界，有
```math
 \eta_q\le\eta_2+a_2+O(\sqrt{r/t}).
```
对 $`1\le q\le6`$，只剩 $`q<2(r/(r-1))^r`$ 的支。事实上等号会要求 $`(r-1)^r\mid2`$，而当 $`r\to\infty`$ 时，门槛趋于 $`2e`$，与最近整数仍有固定距离。故所有应排除支都有一致的正间隔。若 $`q=4`$，
```math
 p\le\frac{\eta_2+a_2-\eta_4}{a_4}+O(\sqrt{r/t})
 =2-2r(1-2^{-1/r})+O(\sqrt{r/t})<4/5 .
```
最后一步用首项随 $`r`$ 递减且在 $`r=3`$ 时小于 $`0.77`$。这给出了第四支舍入所需的相位余量。
