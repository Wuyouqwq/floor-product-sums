# 从临界分布到有限阶的精确完整星

[临界过渡函数](dense_edge.md) · [过渡函数的精确解](id_variation.md) · [完整星的尺度](star_scale.md) · [首次反超的四层范围](star_secondary.md)

这里研究整数 $`n`$ 左侧的台阶。设总和不超过 $`t`$，对任意有限个非负坐标，把所有 $`r`$ 元子集的乘积逐项向下取整再相加，所得最大值记作 $`F_r(t)`$。记 $`g_r(s)`$ 为至少得 $`s`$ 分的最低成本。取
```math
 k=n-r\longrightarrow\infty,\qquad \beta=k/n\longrightarrow0,\qquad B=\binom nk .
```
对整数 $`0\le h<r`$，置
```math
 T_h=r\left(\frac{n-h}{r-h}\right)^{(r-h)/r},\qquad
 D_h=\binom{n-h}k .
```
完整 $`h`$ 星指选定 $`n`$ 个坐标及其中的 $`h`$ 个中心，含全部中心且由这 $`n`$ 项组成的边各得一分，其余边全得零分。

## 1　首次失效层和交换点

令 $`Y`$ 遍历均值为零、方差 $`V<\infty`$ 的无穷可分随机变量。按[临界过渡函数](dense_edge.md)式 (5) 写
```math
 W_1(C/2)=\sup_Y\Pr\{Y\le-(C+V)/2\},\qquad
 R(C)=e^C W_1(C/2),\qquad
 C_\dagger=\sup\{C>0:R(C)=1\}.
 \tag{1}
```
本文所说的唯一性指最优随机变量的分布唯一。由[变分稿第 7 节式 (26) 及等号分类](id_variation.md)，令
```math
 M(C)=\frac{2}{2+C+\sqrt{C^2+4C}},\qquad a(C)=1/M(C)-1,
```
则
```math
 \boxed{\displaystyle
 P(C):=W_1(C/2)=\max\{e^{-C},\,1-e^{-M(C)}\},\qquad
 C_\dagger=C_*=1.22596900235\ldots .}
```
这里 $`C_*`$ 是两个函数在正半轴上的唯一交点。两个最优分布分别是
```math
 Y_0=\operatorname{Pois}(C)-C,\qquad
 Y_1=-a(C)(\operatorname{Pois}(M(C))-M(C)).
```
交点左边只有 $`Y_0`$，右边只有 $`Y_1`$，交点恰好两者共存。变分稿用的是右尾，换回本稿的左尾已把变量取反。

**定理。** 完整星在有限阶首次失效的层数乘以 $`\beta`$，恰趋于两条过渡曲线的交点。更具体地，有以下结论。

1. 对 $`0<C<C_\dagger`$，$`W_1(C/2)=e^{-C}`$，唯一最优分布是 $`\operatorname{Pois}(C)-C`$。沿任何 $`h\beta\to C`$ 的序列，充分靠后时
   $`\displaystyle \boxed{ F_r(T_{h-1}-)=D_h,\quad g_r(D_h)=T_h,\quad g_r(D_h+1)=T_{h-1}.} \tag{2} `$
   总和严格小于 $`T_{h-1}`$ 而得分至少为 $`D_h`$ 的每一个向量，都给出完整 $`h`$ 星。在 $`T_h`$ 处，删去零项后的最优向量唯一到排列。
2. 在 $`C_\dagger=C_*`$ 处，既有最终为精确完整星的序列，也有最终严格反超的序列。交换后优势以线性速度出现，即 $`R(C_*+s)-1\asymp s`$（$`s\downarrow0`$）。
3. 对 $`C>C_\dagger`$，$`W_1(C/2)>e^{-C}`$，沿 $`h\beta\to C`$ 的序列，充分靠后时 $`F_r(T_{h-1}-)>D_h`$。特别地，若 $`h_0(n,r)`$ 为首次发生严格反超的层数，则
   $`\displaystyle \boxed{\displaystyle \beta h_0(n,r)\longrightarrow C_*=1.22596900235\ldots .} \tag{3} `$
   若把完整星的构型结论或 (2) 中任一句失效也算作首次失效，式 (3) 仍成立。[第二层台阶稿](star_secondary.md)第 6 节再把首次失效缩到至多四个相邻整数，并给出
   $`\displaystyle \beta h_0=C_*-\frac{0.8077808630\ldots}{k}+O(\beta+k^{-2}). `$

**证明依赖。** 第 2 节独立证明 $`R=1`$ 的区间内点的唯一性。第 3 至 7 节只用一个固定 $`C`$ 处的等式和唯一性，就推出该斜率的有限阶逐分结论。第 8 节据此证明临界点共存和 $`\beta h_0\to C_\dagger`$。这些步骤不需要先知道交点的精确值。[变分稿](id_variation.md)先用其第 1 至 6 节的归约以及[超额矩估计](id_tensor.md)、[交点判据](id_oneside.md)两段证明确定最优值与全部等号，给出上述 $`C_\dagger=C_*`$。该归约如使用本稿关于单调性和内点唯一性的结论，只用第 2 节。因此本稿仍保留 $`C_\dagger`$ 的内在定义，区分有限阶转移和极限问题的求解。

## 2　最优值相同的区间内，唯一性自动成立

### 2.1　区间和一阶变动

固定 $`Y`$，记 $`t=-(C+V)/2`$，$`p=\Pr(Y\le t)`$，分布函数记为 $`F`$。加上独立的 $`x(\operatorname{Pois}(\epsilon)-\epsilon)`$，同时把 $`C`$ 改成 $`C+(2x-x^2)\epsilon`$。通过条件变为
```math
 Y+x\operatorname{Pois}(\epsilon)\le t .
 \tag{4}
```
取 $`x=1`$，只数零次跳就得 $`R(C+\epsilon)\ge R(C)`$。单位跳泊松分布给出 $`R\ge1`$。由[临界过渡函数](dense_edge.md)定理一、三，$`R`$ 连续且在足够小的正数处为 1。又 $`R(5/4)>1`$，因为令 $`M=17/50`$，$`Y=-((1-M)/M)(\operatorname{Pois}(M)-M)`$，有
```math
 (1-M)^2/M>5/4,\qquad 1-e^{-M}>e^{-5/4}.
```
当至少跳一次时均通过。故 $`R=1`$ 的正区间恰为 $`(0,C_\dagger]`$。

**最优方差。** 写 $`P(C)=W_1(C/2)`$。它在全部 $`C>0`$ 上严格递减。事实上，取 $`C`$ 的最优者，在 (4) 取任意 $`x<0`$，调节 $`\epsilon`$ 使新参数等于给定的 $`C'\in(0,C)`$。所有原先通过的样本仍通过。又 $`p<1`$，泊松跳数无上界，故通过概率严格上升。现在把最优的 $`Y`$ 放大 $`a>0`$ 倍，同时令 $`C'=a(C+V)-a^2V`$，通过概率不变。$`a`$ 近 1 时必有 $`C'\le C`$，故在 $`a=1`$ 处导数为零。于是对全部 $`C>0`$ 的任一最优分布，
```math
 V=C,\qquad t=-C .
```
这还说明[变分稿](id_variation.md)第 1 节两种归一化下的全部最优者可以互相还原。该稿采用右尾，中心化变量 $`S=-Y`$，因此对应的跳幅符号相反。

现在取 $`0<C<C_\dagger`$，设 $`Y`$ 最优，故 $`p=e^{-C}`$。在 (4) 中只计零次和一次跳，$`\epsilon\downarrow0`$ 即得
```math
 m(x):=\frac{F(t-x)}p\le (1-x)^2\qquad(x\in\mathbb R).
 \tag{5}
```
特别地 $`F(t-1)=0`$，因此 $`Y`$ 有下界。

### 2.2　跳幅的范围

用[临界过渡函数](dense_edge.md)式 (20) 的表示，写高斯方差为 $`\nu(\{0\})`$，非零处的跳跃测度为 $`\Pi(dx)=x^{-2}\nu(dx)`$。任意远离零的有界跳幅集合都可从中拆成独立的中心化复合泊松部分，直接把特征指数分开即可。若有高斯部分，或有某个远离零的有界负区间携带正测度，则相应部分没有下界，和独立余项相加后也没有下界。故只能有正跳。

也不能有大于 1 的跳。否则取 $`S\subset(1,K]`$，$`0<\Pi(S)<\infty`$，从 $`Y`$ 中移出跳跃测度为 $`\epsilon\Pi|_S`$ 的独立部分，写成
```math
 Y=Y'+J-\epsilon\int_S x\,d\Pi,\qquad
 t'=t+\epsilon\int_S x\,d\Pi .
```
$`J`$ 是未中心化的跳跃和。由 $`F(t-1)=0`$ 及 $`J=0`$ 有正概率，得 $`\Pr(Y'\le t'-1)=0`$。一旦 $`J`$ 跳一次就不可能通过，故 $`\Pr(Y'\le t')=p e^{\epsilon\Pi(S)}`$。这正是 $`Y'`$ 在 $`C'=C-\epsilon\int_S(2x-x^2)d\Pi`$ 时的通过率，于是
```math
 e^{C'}\Pr(Y'\le t')=\exp\left(\epsilon\int_S(x-1)^2\,d\Pi\right)>1,
```
与 $`C`$ 在区间内部矛盾。

### 2.3　条件化的熵损失

令 $`A=\{Y\le t\}`$。在 $`[\delta,1]`$，$`\delta>0`$，记未中心化的泊松跳点计数测度为 $`\mathcal N`$。对任意有界可测函数 $`b`$，
```math
 \mathbb E\left[\int b\,d\mathcal N\mid A\right]=
 \int b(x)m(x)\,d\Pi(x).
```
这一式可直接验证。按跳数展开，指定其中一个跳点 $`x`$ 有与跳数相等的选择数，消去阶乘中的对应因子后，其余跳点恢复原来的泊松分布，而通过概率变成 $`F(t-x)`$。此处及下一式的积分区间都是 $`[\delta,1]`$。

对 $`H=\int b\,d\mathcal N`$，由 $`\mathbb E e^H\ge p\exp(\mathbb E[H\mid A])`$ 和泊松指数公式，
```math
 C=-\log p\ge\int\{b(x)m(x)-e^{b(x)}+1\}\,d\Pi(x).
```
取 $`b=\log\max(m,e^{-L})`$，先令 $`L\to\infty`$，再令 $`\delta\downarrow0`$，由 (5) 得
```math
 C\ge \int_{(0,1]}(m\log m-m+1)\,d\Pi
 \ge \int_{(0,1]}x^2\,d\Pi=V=C.
 \tag{6}
```
这里 $`0\log0=0`$。第二个不等式来自 $`s\log s-s+1`$ 在 $`[0,1]`$ 上递减，且取 $`s=(1-x)^2`$ 时
```math
 s\log s-s+1-x^2
 =2(1-x)\{x+(1-x)\log(1-x)\}>0\quad(0<x<1).
```
因此所有跳幅都等于 1，方差要求跳率为 $`C`$。这证明了内部唯一性。

## 3　若极限唯一，有限向量已有约 $`h`$ 个大坐标

以下固定 $`C>0`$，只假设 $`W_1(C/2)=e^{-C}`$ 且唯一最优分布为 $`\operatorname{Pois}(C)-C`$。由第 2.1 节已有 $`C<5/4`$。任取 $`h\beta\to C`$ 的序列及总和 $`T<T_{h-1}`$、得分 $`S\ge D_h`$ 的向量。沿此序列证明它们最终必为完整星。记 $`o(1)`$ 表示沿序列趋零，可抽子列证明。

### 3.1　保留原始坐标

由[完整星的尺度](star_scale.md)式 (23)，
```math
 n-T_h\sim n-T_{h-1}\sim C\beta/2,\qquad D_h/B\to e^{-C}.
```
若 $`T<T_h`$，先用小于 $`e^{-6}`$ 的有限多个正数补到 $`T_h`$。以下 $`T,S`$ 指补足后的量。最终完整星只使用大坐标，因此恢复原向量不会影响所证的成本下界。

将小于 $`e^{-6}`$ 的坐标称作小项，质量之和记为 $`E`$。应用[临界过渡函数](dense_edge.md)第 2 节和第 3.2 节的 $`m=1`$ 情形。含小项的边总分为 $`O(\beta^4)B`$，$`E=O(1)`$。临时移走小项并将其质量均分到余项上，恰有 $`n`$ 个余项，它们的对数一致为 $`o(1)`$，对数平方和为 $`O(\beta)`$。恢复原值后每个对数只动了 $`O(1/n)`$，因 $`1/n=o(\beta)`$，后两条仍成立。故以下可用原来的 $`n`$ 个大坐标，按对数降序记
```math
 u_i=\log x_i,\qquad
 U=\sum_i u_i<0,\quad V_n=\sum_i u_i^2=O(\beta),\quad
 U=T-n-E-(1+o(1))V_n/2 .
```
对下标集 $`A`$ 写 $`u(A)=\sum_{i\in A}u_i`$。在 $`n`$ 项里均匀漏掉 $`k`$ 项 $`K`$，所留边的对数为
```math
 Z=(1-\beta)U-W,\qquad W=u(K)-\beta U .
```
$`W`$ 的方差为 $`O(\beta^2)`$。由[抽样指数矩界](dense_edge.md)式 (11)，$`\mathbb E(e^{2W}+e^{-2W}-2)=O(\beta^2)`$，故 $`\mathbb E[e^Z\mathbf1_{\{Z\ge\log2\}}]=O(\beta^2)`$。于是
```math
 S/B=\Pr(W\le(1-\beta)U)+O(\beta^2).
 \tag{7}
```
通过概率离开零，结合方差得 $`-U=O(\beta)`$，故 $`E=O(\beta)`$。

### 3.2　没有平方和逃向无穷远

置 $`b_i=(u_i-U/n)/\beta`$，$`\nu_n=\beta\sum b_i^2\delta_{b_i}`$。抽子列使 $`V_n/\beta\to v`$，$`E/\beta\to e`$，且 $`\nu_n`$ 在扩充实轴上弱收敛到总质量为 $`v`$ 的 $`\nu`$。由[临界过渡函数](dense_edge.md)第 3.3 节的伯努利耦合，$`W/\beta`$ 趋于中心化无穷可分分布 $`Y`$，其方差为 $`\nu(\mathbb R)\le v`$。由 (7) 及闭集上界，
```math
 e^{-C}\le\Pr(Y\le -C/2-e-v/2)
 \le\Pr(Y\le -C/2-\operatorname{Var}(Y)/2)
 \le W_1(C/2)=e^{-C}.
```
故 $`Y`$ 是指定的泊松分布，方差为 $`C`$。该分布在 $`-C`$ 以下没有质量，于是 $`e=0,\ v=C`$。又 $`\nu=C\delta_1`$。确实，比较式 (20) 的连续特征指数并对频率 $`s`$ 求两次导数，有 $`\int e^{\mathrm isx}d\nu=C e^{\mathrm is}`$，只需取 $`s=1,\sqrt2`$ 并看 $`\int(1-\cos(s(x-1)))d\nu`$ 即可。以上结论沿原序列成立。

定义首批中心 $`J=\{i:u_i>0.95\beta\}`$，$`m=|J|`$，$`L=[n]\setminus J`$。因此
```math
 m\beta\to C,\qquad u(J)\to C,\qquad
 \sum_{i\in L}u_i^2=o(\beta),\qquad U/\beta\to-C .
 \tag{8}
```
其中前两式可在 $`b_i>0.95+o(1)`$ 上分别对 $`\nu_n`$ 积分 $`1/x^2`$ 和 $`1/x`$，再还原平移量。此时只知 $`m-h=o(1/\beta)`$，且不能假定所有负对数都比 $`\beta`$ 小。

## 4　剩余预算与漏中心的分数

### 4.1　统一平移

对任意 $`s<r`$ 个指定下标，设对数和为 $`P`$。将其余项都乘以 $`e^{P/(r-s)}`$，则含这些下标的边恰好化为余项的 $`r-s`$ 阶边。由算术几何平均不等式，缩放后的总和至多为
```math
 (r-s)(T/r)^{r/(r-s)}
 <(r-s)\left(\frac{n-h+1}{r-h+1}\right)^{(r-h+1)/(r-s)}
 =:\widetilde T_{h-1-s}.
 \tag{9}
```
这是参数 $`n-s,r-s`$ 下的端点公式，允许下标为负。事实上若指定坐标原总和为 $`X`$，则 $`(X/s)^{s/(r-s)}(T-X)`$ 在 $`X=sT/r`$ 处最大。$`s=0`$ 时直接用原预算。当 $`s=O(1/\beta)`$，端点在 $`0`$ 与 $`h-1-s`$ 间对下标的导数一致为 $`-(1+o(1))\beta^2/2`$，见[完整星的尺度](star_scale.md)第 2.2 节。因此
```math
 \widetilde T_{h-1-s}-(n-s)
 =(s-h+1)\beta^2/2+o((1+|s-h|)\beta^2).
 \tag{10}
```

先指定 $`J`$。记 $`N=n-m,\ \rho=k/N`$，
```math
 p_m=\frac{u(J)}{r-m},\qquad
 w_i=\frac{u_i+p_m}{\beta},\quad
 \bar w=\frac1N\sum_{i\in L}w_i,\quad z_i=w_i-\bar w
 \quad(i\in[n]).
```
把平移后的总和与剩余平方和写成
```math
 R=(1-\rho)\sum_{i\in L}w_i,\qquad
 \eta=\beta\sum_{i\in L}z_i^2 .
```
下文的 $`R`$ 是边的阈值，与第 2 节的函数 $`R(C)`$ 区分。由 (8) 和 $`p_m=O(1/n)`$，
```math
 \beta\sum_{i\in L} w_i=U+k p_m=o(\beta),\qquad
 R=o(1),\quad \eta=o(1),\quad
 \min_{i\in J}z_i\ge0.94,\quad\max_{i\in L}z_i\le0.96 .
 \tag{11}
```
这里 $`1/(n\beta)=1/k\to0`$。对 $`L`$ 上的缩放成本展开，使用 $`\beta^2\sum_{i\in L} w_i^2\ge\beta\eta`$，再由 (9)、(10) 得
```math
 2R+(1+o(1))\,2E/\beta
 \le (m-h+1)\beta-\eta+o\big((1+|m-h|)\beta+\eta\big).
 \tag{12}
```

### 4.2　失分与增分用同一个随机和估计

记 $`Y_s`$ 为 $`L`$ 上均匀抽取 $`s`$ 项所得的 $`z_i`$ 之和，$`Y=Y_k`$。于是
```math
 \mathbb E Y=0,\qquad \mathbb E Y^2=(1+o(1))\eta .
```
大项边若漏掉 $`J`$ 中指定的 $`a`$ 项 $`A`$，则所留对数和分布恰为
```math
 \beta\big(R-z(A)-Y_{k-a}\big).
 \tag{13}
```
设 $`f=\Pr(Y>R)`$。所有漏掉至少一个首批中心的大项边中，正分边数除以 $`D_m`$ 记为 $`g`$。用 (7)、$`S\ge D_h`$ 及 $`D_m/B\to e^{-C}>0`$，
```math
 \begin{aligned}
 1+(m-h)\beta+o((1+|m-h|)\beta)
 &=D_h/D_m\\
 &\le 1-f+g+O(\beta^2).
 \end{aligned}
 \tag{14}
```
第一式由相邻比 $`D_{s+1}/D_s=1-k/(n-s)`$ 及 $`(m-h)\beta=o(1)`$ 得到。

**漏中心的代价。** 若 $`a\ge1`$ 且 (13) 非负，则 $`Y_{k-a}\le R-0.94a`$。再从未抽到的余项中均匀补入 $`a`$ 项，此时 $`Y_k`$ 的条件均值为
```math
 (1-a/(N-k+a))Y_{k-a}\le -0.935a ,
```
条件方差为 $`O(\eta)`$，对所有 $`a\le k`$ 一致。故以 $`1-o(1)`$ 的条件概率有 $`Y_k\le-0.93a`$。又
```math
 \frac{\binom ma\binom N{k-a}}{\binom Nk}
 \le \frac1{a!}\left(\frac{mk}{N-k}\right)^a
 \le \frac{(5/4)^a}{a!}
```
对充分大的 $`n`$ 成立，因为 $`mk/(N-k)\to C<5/4`$。综上
```math
 g\le(1+o(1))\mathbb E G(Y),\qquad
 G(y)=\sum_{a\ge1}\frac{(5/4)^a}{a!}\mathbf1_{\{y\le-0.93a\}} .
 \tag{15}
```
特别地 $`G(y)\le e^{5/4}-1<2.5`$，$`\mathbb E G(Y)=O(\eta)`$，故 (14) 也给出 $`f=o(1)`$。

## 5　只剩有界多个中心待定

### 5.1　只有一层的误差预算

定义 $`I(y)=\mathbf1_{\{y>R\}}`$，并令
```math
 \Phi(y)=(y-I(y))^2+2(R-y)_+-G(y),\qquad
 D=(1+|m-h|)\beta+\eta+f .
```
核心估计为
```math
 \boxed{\displaystyle \mathbb E\Phi(Y)+(1+o(1))\,2E/\beta
           \le\beta+o(D).}
 \tag{16}
```
事实上，由 $`\mathbb E Y=0`$，有精确抵消
```math
 \mathbb E\big((Y-I(Y))^2+2(R-Y)_+\big)
 =\mathbb E Y^2+f+2R(1-f).
```
将 (12) 和 (14) 相加，使用 (15)、$`Rf=o(f)`$，便得 (16)。右边的一份 $`\beta`$ 直接来自预算中所用的是 $`T_{h-1}`$。

对充分大的 $`n`$，
```math
 \Phi(y)\ge(y-I(y))^2\quad\text{处处成立},\qquad
 \Phi(y)\ge1.4\quad(y\le-0.79).
 \tag{17}
```
确实，令 $`s=-y\ge0.79`$，则 $`I(y)=0`$。按 $`s<0.93`$、$`0.93\le s<1.86`$、$`s\ge1.86`$，$`G(y)`$ 分别为 $`0,1.25`$ 或至多 $`2.5`$。在各段起点代入 $`s^2+2s+2R-G(y)`$ 的相应下界即可，且三段都有 $`2s+2R\ge G(y)`$。

### 5.2　单侧指数估计

下文多次用到一个无放回抽样估计。设总体和为零，各项 $`v_i\le a`$，其中 $`a>0`$ 固定。设均匀抽样和为 $`X`$，抽样比例为 $`\theta`$，且 $`\theta\sum v_i^2\le K\epsilon`$，$`K`$ 固定，$`\epsilon\to0`$。对 $`t>0`$，
```math
 \log\mathbb E e^{tX}
 \le\theta\sum_i(e^{t v_i}-1-t v_i)
 \le\frac{K\epsilon}{a^2}(e^{ta}-1-ta).
```
第一步为初等对称均值不等式，第二步用 $`(e^{tx}-1-tx)/x^2`$ 随实变量 $`x`$ 递增，这可由泰勒积分余项直接看出。取 $`t=a^{-1}\log(1/\epsilon)`$，对任意固定 $`b>a`$ 得
```math
 \mathbb E\left[(1+X^2)\mathbf1_{\{X\ge b\}}\right]
 =O(\epsilon^{b/a})=o(\epsilon).
 \tag{18}
```
这里 $`t`$ 足够大时 $`(1+x^2)e^{-tx}`$ 在 $`x\ge b`$ 递减。零平方和情形直接成立。注意只需要正向有界。

将 (18) 用于 $`Y`$，取 $`a=0.96,\ b=0.98,\ \epsilon=\eta`$。当 $`y\le0.98`$ 时 $`(y-I(y))^2\ge c(y^2+I(y))`$，其中 $`c>0`$ 为绝对常数。由 (17) 得
```math
 \mathbb E\Phi(Y)\ge c'(\eta+f)
```
对充分大的 $`n`$ 成立。还需控制 $`|m-h|\beta`$。若 $`m\ge h`$，由 (14)、(15) 得 $`(m-h)\beta=O(\beta+\eta)`$。若 $`m<h`$，则
```math
 -R(1-f)\le\mathbb E[YI(Y)]\le\sqrt{\mathbb E Y^2\, f},
```
把它代入 (12) 得 $`(h-m)\beta=O(\beta+\eta+f)`$。故 $`D=O(\beta+\eta+f)`$，结合 (16) 即得
```math
 |m-h|=O(1),\qquad \eta+f=O(\beta),\qquad E=O(\beta^2),
 \qquad R=O(\beta).
 \tag{19}
```
最后一式的下界仍用 $`-R(1-f)\le\sqrt{\mathbb E Y^2\, f}`$。

### 5.3　一个负跳也装不下

由 (19)，$`\sum_{i\in L}z_i^2=O(1)`$。若有某个 $`z_i\le-0.8`$，均匀抽取 $`k`$ 项时选中它的概率为 $`\rho\sim\beta`$。条件于选中，其余抽样和均值为 $`O(\beta)`$，方差为 $`O(\beta)`$，于是以 $`1-o(1)`$ 的条件概率有 $`Y\le-0.79`$。由 (17) 得 $`\mathbb E\Phi(Y)\ge(1.4-o(1))\beta`$，违反 (16)、(19)。故
```math
 \min_{i\in L}z_i>-0.8 .
 \tag{20}
```
现在对 $`-Y`$ 用 (18)，取 $`a=0.8,\ b=0.93,\ \epsilon=\beta`$，由 (15) 得 $`g=o(\beta)`$。若 $`m>h`$，则 (14) 要求 $`g\ge(1-o(1))\beta`$，矛盾。这样
```math
 \boxed{\quad m\le h,\quad h-m=O(1),\quad f=O(\beta).\quad}
 \tag{21}
```
注意 (20) 给出了固定的跳幅间隙。仅有漏中心的正分边数是 $`o(\beta)B`$，仍可能比一分大得多。

## 6　用星内缺分控制所有漏中心的正分边

取前 $`h`$ 项组成 $`J_h`$，记 $`L_h=[n]\setminus J_h`$，$`p_h=u(J_h)/(r-h)`$。仍以 $`U`$ 表示全部大项的对数和。对均匀的 $`k`$ 元集 $`Q\subset L_h`$，记
```math
 f_h=\Pr\{u(Q)>U\}.
```
这是保留全部 $`h`$ 个中心时的零分比例。我们要证明星外正分边数为 $`o(1) f_hB`$，亦即 $`f_h=0`$ 时一条也没有。

### 6.1　最后几个中心

写 $`v_i=u_i+p_h`$。由 (19) 及 $`\bar w=o(1/n)`$，
```math
 \sum_{i\in L}(u_i+p_m)^2=O(\beta^2),\qquad U+kp_m=O(\beta^2).
```
两次平移只差
```math
 p_h-p_m=\frac{\sum_{i\in J_h\setminus J}(u_i+p_m)}{r-h}
 =O(\beta/n),
```
因为新增项数有界。故有
```math
 p_h=O(1/n),\quad \sum_{i\in L_h}v_i^2=O(\beta^2),\quad
 U_h:=\sum_{i\in L_h}v_i=U+kp_h=O(\beta^2),\quad
 \min_{i\in L_h} v_i\ge-(0.8+o(1))\beta .
 \tag{22}
```
首批中心均有 $`v_i\ge0.94\beta`$。

若 $`m<h`$，令 $`p_*=\sum_{i<h}u_i/(r-h+1)`$，$`\sigma^2=\sum_{i\ge h}(u_i+p_*)^2`$。条件于保留前 $`h-1`$ 项，得零分的概率至多为 $`fD_m/D_{h-1}=O(\beta)`$。由 (9) 有 $`\sum_{i\ge h}(u_i+p_*)<0`$。于是[单中心证明](left_gap.md)第 4 节式 (11) 至 (13) 给出
```math
 0<\sigma=O(\beta),\qquad u_h+p_*\ge c\sigma .
```
这里常数可依赖于 $`f/\beta`$ 的统一上界。该推导只需总体对数和为负、各项一致趋零、缩放后总预算小于剩余大项数、零分概率为 $`O(\beta)`$，抽样比例为 $`k/(n-h+1)\sim\beta`$。这也正是[完整星的尺度](star_scale.md)第 3 节使用的结论。于是
```math
 v_h=\left(1+\frac1{r-h}\right)(u_h+p_*)\ge c\sigma .
 \tag{23}
```
对 $`L_h`$ 的任意子集，将对数减去该子集平均数后的平方和均不超过 $`\sigma^2`$。因此无论 $`m=h`$ 或 $`m<h`$，所有中心的 $`v_i`$ 都为正。

### 6.2　先漏中心，再取一条星内边

固定实际漏掉的非空中心集 $`A\subseteq J_h`$，$`a=|A|\le k`$。先只考虑没有小项的边。在 $`L_h`$ 中均匀再漏掉 $`\ell=k-a`$ 个点，记作 $`A'`$。只对保留的中心作 (9) 的缩放，记
```math
 p=\frac{u(J_h\setminus A)}{r-h+a},\qquad
 b_i=u_i+p,\qquad U'=U+kp<0,\qquad
 M=b(A)=\frac{r-h}{r-h+a}v(A).
```
$`U'<0`$ 因为保留的中心数至多为 $`h-1`$。若 $`A`$ 与 $`J`$ 相交，则 $`M\ge0.93\beta`$。否则由 (23) 有 $`M\gtrsim\sigma`$。分别取 $`s=K\beta`$ 或 $`s=\sigma`$，$`K`$ 足够大。两种情形均有 $`M\gtrsim s>0`$，且 $`L_h`$ 上任一子集的中心化平方和至多为 $`s^2`$。

边的对数为 $`Z=U'-M-b(A')`$。给定 $`A'`$，在 $`L_h\setminus A'`$ 中均匀取 $`k`$ 项 $`Q`$。若 $`Z\ge0`$，令 $`t=Z+M`$，则 $`b(Q)`$ 的条件均值为 $`kZ/(n-h-\ell)\in[0,2\beta t]`$，方差不超过 $`4\beta s^2`$。由[单侧抽样概率](left_gap.md)式 (9) 和切比雪夫不等式，至少有 $`\beta/80`$ 的条件概率满足
```math
 U'<b(Q)\le 2\beta t+20s .
 \tag{24}
```
确实，达到均值的概率至少为 $`\beta/40`$，超过上界的概率至多为 $`\beta/100`$。其中 $`b(Q)>U'`$ 就是 $`u(Q)>U`$，不依赖 $`A`$。

### 6.3　反向取样时，首批中心需要更强的尾界

同一对不交集合可先取 $`Q`$ 再取 $`A'`$。给定 $`Q`$，令 $`X=-b(A')`$。在 $`Z\ge0`$ 且 (24) 发生时
```math
 X=t-U'\ge M,\qquad
 \mathbb E[X\mid Q]
 =\frac{\ell}{n-h-k}(M+b(Q)-U')\le O(\beta)(t-U').
```
这里使用了 $`s=O(M)`$。若只漏新增中心，则 $`X-\mathbb E[X\mid Q]\gtrsim\sigma`$，而条件方差至多 $`4\beta\sigma^2`$，反向概率为 $`O(\beta)`$。

若漏了首批中心，则 $`X-\mathbb E[X\mid Q]\ge0.9\beta`$。反向总体为 $`L_h\setminus Q`$ 上的 $`-b_i`$。减去该总体均值并除以 $`\beta`$ 后，最大项至多为 $`0.82`$，平方和为 $`O(1)`$。这是因为中心化可把 $`b_i`$ 换成 $`v_i`$，由 (22) 及柯西不等式，任意这样的剩余总体上 $`v_i`$ 的均值绝对值为 $`O(\beta/\sqrt n)`$。故 (18) 以 $`a=0.82,\ b=0.9,\ \epsilon=\beta`$ 给出反向概率为 $`o(\beta)`$，对所有 $`A,Q`$ 一致。

比较两个方向，由 (24) 得
```math
 \Pr(Z\ge0\mid A)\le
 \begin{cases}
 o(1) f_h,&A\cap J\ne\varnothing,\\
 O(1) f_h,&\varnothing\ne A\subseteq J_h\setminus J .
 \end{cases}
```
前一类的边至多 $`B`$ 条，后一类至多 $`(h-m)\beta B=O(\beta)B`$ 条。所以只用大项、漏掉至少一个中心的正分边数为 $`o(1) f_h B`$。

## 7　多得的分和含小项的边

仍用 (22) 的平移。固定所用小项数 $`b\ge0`$ 和所漏中心集 $`A\subseteq J_h`$，这次允许 $`A`$ 为空。还须在 $`L_h`$ 中漏掉 $`\ell=k+b-|A|`$ 项，记为 $`A'`$。只记大项乘积的对数
```math
 Z=U-u(A)-u(A')=U_h+bp_h-v(A)-v(A').
```
对 $`b=0`$ 只估计超出一分的部分，对 $`b\ge1`$ 估计全部正分。两者均须 $`Z\ge\log2`$。后者还要求 $`b\log2<Z\le\sqrt{(k+b)V_n}`$，故只可能 $`b<k`$。于是 $`\ell\le2k`$ 且 $`b|p_h|=O(\beta)`$。

记 $`t=U_h-v(A')=Z+v(A)-bp_h\ge(\log2)/2`$。给定 $`A'`$，在余下的 $`L_h`$ 中均匀取 $`k`$ 项 $`Q`$，有
```math
 \mathbb E[v(Q)\mid A']=\frac{kt}{n-h-\ell}\in[\beta t,2\beta t],
 \qquad \operatorname{Var}(v(Q)\mid A')=O(\beta^3).
```
由于 $`U_h=O(\beta^2)`$，至少以 $`1/2`$ 的条件概率有
```math
 U_h<v(Q)\le 4\beta t .
 \tag{25}
```
这一步使用平移后的 $`v_i`$，因 $`u(J_h)`$ 可以大于 $`\log2`$，原始总体的条件均值未必为正。

反向给定 $`Q`$，令 $`X=-v(A')`$。在 (25) 和 $`Z\ge\log2`$ 同时发生时，
```math
 \mathbb E[X\mid Q]=\frac{\ell}{n-h-k}(v(Q)-U_h)\le O(\beta)t,
 \qquad X=t-U_h .
```
故 $`W=X-\mathbb E[X\mid Q]\ge t/2\ge(\log2)/4`$，$`e^Z\le2e^{2W}`$。用 (22) 及[抽样指数矩界](dense_edge.md)式 (11) 得
```math
 \mathbb E[e^{4W}-1-4W\mid Q]=O(\beta^3).
```
在上述事件上 $`e^{2W}\ll e^{4W}-1-4W`$，而 $`v(Q)>U_h`$ 恰为星内零分事件。比较两个方向，可得
```math
 \mathbb E_{A'}[e^Z\mathbf1_{\{Z\ge\log2\}}]=O(\beta^3) f_h .
```
每组小项另乘上它们的乘积。固定 $`b`$，这些乘积之和至多为 $`E^b/b!`$，而所有 $`A,A'`$ 的选择数为 $`\binom n{k+b}\le\beta^{-b}B`$。故额外得分至多为
```math
 O(\beta^3)e^{E/\beta} f_h B=o(1) f_hB .
```
合并第 6 节，得到
```math
 D_h\le S\le (1-f_h)D_h+o(1) f_hB .
```
因 $`D_h/B\to e^{-C}>0`$，充分靠后必有 $`f_h=0`$，所有星外得分和额外得分也同时为零，得分构型恰为完整 $`h`$ 星。此处的 $`o(1)f_h`$ 均为一个趋零的非负系数乘以 $`f_h`$，不需要假设 $`f_h>0`$。

最后设中心几何平均为 $`x`$。对每个伙伴组的乘积要求取对数再平均，得到伙伴几何平均至少为 $`x^{-h/(r-h)}`$。只计这 $`n`$ 个原始大坐标就有
```math
 T_{\rm 原}\ge hx+(n-h)x^{-h/(r-h)}\ge T_h.
```
取等恰为 $`h`$ 个 $`a^{r-h}`$、$`n-h`$ 个 $`a^{-h}`$，其中 $`a=((n-h)/(r-h))^{1/r}`$，其余全为零。这一向量在 $`T_h`$ 实现 $`D_h`$，上一层的构造在 $`T_{h-1}`$ 实现 $`D_{h-1}>D_h`$。这就完成了由单点唯一性到 (2) 及构型结论的转移。

## 8　首个失效层和临界点的第二种分布

任取 $`C>0`$ 及 $`h\beta\to C`$。[临界过渡函数](dense_edge.md)定理一及端点展开给出
```math
 \frac{F_r(T_{h-1}-)}B\ \longrightarrow\ W_1(C/2).
```
严格左极限可用 $`T_{h-1}-\beta^2`$ 与 $`T_{h-1}`$ 夹住，两端对应相同的 $`C`$。又 $`D_h/B\to e^{-C}`$，所以 $`C>C_\dagger`$ 时最终严格反超。$`0<C<C_\dagger`$ 时第 2 节给出唯一性，再用第 3 至 7 节即可。

对于任意趋近满阶的参数序列，固定 $`C>C_\dagger`$，在 $`h=\lfloor C/\beta\rfloor`$ 处最终反超，故 $`\limsup\beta h_0\le C_\dagger`$。若下极限更小，抽取子列使 $`\beta h_0`$ 收敛至 $`[0,C_\dagger)`$ 内某点。正极限与前段矛盾，零极限与[完整星的尺度](star_scale.md)定理一矛盾。对构型或 (2) 的首个失效也完全相同。于是 (3) 成立。

最后若 $`C_\dagger`$ 处唯一，第 3 至 7 节对 $`h=h_0`$ 也会给出最终精确，与定义冲突。最优分布确实存在，故必有第二种分布。相反，取刚好在第一次失效之前的层，其斜率也趋于 $`C_\dagger`$。因此临界斜率上有最终精确和严格反超两种序列，仅给出 $`h\beta`$ 的极限无法再区分它们。 [变分稿第 7 节](id_variation.md)进一步确定了第二个最优分布恰为第 1 节的 $`Y_1`$，从而得到式 (3) 中的常数。

### 8.1　过渡曲线的割线斜率

对任一正半轴内的紧区间 $`K`$，若 $`C,C+s\in K,\ s>0`$，则
```math
 P(C)-P(C+s)\asymp_K s .
```
若 $`K\subset[C_\dagger,\infty)`$，还有
```math
 \boxed{\displaystyle R(C+s)-R(C)\asymp_K s.}
 \tag{26}
```
特别地，$`R`$ 在交换点左边恒为 1，右边的所有充分短割线都有严格为正的统一斜率下界。现在可直接由显式解求右导数，写 $`M_*=M(C_*)`$，则
```math
 R(C_*+s)=1+\left(1-\frac{e^{C_*-M_*}}{M_*^{-2}-1}\right)s+O(s^2).
```
下文另给出不依赖显式解的证明。第 9 节将用其中的加跳估计处理近似极值。

两式的上界来自 $`P`$ 非增及 $`R`$ 非降。对第一式的下界，取 $`C+s`$ 的最优者，$`t=-(C+s)`$，分布函数记为 $`F`$。因方差在 $`K`$ 上有界且 $`\max_K P<1`$，取固定 $`A>0`$ 充分大，就有 $`F(t+A)-P(C+s)\ge c_K>0`$。在 (4) 中用 $`x=-A,\ \epsilon=s/(A^2+2A)`$，计入零次和至少一次跳，即得下界 $`c_K(1-e^{-\epsilon})`$。

证明 (26) 的下界时，用到[变分稿](id_variation.md)定理一及定理三的负跳分支。取 $`C_j,C_j+s_j\in K`$，反设 $`s_j\downarrow0`$ 且
```math
 R(C_j+s_j)-R(C_j)=o(s_j).
```
抽子列使 $`C_j\to C`$。每个 $`C_j`$ 取一个非单位跳泊松的最优者 $`Y_j`$，在 $`C_j=C_\dagger`$ 时就选上述第二个最优者。抽取方差测度在扩充实轴上的弱极限，按第 3.2 节得到 $`Y_j\Rightarrow Y`$，其方差至多为 $`C`$，而 $`\Pr(Y\le-C)\ge P(C)`$。所以 $`Y`$ 也是最优者，第 2.1 节说明其方差必须为 $`C`$。因此没有质量逃至无穷远，方差测度在实轴上弱收敛。$`Y`$ 仍不能是单位跳泊松。若 $`C>C_\dagger`$，其通过率太低。若 $`C=C_\dagger<5/4`$，则由变分稿对 $`0<C<3`$ 的一致严格局部极大，$`Y_j`$ 在充分靠近单位跳泊松时只能严格落后，矛盾。

固定 $`0<x\le1`$，用 (4) 在 $`Y_j`$ 上加跳，取 $`\epsilon_j=s_j/(2x-x^2)`$。只数零次和一次跳，除以 $`R(C_j)`$，得到
```math
 1+o(s_j)\ge
 e^{s_j-\epsilon_j}
 \left(1+\epsilon_j\frac{\Pr(Y_j\le-C_j-x)}{P(C_j)}\right).
```
由开集下界得 $`\Pr(Y<-C-x)\le P(C)(1-x)^2`$。先将 $`x`$ 换成略小的数再趋回 $`x`$，便有闭不等式版本，即 (5) 在 $`0<x\le1`$ 成立。取 $`x=1`$ 又排除了高斯和负跳。大于 1 的跳由变分稿定理一式 (6) 排除，因为那里的中心化变量是 $`-Y`$。现在重复第 2.3 节，得到
```math
 C\ge-\log P(C)\ge\int(m\log m-m+1)\,d\Pi\ge C .
```
故 $`Y`$ 只能有单位跳，矛盾。这就给出所有充分短割线的统一下界。把任一较长区间等分后相加，即得 (26)。

## 9　不用交点精确解时的有限阶误差

本节只需单调性、局部变分条件和第 3 至 7 节的转移。使用第 1 节的显式解后，[第二层台阶稿](star_secondary.md)给出更强的统一误差 $`O_K(\beta+1/k)`$，并把 $`h_0`$ 缩到至多四层。本节保留直接比较随机抽样与无穷可分分布的估计。

写 $`c=h\beta`$，$`\epsilon=\beta^{1/3}+k^{-1/5}`$，$`\delta=\sqrt\beta+1/k`$。对任意包含在正半轴内的固定紧区间 $`K`$，当 $`c\in K`$ 时，
```math
 \boxed{\displaystyle
 P(c)-O_K(\delta)
 \le \frac{F_r(T_{h-1}-)}B
 \le P(c)+O_K(\epsilon),\qquad P(c)=W_1(c/2).}
 \tag{27}
```
而且首次失效层有双侧误差界
```math
 \boxed{\displaystyle
 C_\dagger-O(\beta^{1/3}+k^{-1/5})
 \le\beta h_0(n,r)
 \le C_\dagger+O(\sqrt\beta+1/k).}
 \tag{28}
```
在交换点以前，两条极限曲线完全重合，故 (28) 的左侧不能仅由 (27) 给出。那里还要用第 5 节的逐分估计排除趋向单位跳的序列。以下常数可依赖 $`K`$，不要求 $`k`$ 与 $`1/\beta`$ 的相对大小固定。

### 9.1　两个预算展开

对 $`0\le x\le h`$，$`k/(r-x)=\beta(1+O_K(\beta+1/k))`$，且 $`T_x/r=1+O(\beta)`$。用[端点导数](star_scale.md)第 2.2 节的公式，
```math
 -T'_x=\tfrac12\beta^2(1+O_K(\beta+1/k)).
```
积分并对 $`D_h/B`$ 的连乘取对数，得
```math
 \frac{n-T_{h-1}}\beta=c/2+O_K(\beta+1/k),\qquad
 D_h/B=e^{-c}+O_K(\beta+1/k).
 \tag{29}
```
第一式把端点换成 $`T_h`$ 或 $`T_{h-1}-\beta^2`$ 仍成立。

### 9.2　用卷积根直接构造有限向量

取参数 $`C'=c+L\delta`$，其中 $`L>0`$ 是稍后选择的常数。先允许 $`C'`$ 在正半轴内包含 $`K`$ 的一个稍大紧区间 $`K'`$ 内变化。令 $`Y`$ 是 $`P(C')`$ 的最优者，均值为零、方差为 $`C'`$。它的所有跳幅有统一界。事实上，采用[变分稿](id_variation.md)定理一，那里 $`S=-Y`$。取一个固定的充分大正数 $`A`$，由方差界及 $`\sup_{K'}P<1`$，有
$`\Pr(Y\le A-C')-P(C')\ge c_K>0`$。
故该稿式 (5) 中的 $`\rho\ge c_K/(A+A^2/2)`$，再用其式 (6) 即得跳幅界。

独立取 $`n`$ 个同分布的 $`Z_i`$，每个服从 $`Y`$ 的 $`k`$ 次卷积根。它们均值为零，方差为 $`C'/k`$。对固定 $`s=\pm2`$，
```math
 \mathbb E e^{sZ_i}=1+O_K(1/k).
```
这是因为其方差测度为 $`Y`$ 的方差测度除以 $`k`$，对数矩母函数的核 $`(e^{sy}-1-sy)/y^2`$ 在有界跳幅上有界。也可先对有限个泊松跳证明，再用同样的界控制两倍指数矩并取弱极限。

置
```math
 A_n=\beta\sum_{i=1}^n Z_i,\qquad
 H_n=\frac1\beta\sum_{i=1}^n(e^{\beta Z_i}-1-\beta Z_i),\qquad
 U_n=\frac1B\sum_{|I|=k}\mathbf1_{\{\sum_{i\in I} Z_i\le-C'\}} .
```
有
```math
 \mathbb E A_n=0,\quad
 \mathbb E H_n=C'/2+O_K(\beta),\quad
 \mathbb E U_n=P(C'),\qquad
 \operatorname{Var}A_n+\operatorname{Var}H_n+\operatorname{Var}U_n=O_K(\beta).
 \tag{30}
```
对 $`H_n`$，泰勒三阶余项的期望及每个括号的二阶矩分别为 $`O_K(\beta^3/k)`$、$`O_K(\beta^4/k)`$，因为 $`|z|^j e^{|z|}\ll e^{2z}+e^{-2z}-2`$ 对 $`j=3,4`$ 成立。对 $`U_n`$，任取 $`k`$ 项之和都恰有 $`Y`$ 的分布。独立均匀排列后取 $`\lfloor n/k\rfloor`$ 个不交的 $`k`$ 元组，将这些示性函数平均，方差为 $`O(\beta)`$。给定全部 $`Z_i`$ 再对排列取条件期望得到 $`U_n`$，方差只会下降。

故可取同一次实现，使 $`|A_n|,|H_n-C'/2|,|U_n-P(C')|`$ 都为 $`O_K(\sqrt\beta)`$。将 $`e^{\beta Z_i}`$ 统一缩放到总和 $`T=T_{h-1}-\beta^2`$。遗漏 $`k`$ 项时，只要它们的 $`Z_i`$ 之和不超过
```math
 \begin{aligned}
 t_n&=\sum_i Z_i+\frac r\beta\log\frac Tn
       -\frac r\beta\log\left(1+\frac{A_n+\beta H_n}n\right)\\
 &\ge A_n-(1-\beta)H_n-c/2-O_K(\beta+1/k)
 \ge -(C'+c)/2-O_K(\delta),
 \end{aligned}
```
就能得一分。这里用了 $`\log(1+x)\le x`$ 和 (29)。选 $`L`$ 足够大即可有 $`t_n\ge-C'`$，于是归一化得分至少为 $`U_n\ge P(c)-O_K(\delta)`$，最后一步用第 8.1 节的连续模量。此构造允许最优分布有无穷多个小跳。

### 9.3　从有限总体到复合泊松的定量比较

先给一个光滑检验函数的估计。设实数 $`b_1,\ldots,b_n`$ 总和为零，$`v=\beta\sum b_i^2=O(1)`$。记 $`W`$ 为无放回均匀取 $`k`$ 项的和，$`W'`$ 为独立有放回取 $`k`$ 项的和，$`\widehat W`$ 为独立有放回取 $`\operatorname{Pois}(k)`$ 项的和。后者是均值为零、方差为 $`v`$ 的无穷可分随机量。对有界且前四阶导数连续有界的 $`f`$，
```math
 \left|\mathbb E f(W)-\mathbb E f(\widehat W)\right|
 \le O\left(\beta\|f''\|_\infty+k^{-1}\|f^{(4)}\|_\infty\right).
 \tag{31}
```

**第一步。** 依次取有放回的均匀下标。第 $`j`$ 个下标若没被已构成的无放回序列用过，就直接接受，否则另从未用下标里均匀取一个。记无放回序列为 $`i_1,\ldots,i_k`$。给定这个有序序列，有放回的第 $`j`$ 个值条件均值为
```math
 \frac{n-j+1}{n}b_{i_j}+\frac1n\sum_{a<j}b_{i_a},
```
因为后续生成只依赖当前已接受的下标。再给定无序集，对均匀顺序平均可知 $`\mathbb E[W'\mid W]=W`$。于是
```math
 \mathbb E(W'-W)^2=\operatorname{Var}W'-\operatorname{Var}W
 =v(k-1)/(n-1)=O(\beta).
```
在 $`W`$ 处展开 $`f(W')`$，一次项条件期望为零，即得第一项代价。

**第二步。** 写 $`Tf(x)=n^{-1}\sum_i f(x+b_i)`$，$`D=T-I`$。因均值为零，$`\|Df\|_\infty\le(v/2k)\|f''\|_\infty`$，故 $`\|D^2 f\|_\infty\le(v/2k)^2\|f^{(4)}\|_\infty`$。$`e^{tD}`$ 对应平均跳数为 $`t`$ 的泊松抽样，是上确界范数的压缩算子。因此
```math
 (e^D-T)f=\int_0^1(1-t)e^{tD}D^2 f\,dt .
```
比较 $`T^k`$ 和 $`e^{kD}`$ 的望远镜和，因两算子交换，误差至多 $`k\|(e^D-T)f\|_\infty`$，得第二项代价。

现在取一个固定的 $`C^4`$ 下降函数，在 0 左侧为 1，在 1 右侧为零，中间取值在 $`[0,1]`$，如将 $`u^4(1-u)^4`$ 在 $`[0,1]`$ 上的归一化积分从 1 中减去。把过渡区移至 $`[t,t+\epsilon]`$，由 (31) 得到对所有实数 $`t`$ 一致的
```math
 \Pr(W\le t)\le\Pr(\widehat W\le t+\epsilon)
 +O(\beta\epsilon^{-2}+k^{-1}\epsilon^{-4})
 \le\Pr(\widehat W\le t+\epsilon)+O(\epsilon).
 \tag{32}
```

### 9.4　应用于有限阶上界

只需处理预算严格小于 $`T_{h-1}`$ 且得分 $`S\ge D_h`$ 的向量。按第 3.1 节补足到至少 $`T_h`$，并沿用 (7) 的记号。该节估计对 $`c\in K`$ 一致，因为若不一致可先取 $`c`$ 收敛的子列，且第 3.1 节只用了 $`D_h/B`$ 离开零和端点预算的阶。取
```math
 b_i=(u_i-U/n)/\beta,\qquad v=\beta\sum b_i^2\le V_n/\beta=O_K(1).
```
这次 (32) 中的 $`W`$ 正是 (7) 中的 $`W`$ 除以 $`\beta`$。由 $`\max|u_i|\le\sqrt{V_n}=O_K(\sqrt\beta)`$ 及 (29)，
```math
 \frac{(1-\beta)U}{\beta}
 \le-\frac{c+v}2+O_K(\sqrt\beta+1/k).
```
所以取 $`c'=c-L'\epsilon`$，固定 $`L'`$ 足够大，便有
```math
 \frac SB\le p_n+O_K(\epsilon),\qquad
 p_n=\Pr\{\widehat W\le-(c'+v)/2\}.
 \tag{33}
```
由 $`p_n\le P(c')`$ 和第 8.1 节得 (27) 的上界。特别地，(33) 用到的方差测度恰为第 3.2 节的 $`\nu_n`$。

### 9.5　首次失效层的误差

由 (26)、(27) 和 (29)，当 $`c>C_\dagger+L\delta`$ 且 $`c`$ 仍在交换点的某个固定邻域内时，取固定 $`L`$ 充分大，必有严格反超。层间距 $`\beta\le\delta`$，这证明 (28) 的右侧。

反设左侧不成立。由 (3) 可沿一列首次失效层取 $`c\to C_\dagger`$ 且 $`(C_\dagger-c)/\epsilon\to+\infty`$。选一列预算严格小于 $`T_{h-1}`$、得分至少为 $`D_h`$ 且不是完整 $`h`$ 星的向量。若研究的是构型或其他端点结论的失效，同样能选到这种向量，因为第 7 节末尾从完整星推出所有端点结论。由 (33)、(29)，置 $`s=C_\dagger-c'`$，有
```math
 1\ge e^{c'}p_n\ge1-O(\epsilon)=1-o(s).
```
抽取 $`\nu_n`$ 在扩充实轴上的弱极限，$`v\to v_0`$，$`\widehat W`$ 相应地弱收敛至某个 $`Y`$，记其方差为 $`V\le v_0`$。由闭集上界，
```math
 P(C_\dagger)\le\Pr\{Y\le-(C_\dagger+v_0)/2\}
 \le P(C_\dagger+v_0-V).
```
由 $`P`$ 严格递减知 $`V=v_0`$，故 $`Y`$ 是 $`C_\dagger`$ 的最优者，第 2.1 节给出 $`V=C_\dagger`$。

固定 $`0<x\le1`$，把 (4) 用于 $`\widehat W`$，取强度 $`a=s/(2x-x^2)`$，使新参数为 $`C_\dagger`$。于是
```math
 1\ge e^{c'}p_n\, e^{s-a}
 \left(1+a\frac{\Pr(\widehat W\le-(c'+v)/2-x)}{p_n}\right).
```
由于 $`e^{c'}p_n\ge1-o(s)`$，第 8.1 节同样的开集和熵论证说明 $`Y`$ 必为单位跳泊松。故 $`\nu_n\to C_\dagger\delta_1`$。原向量的 $`E/\beta\to0`$ 也随之成立，因为 (7) 的通过概率离开零，极限泊松在 $`-C_\dagger`$ 以下没有质量。这样第 3.2 节的 (8) 全部成立。第 4 至 7 节从 (8) 出发，只需 $`c`$ 的极限小于 $`5/4`$，即迫使这些向量最终都是完整星，矛盾。式 (28) 得证。
