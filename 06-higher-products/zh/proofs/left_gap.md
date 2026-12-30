# 整数左侧的最后一段平台与完整星

## 1　结论

给定整数 $`r\ge3`$，以 $`F_r(t)`$ 表示总和不超过 $`t`$ 的任意有限列非负实数能得到的最大分数。每个 $`r`$ 元下标集 $`I`$ 给出 $`\lfloor\prod_{i\in I}x_i\rfloor`$ 分。以 $`g_r(M)`$ 表示达到至少 $`M`$ 分的最低成本。对整数 $`n>r`$ 记
```math
 k=n-r,\qquad \alpha=r/n,\qquad \beta=k/n,\qquad
 B=\binom nr,\qquad D=\binom{n-1}{r-1}=\alpha B .
```

**定理一。** 对所有这样的 $`(n,r)`$，
```math
 \boxed{\displaystyle
 \frac{\alpha\min(\alpha,\beta)}{680}
 \ \le\ \frac{B-F_r(n-)}B\ \le\ \beta .}
 \tag{1}
```
特别地，若 $`n/r`$ 有界，则整数点处的跳跃与 $`\binom{n-1}r`$ 同阶。对固定 $`r`$，下界的量级为 $`n^{r-2}`$，可与[另一条下界](one_gaps.md)式 (6) 取大者。

**定理二。** 存在绝对常数 $`c>0`$，当 $`1\le k\le cn`$ 时有
```math
 \boxed{\displaystyle F_r(n-)=D,\qquad
 g_r(D)=r\left(\frac{n-1}{r-1}\right)^{(r-1)/r},\qquad
 g_r(D+1)=n .}
 \tag{2}
```
更强地，任意总和严格小于 $`n`$、得分至少为 $`D`$ 的向量，都有如下结构。可以选出 $`n`$ 项，其中有一个中心点。所有含中心点、其余 $`r-1`$ 点从这 $`n-1`$ 个伙伴中选出的组合各得一分。其他所有组合都得零分，包括用到所选 $`n`$ 项以外任何一项的组合。下文称这种正边族为**完整星**。

令 $`a=((n-1)/(r-1))^{1/r}`$。在 (2) 的左端点 $`g_r(D)`$，最优向量删去零项并忽略排列后唯一，等于
```math
 (a^{r-1},\underbrace{1/a,\ldots,1/a}_{n-1}).
```
故在 $`k=o(n)`$ 下，整数左侧的最后一个平台长度和随后一跳的高度分别为
```math
 n-g_r(D)\sim\frac12(k/n)^2,\qquad
 F_r(n)-F_r(n-)=\binom{n-1}r .
 \tag{3}
```
第 7 节的定理三将此结果扩展到整数左侧连续 $`h`$ 层平台，只需 $`h^4\beta`$ 足够小。证明不给常数 $`c`$ 的最佳值。所有渐近量都在 $`\beta\to0`$ 下使用，估计对向量、项数和其余参数一致。

## 2　剔除小项后，恰好留下 $`n`$ 项

令 $`T<n`$，删去零项，记
```math
 P_I=\prod_{i\in I}x_i,\quad q_I=\lfloor P_I\rfloor,\quad
 S=\sum_Iq_I,\quad g_i=\sum_{I\ni i}q_I,\quad
 \delta=(B-S)/B .
```
记 $`\phi(u)=u-1-\log u`$，
```math
 \lambda=\frac1r\sum_{j=0}^{r-1}\frac j{n-j}
 \ge\frac{r-1}{2n}\ge\alpha/3 .
```
以下先证一个约化结论。若
```math
 \delta<\alpha^2/680 ,
 \tag{4}
```
则至少为 $`1/2`$ 的坐标恰有 $`n`$ 个。证明始终在原向量上进行，无须合并坐标。

称 $`x_i<1/2`$ 的坐标为小项。记它们的和为 $`E`$，涉及小项的总分为 $`R`$。剩余 $`m`$ 项上的分数记为 $`S'=S-R`$，其中超出每条边一分的部分记为 $`G=\sum_{I\text{ 留下}}(q_I-1)_+`$。由[按大小无放回抽样](one_gaps.md)式 (9)，
```math
 \delta B\ge \lambda\left(
 \sum_i g_i\phi(x_i)+\sum_{q_I\ge1}q_I\log q_I\right).
 \tag{5}
```
小项满足 $`\phi(x_i)>\log2-1/2>0.19`$，且 $`q\log q\ge2\log2\,(q-1)`$ 对整数 $`q\ge1`$ 成立，故
```math
 \frac{R+G}{B}\le\frac{\delta}{0.19\lambda}\le\frac{16\delta}{\alpha},
 \qquad
 \mu:=\frac{B-S'}B\le\frac{17\delta}{\alpha}<\frac{\alpha}{40}.
 \tag{6}
```

记 $`C_r(t)=t(t-1)\cdots(t-r+1)/r!`$。删除全部小项后，由[连续上界](higher.md)和 $`C_r`$ 在 $`[n-1,n]`$ 上的弦界，
```math
 S'\le C_r(n-\min(E,1))\le B-D\min(E,1).
```
从而 $`E\le\mu/\alpha<1/40`$。同理，逐个删除留下的坐标可得它们的原始加权度数 $`g_i\ge D/2-\delta B>0.49D`$。代回 (5) 得
```math
 \sum_{x_i\ge1/2}\phi(x_i)\le
 \frac{\delta}{0.49\alpha\lambda}<\frac1{100}.
 \tag{7}
```

若 $`m>n`$，在留下的向量上用[两种抽样的相对熵](one_gaps.md)式 (17)，取 $`f_0=r/(n+1)`$，$`s_0=\mu`$。该式仅使用总和小于 $`n`$ 和分数下界，不要求任意两项同属正边。于是 (7) 左侧大于
$`\log(f_0/\mu)-1>\log 32-1`$，矛盾。

若 $`m<n`$，[均值上界](one_gaps.md)式 (10) 给出 $`\mu>r(r-1)/(2(n-1)^2)\ge\alpha^2/3`$，当 $`\alpha\ge1/2`$ 时已矛盾。若 $`\alpha<1/2`$，还须估计小项能补回多少分。在留下的坐标中补零至 $`n-1`$ 项，再将总和放宽到 $`n-E`$ 后均分。小项的 $`j`$ 阶初等对称多项式至多为 $`E^j/j!`$，因此
```math
 S\le L(E),\qquad
 L(t)=[z^r](1+x(t)z)^{n-1}e^{tz},\quad
 x(t)=\frac{n-t}{n-1}.
```
这里 $`[z^r]`$ 表示取幂级数系数。由同一个均值上界，$`L(0)\le B(1-\alpha^2/3)`$。对 $`0\le t\le E`$，
```math
 L'(t)=x(t)[z^{r-2}](1+x(t)z)^{n-2}e^{tz}
 \le x(t)^{r-1}\binom{n-2}{r-2} e^t<3\alpha^2 B .
```
这是因为 $`r<n/2`$，所以把 $`r-2`$ 减小只会使二项式系数减小，且 $`x(t)^{r-1}\le e`$。故 $`S/B\le1-\alpha^2(1/3-3/40)`$，又与 (4) 矛盾。于是 $`m=n`$。

## 3　均匀抽样的单侧概率

设 $`N\ge4`$ 个实数 $`b_i`$ 的和为零。取均匀的 $`\ell`$ 元子集，$`1\le\ell\le N/2`$，记其中的和为 $`Y`$，$`\tau=\ell/N`$，$`s_j=\sum b_i^j`$。有
```math
 \mathbb E Y^2\ge\tfrac12\tau s_2,\qquad
 \mathbb E Y^4\le \tau s_4+3\tau^2s_2^2
 \le\tfrac52\tau s_2^2 .
 \tag{8}
```
事实上设 $`p_j=\binom\ell j/\binom Nj`$，展开并用 $`\sum b_i=0`$ 即得
```math
 \mathbb E Y^2=(p_1-p_2)s_2,\quad
 \mathbb E Y^4=(p_1-7p_2+12p_3-6p_4)s_4
      +3(p_2-2p_3+p_4)s_2^2.
```
用 $`p_3\le p_2/2`$，$`p_2\le\tau^2`$ 即可。若 $`s_2>0`$，由 $`\mathbb E Y_+=\mathbb E|Y|/2`$、柯西不等式和插值，
```math
 \mathbb P(Y>0)\ge
 \frac{(\mathbb E|Y|)^2}{4\mathbb E Y^2}
 \ge \frac{(\mathbb E Y^2)^2}{4\mathbb E Y^4}
 \ge \frac{\tau}{40}.
 \tag{9}
```
因此对任意总体，均匀抽取 $`\ell`$ 项所得的和至少等于其期望的概率不小于 $`\tau/40`$。常数总体也适用这一弱不等式。

在 (4) 下，对第 2 节留下的 $`n`$ 个坐标记
```math
 u_i=\log x_i,\quad U=\sum_{i=1}^n u_i<0,\qquad
 V=\sum_{i=1}^n u_i^2,\qquad u(A)=\sum_{i\in A}u_i .
```
令 $`f_0'`$ 为这 $`n`$ 项中均匀 $`r`$ 元组零分的概率。用 (9) 取 $`\ell=\min(r,k)`$。若 $`r\le k`$，对 $`-u_i`$ 抽样，若 $`r>k`$，则对被漏掉的 $`k`$ 项的 $`u_i`$ 抽样。两种情形都给出
```math
 \frac{\min(\alpha,\beta)}{40}\le f_0'
 =\delta+\frac{R+G}B\le \frac{17\delta}{\alpha},
 \tag{10}
```
因为上述两种抽样事件都保证所留 $`r`$ 项的对数和不超过 $`\alpha U<0`$，因而该边得零分。这证明 (1) 的下界，若 (4) 失效则下界直接成立。

上界由完整星实现。在 $`x>0`$ 时，向量 $`(x,x^{-1/(r-1)},\ldots,x^{-1/(r-1)})`$ 有 $`n`$ 项，含首项的每条边都得一分。成本 $`x+(n-1)x^{-1/(r-1)}`$ 在 $`x=1`$ 处取 $`n`$，导数为 $`-k/(r-1)<0`$，故取略大于 1 的 $`x`$ 即可。

## 4　接近满阶时必有一个突出的正坐标

以下证明定理二。令 $`\beta\to0`$，假定 $`S\ge D`$，则 $`\delta\le\beta`$，最终满足 (4)。沿用留下的 $`n`$ 项的记号。由 (6)、(7)、(10)，
```math
 f_0'=O(\beta),\qquad \sum_{i=1}^n\phi(x_i)=O(\beta).
```
故所有 $`u_i=o(1)`$ 一致成立，且 $`e^u-1-u\ge u^2/3`$ 在此范围成立。由总和条件，
```math
 E+V/3\le E+\sum_{i=1}^n\phi(x_i)<-U .
```

若 $`Z`$ 为均匀 $`r`$ 元组的对数和，则
```math
 \mathbb E Z=\alpha U,\qquad
 \operatorname{Var}Z=\frac{rk}{n(n-1)}
 \sum_{i=1}^n(u_i-U/n)^2\le 2\beta V .
```
由 $`-\mathbb E Z\le\mathbb E[(-Z)\mathbf1_{Z<0}]`$ 和柯西不等式，
```math
 \alpha^2 U^2\le f_0'(\operatorname{Var}Z+\alpha^2U^2).
```
综合得
```math
 |U|=O(\beta\sqrt V),\qquad V=O(\beta^2),\qquad E=O(\beta^2).
 \tag{11}
```

**关键点。** 重排使 $`u_1=\max_i u_i`$，则存在绝对常数 $`c_1>0`$ 使
```math
 u_1\ge c_1\sqrt V .
 \tag{12}
```
这里需要的是正方向的大坐标。仅凭绝对值大还不足以确定星的中心。

为证 (12)，将 $`u_i-U/n`$ 除以其二范数，得到总和为零、平方和为 1 的 $`b_i`$。由 (11)，该二范数为 $`(1+o(1))\sqrt V`$。随机漏掉 $`k`$ 项，记所漏的 $`b_i`$ 之和为 $`Y`$。若 $`Y>0`$，所留的对数和严格小于 $`\alpha U<0`$，故 $`\mathbb P(Y>0)=O(\beta)`$。由 (8) 和插值，
```math
 \mathbb E Y_+=\tfrac12\mathbb E|Y|\gtrsim\beta,
 \qquad
 \mathbb E Y_+^4\ge
 \frac{(\mathbb E Y_+)^4}{\mathbb P(Y>0)^3}\gtrsim\beta .
 \tag{13}
```
符号 $`\gtrsim`$ 表示左边至少为右边的某个绝对正常数倍。

若沿某列向量有 $`\max b_i=o(1)`$，则在 $`-h`$ 处截去负尾，取 $`h=\sqrt\beta`$，$`b_i'=\max(b_i,-h)`$。截去的总量至多 $`\sum b_i^2/h=1/h`$，抽到的 $`k`$ 项之和因此有期望 $`0\le m_0\le\beta/h`$。把 $`b_i'`$ 减去总体平均后，平方和至多 1，最大绝对值为 $`o(1)`$，四次幂和为 $`o(1)`$。其抽样和 $`Y'`$ 由 (8) 满足 $`\mathbb E(Y')^4=o(\beta)`$。但 $`Y_+\le |Y'|+m_0`$，且 $`m_0^4\le\beta^2`$，与 (13) 矛盾。因此 $`\max b_i`$ 一致地离开零，结合 (11) 即得 (12)。

## 5　用含中心点的零分边控制其他得分

令 $`L=\{2,\ldots,n\}`$，取均匀的 $`k`$ 元子集 $`C\subset L`$，定义
```math
 f=\mathbb P\{u(C)>U\}.
```
这就是含中心点 1 的 $`D`$ 条边之中零分边的比例。我们要证明，漏掉中心点的边、含中心点的额外分和涉及小项的得分，合计至多为 $`O(\beta)fB`$。若 $`f>0`$，这比损失的 $`fD`$ 分少。若 $`f=0`$，这三笔得分也全为零。

对 $`0\le j<k`$、$`\varepsilon\in\{0,1\}`$，考虑从 $`n`$ 项中漏掉 $`k+j`$ 项，并规定恰在 $`\varepsilon=1`$ 时漏掉中心点。遗漏集合为
```math
 A=\begin{cases}A'&\varepsilon=0,\\A'\cup\{1\}&\varepsilon=1,\end{cases}\qquad
 A'\subset L,\quad |A'|=\ell=k+j-\varepsilon .
```
从所有这样的 $`A'`$ 中均匀选取，记所留部分的对数和为 $`Z_A=U-u(A)`$。这里 $`j`$ 表示一条边另外用了多少个小项。设
```math
 h=\begin{cases}
 0,&(j,\varepsilon)=(0,1),\\
 \log2,&\text{其他情形}.
 \end{cases}
```
我们证明一致估计
```math
 \mathbb E_{A'}\!\left[e^{Z_A}\mathbf1_{Z_A\ge h}\right]
 \le
 \begin{cases}
 O(f),&(j,\varepsilon)=(0,1),\\
 O(Vf),&\text{其他情形}.
 \end{cases}
 \tag{14}
```
第一行允许漏掉中心点的普通一分边。第二行中，$`j=0`$ 时只关心额外分，$`j>0`$ 时每个小项小于 $`1/2`$，所以所留部分的乘积至少为 2 才可能得分。

### 5.1　从得分边出发

令 $`(A',C)`$ 在 $`L`$ 内所有大小分别为 $`\ell,k`$ 的不交有序对子中均匀抽取。两边的边际分布仍然均匀。固定 $`A'`$ 时，$`C`$ 是从 $`L\setminus A'`$ 里抽取的 $`k`$ 元组。写
```math
 t=Z_A+\varepsilon u_1=U-u(A'),\qquad
 \rho=\frac{k}{n-1-\ell}.
```
若 $`Z_A\ge h`$，则 $`t\ge u_1>0`$，因为 (11) 使 $`u_1=o(1)`$。条件均值、方差满足
```math
 \mathbb E[u(C)\mid A']=\rho(t-u_1)\ge0,\qquad
 \operatorname{Var}(u(C)\mid A')\le 4\beta V .
```
方差用的是第 4 节同一个无放回公式。因 $`\ell<2k`$，对足够小的 $`\beta`$ 有 $`\beta\le\rho\le2\beta`$。由 (9)，$`u(C)`$ 至少等于其条件期望的概率不小于 $`\beta/40`$。再用方差去掉高出条件期望 $`20\sqrt V`$ 以上的部分，余下概率仍至少为 $`\beta/80`$。于是给定任意满足 $`Z_A\ge h`$ 的 $`A'`$，下列事件的条件概率至少为 $`\beta/80`$，
```math
 \mathcal E=\{\,u(C)>U,\quad u(C)\le2\beta t+20\sqrt V\,\}.
 \tag{15}
```
其中严格不等号用到了 $`U<0`$。

### 5.2　反过来固定一条零分边

给定 $`C`$，令 $`X=-u(A')`$，$`W=X-\mathbb E[X\mid C]`$。此时 $`A'`$ 从 $`L\setminus C`$ 均匀抽取。若 $`Z_A\ge h`$ 且 (15) 成立，则
```math
 \mathbb E[X\mid C]=
 \frac{\ell}{n-1-k}(u_1+u(C)-U)
 \le 3\beta(u_1+2\beta t+20\sqrt V+|U|)\le t/2 .
```
末步由 (11)、(12) 和 $`t\ge u_1`$ 得出，且对 $`j`$ 一致。故
```math
 W=t-U-\mathbb E[X\mid C]\ge t/2,\qquad
 e^{Z_A}\le e^{2W}.
 \tag{16}
```

给定 $`C`$ 的中心化抽样和 $`W`$ 还有一致的指数矩估计，
```math
 \mathbb E[e^{4W}-1-4W\mid C]=O(\beta V).
 \tag{17}
```
事实上，将 $`L\setminus C`$ 上的 $`-u_i`$ 减去其平均，得 $`v_i`$。这些数的绝对值至多为 $`2\sqrt V=o(1)`$，平方和至多为 $`V`$。由初等对称多项式的均值上界，
```math
 \mathbb E[e^{4W}\mid C]
 \le\left(\frac{\sum_{i\in L\setminus C}e^{4v_i}}{n-1-k}\right)^\ell
 \le \left(1+O(V/(n-1-k))\right)^\ell\le e^{O(\beta V)} .
```
由 $`\mathbb E[W\mid C]=0`$ 即得 (17)，$`\ell=0`$ 的情形也成立。

对 $`0<a\le1`$、$`w\ge a`$，有 $`e^{2w}\le O(a^{-2})(e^{4w}-1-4w)`$，可在 $`w\le1`$ 和 $`w>1`$ 两段直接验证。因此由 (16)、(17)，
```math
 \mathbb E[e^{Z_A}\mathbf1_{Z_A\ge h}\mathbf1_{\mathcal E}\mid C]
 \le\mathbf1_{\{u(C)>U\}}
 \begin{cases}
 O(\beta),&(j,\varepsilon)=(0,1),\\
 O(\beta V),&\text{其他情形}.
 \end{cases}
```
第一行取 $`a=u_1/2`$ 并用 (12)，第二行取 $`a=(\log2)/2`$。现在对 $`C`$ 平均，再用第 5.1 节给出的条件概率下界 $`\beta/80`$，得到 (14)。这一步同时限制了得额外分的边数和每条边可以给出的分数。

## 6　求和与精确平台

在含中心点的 $`D`$ 条边中，正边数为 $`(1-f)D`$，额外分由 (14) 第二行至多为 $`O(Vf)D`$。不含中心点的 $`\binom{n-1}r=\beta B`$ 条边上的全部分数，由 (14) 第一行至多为 $`O(f)\beta B`$。这里都只数完全由留下的 $`n`$ 项组成的边。

再看一条含有 $`j\ge1`$ 个小项的正边。其余 $`r-j`$ 个坐标在原 $`n`$ 项中漏掉 $`k+j`$ 个，故
```math
 j\log2< Z_A=U-u(A)\le\sqrt{(k+j)V}.
```
若 $`j\ge k`$，将推出 $`j(\log2)^2<2V`$，与 (11) 矛盾。因此只须考虑 $`1\le j<k`$。每个固定的小项组都可按是否漏掉中心点分成两类，用 (14) 第二行控制。再把所有 $`j`$ 个小项的乘积加总，以 $`E^j/j!`$ 为上界，即有
```math
 R\le O(Vf)\sum_{1\le j<k}\binom n{r-j}\frac{E^j}{j!}
 \le O(Vf) B\,(e^{E/\beta}-1)=O(\beta Vf)B.
```
中间用了 $`\binom n{r-j}/B\le(r/(k+1))^j\le\beta^{-j}`$。即使小项个数没有先验上界，估计也一致。

综合可得
```math
 D\le S\le (1-f)D+O(\beta)fB .
```
由于 $`D=(1-\beta)B`$，只要 $`\beta`$ 足够小，必有 $`f=0`$。由上述逐组上界，额外分和星外得分同时为零。这证明了完整星结论。整个论证对任意 $`\beta\to0`$ 的序列成立，故确实存在适用于所有整数对的绝对常数 $`c>0`$。

最后求成本。若中心点为 $`x`$，则其余 $`n-1`$ 项中任取 $`r-1`$ 项的乘积都至少为 $`1/x`$，由算术几何平均不等式，每组平均至少为 $`x^{-1/(r-1)}`$。再对组取平均，得
```math
 T\ge x+(n-1)x^{-1/(r-1)}\ge r\left(\frac{n-1}{r-1}\right)^{(r-1)/r}.
```
最右端由第 3 节的构造在唯一的极小点 $`x=a^{r-1}`$ 实现，且严格小于 $`n`$。等号要求没有其他正坐标，且每个伙伴组内都取等，所以所有伙伴相等。又 $`F_r(n)=B`$，于是 (2) 成立。

令 $`\theta=(r-1)/r`$、$`v=k/(r-1)`$，则
```math
 n-g_r(D)=r\left(1+\theta v-(1+v)^\theta\right)
 \sim \tfrac12 r\theta(1-\theta)v^2
 =\frac{k^2}{2r(r-1)} .
```
这里二阶余项只差一个 $`(1+\xi)^{\theta-2}`$ 因子，$`0<\xi<v=o(1)`$，所以等价式对变化的 $`\theta`$ 也成立。这就给出 (3)。

## 7　连续多层平台

上一结论可同时控制许多层，层数也可以随 $`n`$ 增长。定义
```math
 T_j=r\left(\frac{n-j}{r-j}\right)^{(r-j)/r},\qquad
 D_j=\binom{n-j}{r-j}\qquad(0\le j<r).
```
这里 $`T_0=n`$，$`D_0=B`$。函数 $`s\log(1+k/s)`$ 严格递增，所以 $`T_j`$ 严格递减。

**定理三。** 存在绝对常数 $`c_2>0`$，只要 $`1\le h<r`$ 且
```math
 h^4 k/n\le c_2,
```
便同时对 $`1\le j\le h`$ 有
```math
 \boxed{\displaystyle
 F_r(T_{j-1}-)=D_j,\qquad g_r(D_j)=T_j,\qquad g_r(D_j+1)=T_{j-1}.}
 \tag{18}
```
更强地，总和小于 $`T_{j-1}`$ 且得分至少为 $`D_j`$ 的任意向量，其全部正边恰为 $`n`$ 项中包含指定 $`j`$ 个中心点的所有 $`r`$ 元组，且各得一分。在 $`T_j`$ 处，达到 $`D_j`$ 的向量删去零项后唯一到排列，恰有 $`j`$ 个 $`a_j^{r-j}`$ 和 $`n-j`$ 个 $`a_j^{-j}`$，其中 $`a_j=((n-j)/(r-j))^{1/r}`$。

以下沿 $`h^4\beta\to0`$ 证明第 $`h`$ 层，所有隐含常数均为绝对常数。由此便有绝对的 $`c_2`$，再对各个 $`j\le h`$ 分别应用即可。假定
```math
 T<T_{h-1},\qquad S\ge D_h .
```
从 $`n`$ 项中随机漏掉 $`k`$ 项，漏掉指定 $`h`$ 项中至少一个的概率至多为 $`h\beta`$，所以 $`\delta\le1-D_h/B\le h\beta`$。第 2 节仍留下恰好 $`n`$ 项。由 (10) 有 $`f_0'=O(h\beta)`$。重复第 4 节的单侧方差估计，得到
```math
 |U|=O(\sqrt h\,\beta\sqrt V),\qquad V=O(h\beta^2),\qquad E=O(h\beta^2).
 \tag{19}
```
将 $`u_i`$ 从大到小排列，记 $`H=\{1,\ldots,h\}`$，$`L=\{h+1,\ldots,n\}`$。特别地 $`\sum_{i\in H}|u_i|\le\sqrt{hV}=O(h\beta)=o(1)`$。

### 7.1　缩放后找出第 $`h`$ 个中心

若保留指定 $`s\le h-1`$ 个点作为每条边的共同部分，记其对数和为 $`P`$，则将其余坐标都乘以 $`e^{P/(r-s)}`$ 后，原来包含这 $`s`$ 个点的分数变为其余向量的 $`r-s`$ 阶分数。缩放后的总和严格小于 $`n-s`$。事实上，若指定点的原始总和为 $`X`$，算术几何平均不等式给出
```math
 e^{P/(r-s)}(T-X)\le
 (X/s)^{s/(r-s)}(T-X)\le(r-s)(T/r)^{r/(r-s)}<n-s.
```
中间一步在 $`X=sT/r`$ 取最大，最后一步用 $`T<T_{h-1}\le T_s`$。$`s=0`$ 时直接用 $`T<n`$。

对前 $`h-1`$ 个点作此操作，记
```math
 p_*=\frac{\sum_{i<h}u_i}{r-h+1},\quad
 w_i=u_i+p_*\quad(i\ge h),\quad
 \sigma^2=\sum_{i=h}^n w_i^2.
```
有 $`\sum_{i=h}^n w_i<0`$ 和 $`0<\sigma^2=O(h\beta^2)`$。后者由 (19) 及 $`p_*=O(h\beta/n)`$ 得出。缩放后的 $`n-h+1`$ 项中随机漏掉 $`k`$ 项，所留对数和为负的概率仍为 $`O(h\beta)`$，因为只是在原分布下以保留前 $`h-1`$ 项为条件，该条件概率至少为 $`1-h\beta`$。因此第 4 节的方差估计给出
```math
 \left|\sum_{i=h}^n w_i\right|=O(\sqrt h\,\beta\sigma).
```

此处需要 (12) 的定量版本，
```math
 w_h\gtrsim h^{-3/2}\sigma .
 \tag{20}
```
将 $`w_i`$ 中心化再除以二范数，得 $`b_i`$，所除范数为 $`(1+o(1))\sigma`$。记随机漏掉的 $`k`$ 项之和为 $`Y`$，这里抽样比例 $`k/(n-h+1)\sim\beta`$。沿用 (13)，$`\mathbb E Y_+\gtrsim\beta`$，$`\mathbb P(Y>0)=O(h\beta)`$，从而 $`\mathbb E Y_+^4\gtrsim\beta/h^3`$。若沿某列 $`\max b_i=o(h^{-3/2})`$，仍在 $`-\sqrt\beta`$ 截去负尾。截断后抽样和的期望是 $`O(\sqrt\beta)`$，中心化后的总体最大绝对值为 $`o(h^{-3/2})`$，平方和至多为 1。由 (8) 得
```math
 \mathbb E Y_+^4\le o(\beta/h^3)+O(\beta^2)=o(\beta/h^3),
```
矛盾。最后加回均值引起的误差至多为 $`O(\sqrt h\,\beta\sigma/(n-h+1))=o(h^{-3/2}\sigma)`$，故 (20) 成立。

### 7.2　漏掉某些中心点的普通边

均匀取 $`C\subset L`$，$`|C|=k`$，记
```math
 f=\mathbb P(u(C)>U).
```
这次 $`f`$ 是全部 $`D_h`$ 条含所有中心点的边中零分边的比例。

先不使用小项。固定实际漏掉的中心集合 $`M\subset H`$，其大小 $`a`$ 满足 $`1\le a\le k`$。对保留的 $`h-a`$ 个中心作第 7.1 节的缩放，设
```math
 p=\frac{\sum_{i\in H\setminus M}u_i}{r-h+a},\quad
 v_i=u_i+p\quad(i\in L\cup M),\quad
 U_*=\sum_{i\in L\cup M}v_i=U+kp<0 .
```
仍以 $`v(A)`$ 表示子集和。因为 $`|C|=k`$，$`v(C)>U_*`$ 恰好等价于 $`u(C)>U`$。漏掉的中心在这一归一化下的总对数有统一下界，
```math
 m:=v(M)=
 \frac{(r-h)\sum_{i\in M}u_i+a\sum_{i\in H}u_i}{r-h+a}
 \ \ge\frac{a(r-h+1)}{r-h+a}w_h
 \ \gtrsim h^{-3/2}\sigma .
 \tag{21}
```
这里仅用 $`\sum_{i\in M}u_i\ge a u_h`$，不要求各中心一样大。

另从 $`L`$ 中均匀漏掉 $`\ell=k-a`$ 项，记其集合为 $`A'`$，所留边的对数和为 $`Z=U_*-m-v(A')`$。我们证明
```math
 \mathbb E_{A'}[e^Z\mathbf1_{Z\ge0}]=O(h^3 f).
 \tag{22}
```
如第 5 节，将 $`A'`$ 和 $`C`$ 配成均匀不交对子。在 $`L`$ 的任意子集上，$`v_i`$ 中心化后的平方和不超过 $`\sigma^2`$，因为在 $`L`$ 上 $`v_i`$ 和 $`w_i`$ 只差一个常数。给定 $`Z\ge0`$ 的 $`A'`$，令 $`t=Z+m`$。则 $`v(C)`$ 的条件期望为 $`kZ/(n-h-\ell)\ge0`$，方差至多为 $`4\beta\sigma^2`$。由 (9) 和第 5.1 节同样的截断，至少有 $`\beta/80`$ 的条件概率满足
```math
 U_*<v(C)\le 2\beta t+20\sigma .
```
反向给定 $`C`$，取 $`X=-v(A')`$。在上述事件和 $`Z\ge0`$ 同时成立时，
```math
 \mathbb E[X\mid C]=\frac{\ell}{n-h-k}(m+v(C)-U_*)
 \le 3\beta(m+2\beta t+20\sigma-U_*)\le (t-U_*)/2 .
```
这是因为 $`t\ge m\gtrsim h^{-3/2}\sigma`$，$`U_*<0`$ 且 $`\beta h^{3/2}=o(1)`$。于是 $`W=X-\mathbb E[X\mid C]\ge t/2`$。式 (17) 的右侧换为 $`O(\beta\sigma^2)`$，而 $`W\ge m/2\gtrsim h^{-3/2}\sigma`$。用第 5.2 节的指数矩估计，上述事件内 $`e^Z`$ 的条件积分至多为 $`O(\beta h^3)\mathbf1_{\{u(C)>U\}}`$。与正向概率下界比较即得 (22)。

将各个 $`M`$ 的估计按对应边数加总。这些边总共至多 $`h\beta B`$ 条，所以漏掉至少一个中心且不含小项的得分至多为 $`O(h^4\beta) fB`$。

### 7.3　额外分、小项与平台端点

对含所有中心的额外分，以及涉及小项的分数，所留大项对数和 $`Z`$ 必须至少为 $`\log2`$。这时可直接使用第 5 节的估计，无须缩放。具体地，固定小项个数 $`j`$ 和漏掉的中心集合 $`M`$，从 $`L`$ 再漏掉 $`\ell=k+j-|M|`$ 项 $`A'`$。只考察可行的 $`\ell\ge0`$。与第 6 节相同，正分必有 $`j<k`$。记
```math
 Z=U-u(M)-u(A'),\qquad t=Z+u(M).
```
在 $`Z\ge\log2`$ 时有 $`t\ge(\log2)/2`$，因为 $`\sum_{i\in H}|u_i|=o(1)`$。配对同前，$`u(C)`$ 的条件均值为
```math
 \frac{k}{n-h-\ell}(t-u(H))\ge0 ,
```
且至多 $`4\beta t`$，条件方差至多 $`4\beta V`$。故事件 $`U<u(C)\le4\beta t+20\sqrt V`$ 的正向条件概率至少为 $`\beta/80`$。反向条件均值为
```math
 \mathbb E[-u(A')\mid C]=\frac{\ell}{n-h-k}(u(H)+u(C)-U)\le t/2
```
在上述事件和 $`Z\ge\log2`$ 同时成立时适用。此时中心化的 $`W=-u(A')-\mathbb E[-u(A')\mid C]`$ 满足 $`W\ge t/2`$，故 $`e^Z\le\exp(\sum_{i\in H}|u_i|)e^{2W}\le2e^{2W}`$，这里不需要 $`u(M)\ge0`$。由 (16)、(17) 的同一估计，得到 $`\mathbb E_{A'}[e^Z\mathbf1_{Z\ge\log2}]=O(Vf)`$。对所有这类边按第 6 节求和，得额外分和小项得分合计至多 $`O(Vf)B e^{E/\beta}=O(h\beta^2)fB`$。

综上，
```math
 D_h\le S\le (1-f)D_h+O(h^4\beta)fB .
```
由 $`D_h/B\to1`$，得 $`f=0`$，并得到完整的 $`h`$ 中心结构。

若 $`h`$ 个中心的几何平均为 $`x`$，全部伙伴组的算术几何平均不等式给出
```math
 T\ge hx+(n-h)x^{-h/(r-h)}\ge T_h .
```
最后一步在 $`x=a_h^{r-h}`$ 唯一取等，第一步取等要求所有中心相等、所有伙伴相等且无其他正项。这个构型确实恰得 $`D_h`$ 分。上一层对应的构型在 $`T_{h-1}`$ 取得 $`D_{h-1}>D_h`$ 分，故 (18) 全部成立。

在 $`h^4\beta\to0`$ 下，可将这一串平台写成统一的间距公式，
```math
 T_{j-1}-T_j\sim\tfrac12\beta^2,\qquad
 D_{j-1}-D_j=\binom{n-j}{r-j+1}\sim \beta B
 \qquad (1\le j\le h).
```
事实上 $`T_j`$ 视为实变量 $`j`$ 的函数时，负导数为
$`\frac{T_j}r(\log(1+y)-y/(1+y))`$，其中 $`y=k/(r-j)\sim\beta`$ 一致成立。第二式由 $`D_{j-1}/B\to1`$ 和 $`D_{j-1}-D_j=kD_{j-1}/(n-j+1)`$ 得到。这里的四次幂来自 (20) 和 (22) 的估计，尚未确定适用层数的最佳范围。
