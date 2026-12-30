# 扣减 $`\lambda/t`$ 后的逐行公式与全部十四个原子参数

固定 $`\lambda>0`$。允许任意有限个非负实数，令
```math
 G_\lambda(t)=\max_{\sum_i x_i=t}\sum_{i<j}
   \max(0,\lfloor x_ix_j-\lambda/t\rfloor),\qquad
 D_\lambda(t)=t^2/2-G_\lambda(t).
```
得分是 $`[0,t^2/2]`$ 中的整数，最大值存在。以下所有 $`O(1)`$ 的常数只依赖 $`\lambda`$。

**逐行结论。** 存在显式的连续分段仿射周期函数 $`P_s`$，其中 $`s`$ 只取有限多个无平方因子的正整数，使得对所有实数 $`t\to\infty`$，
```math
 \boxed{\quad D_\lambda(t)=t\,\Phi_\lambda(t)+O_\lambda(1),\qquad
 \Phi_\lambda(t)=\min_{\sqrt s\le 3+\lambda}P_s(\sqrt s\,t).\quad} \tag{1}
```
每个 $`P_s`$ 以 1 为周期。只需混合两种相邻大小 $`k\sqrt s,(k+1)\sqrt s`$，再加有界个调整项，就能在有界分数误差内达到最优。反过来，任一最优向量中，除总量 $`O_\lambda(1)`$ 的项外，其余各项可分别配给这两种大小，且所有配给误差的绝对值之和为 $`O_\lambda(1)`$。

**分布结论。** 当 $`t`$ 在 $`[T,2T]`$ 均匀抽取，$`T\to\infty`$，$`D_\lambda(t)/t`$ 收敛于一组独立随机变量 $`P_s(U_s)`$ 的最小值，$`U_s`$ 在 $`[0,1]`$ 均匀分布。分布函数分段多项式。只有第 8 节表内的十四个 $`\lambda>0`$ 会出现原子，每个参数恰有一个原子，其余参数的分布绝对连续。第一次出现原子恰在 $`\lambda=4/3`$。这时唯一的原子为
```math
 \Pr\{Z=7/6\}=\frac{(1-\ell_2)(1-\ell_3)}2
   =0.301054238249\ldots,\qquad
 \ell_s=\frac{s(7/6-\sqrt s/2-2/(3s))}{\sqrt s-1/s}.
 \tag{2}
```
这里 $`Z`$ 表示极限随机变量。极限分布的原子不要求有限 $`T`$ 时归一损失恰好等于这个数。

## 1. 怎么算一行

固定 $`s`$，把同一平方类中的大小写作 $`y_k=k\sqrt s`$，记
```math
 a_k=\frac{\lambda}{2y_k^2},\qquad
 A=\sum_{k\ge1}p_k a_k,\qquad
 r_k(\theta,A)=\frac{\{k(\theta-\sqrt s A)\}}{y_k}.
```
这里 $`\{u\}=u-\lfloor u\rfloor`$，$`p`$ 是有限支撑的概率向量，代表按总量计的比例。定义
```math
 J_s(\theta,p)=\sum_kp_k\left(\frac{y_k}{2}+A+r_k(\theta,A)\right),
 \qquad P_s(\theta)=\inf_p J_s(\theta,p). \tag{3}
```
在实际相位 $`\theta=\sqrt s\,t`$，有
```math
 A+r_k(\theta,A)=t-\frac{\lfloor y_k(t-A)\rfloor}{y_k}.
```
$`A`$ 是主体各类跨过自身配对门槛所需的总增量。只要每类都取 $`\sqrt{y_k^2+\lambda/t}`$，混合边也能越过门槛，因为
```math
 (y_i^2+\lambda/t)(y_j^2+\lambda/t)
 -(y_i y_j+\lambda/t)^2=(\lambda/t)(y_i-y_j)^2\ge0.
```
余项对每一类的贡献可以同时计算，这就产生了 $`r_k`$。

**有限算法。** 令 $`p_k=1-q,\ p_{k+1}=q`$，$`0\le q\le1`$。在求整个 $`\Phi_\lambda`$ 时只需取 $`k\sqrt s\le 3+\lambda`$，并在满足下式的有限个 $`q`$ 上比较 (3)。
```math
 q=0,\ 1,\quad\text{以及}\quad
 j\bigl(\theta-\sqrt s[(1-q)a_k+q a_{k+1}]\bigr)\in\mathbb Z
 \quad(j=k,k+1). \tag{4}
```
分数部分在整数处取零，公式无需对恰好落在门槛上的相位另作约定。

## 2. 为什么只需相邻两类

固定 $`A`$ 后置 $`\alpha=\{\theta-\sqrt s A\}`$。除去不依赖 $`p`$ 的项并乘 $`\sqrt s`$，需要最小化 $`\sum p_k H_k`$，其中
```math
 v_k=k^{-2},\qquad H_k=\frac{sk}{2}+\frac{\{k\alpha\}}k.
```
约束为 $`\sum p_k v_k=2s A/\lambda`$。关键是折线 $`(v_k,H_k)`$ 对每个 $`\alpha`$ 都严格凸。令
```math
 B_k=\frac{H_{k+1}-H_k}{v_k-v_{k+1}},\qquad n=\lfloor k\alpha\rfloor,\qquad
 e_+=\lfloor(k+1)\alpha\rfloor-n,\quad e_-=n-\lfloor(k-1)\alpha\rfloor.
```
两个 $`e_\pm`$ 都是 0 或 1。由
```math
 B_k=\frac{s k^2(k+1)^2}{2(2k+1)}
       +\frac{k(k+1)(n-k e_+)}{2k+1}
```
及将相邻差展开的公式，$`k\ge2`$ 时有
```math
 \begin{aligned}
 B_k-B_{k-1}
 &=\frac{k^2[(3k^2-1)s+2n]}{4k^2-1}
   -\frac{k^2(k+1)e_+}{2k+1}+\frac{k^2(k-1)e_-}{2k-1}\\
 &\ge\frac{k^2[(3k^2-1)s+2n-(k+1)(2k-1)]}{4k^2-1}>0.
 \end{aligned}
```
因此固定均值 $`\sum p_k v_k`$ 时，只取夹住该均值的相邻两点即可。若均值恰为端点，取单点。由于每个 $`J_s\ge\sum p_k y_k/2`$，固定 $`s`$ 时以纯 $`k=1`$ 的上界
```math
 C_s=\frac{\sqrt s}2+\frac{\lambda}{2s}+\frac1{\sqrt s}
```
比较，只需 $`k\sqrt s\le2C_s`$。全局比较时用 $`C_1=(3+\lambda)/2`$ 即可，得到 (1)、(4) 的取值范围。

每个二点混合的 $`J_s`$ 关于 $`q`$ 在 (4) 的分界间为仿射函数，因为两个分数部分中的 $`-A`$ 都被 $`+A`$ 抵消。越过分界时向下跳，取右侧值，故最小值在 (4) 的候选中达到。固定 $`\theta`$ 的一个周期，(4) 中出现的整数只有有限多个。各候选的适用区间和取值由有限段仿射函数给出，故 $`P_s`$ 分段仿射。

**边界处连续。** 分数部分是下半连续的，二点混合的参数集紧，故 $`P_s`$ 下半连续。反向取相位 $`\theta`$ 处一个最优 $`p`$，在更大的同类大小 $`y_m`$ 上掺入比例 $`\epsilon`$，使新的 $`A'=A-\epsilon(A-a_m)`$ 略小。对 $`\theta'\to\theta`$，可选 $`\epsilon\to0`$ 使
```math
 \theta'-\sqrt s A'\ \ge\ \theta-\sqrt s A.
```
由分数部分的右连续性得到上半连续性。此处允许第三类，因为 (3) 与相邻二点的最小值已证明相等。连续且有限分段仿射推出 $`P_s`$ 为 Lipschitz 函数，故有限最小值 $`\Phi_\lambda`$ 也为 Lipschitz 函数。以下记其常数为 $`L`$。

## 3. 构造给出 $`D_\lambda(t)\le t\Phi_\lambda(t)+O(1)`$

取最优相邻两类和比例 $`p`$，在第三类 $`w=2y_{k+1}`$ 上掺入比例 $`M/t`$ 得到 $`p'`$，把新的平均增量记作 $`A'`$。这里 $`M`$ 为只依赖于 $`\lambda`$ 的常数。因候选类有限且 $`A\ge a_{k+1}>\lambda/(2w^2)`$，可以令 $`A-A'\ge\lambda/t`$。以下 $`y`$ 遍历这三种大小。

取 $`n_y=\lfloor(t-A')p'_y/y\rfloor`$ 个 $`z_y=\sqrt{y^2+\lambda/t}`$。设 $`Y=\sum n_y y`$，则
```math
 \sum n_y(z_y-y)\le\sum n_y\frac{\lambda}{2ty}
 \le\frac{t-A'}t A'\le A'.
```
所以可以取一个余项 $`b=t-\sum n_y z_y\ge0`$，且 $`t-Y=O(1)`$。主体之间每对至少得 $`y y'`$ 分。主体与余项之间，
```math
 z_y b-\lambda/t\ \ge\ y(t-Y-A')-\lambda/t\ \ge\ y(t-Y-A).
```
由于 $`yY`$ 为整数，每一条这样的边至少得 $`\lfloor y(t-A)\rfloor-yY`$ 分。无论相位离整数多近都成立。相加得到
```math
 D_\lambda(t)\le\frac{(t-Y)^2}{2}
   +\sum_y n_y y\left(\frac y2+t-\frac{\lfloor y(t-A)\rfloor}{y}\right)
   \le t\Phi_\lambda(t)+O(1).
```
最后用了 $`n_y y=t p_y+O(1)`$，第三类只需有界个坐标。

## 4. 从任意最优向量取出主体

设 $`f_t(u)=\max(0,\lfloor u-\lambda/t\rfloor)`$。给定最优向量，其损失为
```math
 D=\frac12\sum_i x_i^2+\sum_{i<j}(x_i x_j-f_t(x_i x_j))\le C t, \tag{5}
```
其中 $`C=C_1+1`$ 足以覆盖所有充分大的 $`t`$。各项非负。对任一下标集 $`E`$，记 $`D_E`$ 为只保留 $`E`$ 内坐标的平方项及内部配对损失，计分规则仍用原来的 $`t`$。

任给常数 $`K>0`$，下述分解对充分大的 $`t`$ 成立。可将向量分为主体 $`G`$ 和余项 $`E`$。主体各点有标签 $`y_i=k_i\sqrt s`$，其中 $`s`$ 相同，各 $`y_i`$ 有界，且
```math
 x_i\ge\sqrt{y_i^2+\lambda/t},\qquad
 f_t(x_i x_j)=y_i y_j\quad(i\ne j\text{ 均在 }G).
```
令
```math
 Y=\sum_{G} y_i,\quad U=\sum_G(x_i-y_i),\quad B=\sum_E x_i.
```
则
```math
 Y\ge t/2,\qquad U\le 2C,\qquad D_E\ge KB-O_{\lambda,K}(1). \tag{6}
```
关键是前两项的常数与 $`K`$ 无关。

**分解证明。** 取固定 $`R>\max(8C,2K,2)`$。把 $`x_i\ge R`$ 的项归入余项。它们的总量至多 $`2Ct/R<t/4`$，平方项贡献至少是其总量的 $`K`$ 倍。把 $`x_i<1/2`$ 的项也归入余项。它们内部不计分，若总量为 $`b`$，则内部损失为 $`b^2/2\ge Kb-K^2/2`$，且 $`b=O(\sqrt t)`$。

在 $`[1/2,R]`$ 中，以各个正整数的平方根 $`y`$ 为中心取足够小的互不相交的固定邻域，使它们满足以下三个条件。

1. 若 $`yy'`$ 为整数，两邻域中任意一对数之积小于 $`yy'+1`$。同一邻域内两数之积还大于 $`y^2-1/2`$。
2. 若 $`yy'`$ 不是整数，两邻域中任意一对数之积到整数有固定正距离。
3. 邻域内 $`|x-y|<1/10`$。

不在这些邻域的紧集可分成有限组，每组中任意两数之积到整数有固定正距离。确实，各点 $`x`$ 都有 $`x^2\notin\mathbb Z`$，先作局部覆盖再取有限子覆盖。将这些组全部归入余项。各邻域中低于 $`\sqrt{y^2+\lambda/t}`$ 的项也分别成组归入余项，同组两点得分至多 $`y^2-1`$，每对损失至少 $`1/2`$。因此以上每组有 $`m`$ 点时至少贡献 $`c\binom m2`$ 的内部损失，$`c>0`$ 只依赖已固定的邻域。由 (5)，$`m=O_{\lambda,K}(\sqrt t)`$，且该损失至少为 $`KRm-O_{\lambda,K}(1)`$。

剩下的点总量至少 $`3t/4-O_{\lambda,K}(\sqrt t)`$。邻域有限，故有一个标签 $`y_0`$ 至少出现 $`c' t`$ 次，$`c'>0`$。任何满足 $`y y_0\notin\mathbb Z`$ 的其他标签，每点都与这些点产生至少 $`c''t`$ 损失，故这类点总数为 $`O_{\lambda,K}(1)`$，也归入余项。其余标签的平方均为正整数，且与 $`y_0`$ 的乘积均为整数，所以均属于同一平方类。这些点构成 $`G`$。第 1 节的平方根乘积不等式和邻域性质 1 共同保证主体边恰得 $`y_i y_j`$ 分。由邻域性质 3 得 $`Y\ge t/2`$。主体损失为
```math
 D_G=YU+U^2/2+\tfrac12\sum_G y_i^2,
```
所以 $`U\le2C`$。将各余项组的内部损失相加即得 (6)。

## 5. 所有余项的单侧取整界

令 $`p_k=\sum_{i\in G:y_i=y_k}y_i/Y`$，以 (3) 定义 $`A`$。记
```math
 b_i=\sqrt{y_i^2+\lambda/t}-y_i,\qquad
 e_i=x_i-y_i-b_i,\qquad H=\sum_G e_i,\qquad c=\lambda/2.
```
$`e_i\ge0`$，$`0\le H\le U`$，$`b_i\le c/t`$。主体点 $`i`$ 与所有余项的总分不超过 $`\lfloor x_i B\rfloor`$。为了同时向下取整，置
```math
 A'=\sum_G b_i-cB/t,\qquad V=B+H+cB/t=t-Y-A'.
```
除了至多 $`B`$ 个下标外，均有 $`e_i B\le H`$。若 $`H=0`$，没有例外。对非例外下标，$`x_i B\le y_i V`$。对例外下标，$`\lfloor x_iB\rfloor-\lfloor y_i V\rfloor\le1+e_i B`$。故
```math
 \sum_G\lfloor x_iB\rfloor\le\sum_G\lfloor y_i V\rfloor+B+BH. \tag{7}
```
这一步允许很少数主体点有远超过 $`1/t`$ 的位移。

将主体、交叉边、余项三部分的损失相加，用 $`BU\ge BH`$ 和 $`y_iY\in\mathbb Z`$，得到
```math
 \begin{aligned}
 D&\ge YU+U^2/2+\tfrac12\sum_G y_i^2+(Y+U)B-\sum_G\lfloor x_iB\rfloor+D_E\\
 &\ge \tfrac12\sum_G y_i^2+Y(U+B)-\sum_G\lfloor y_i V\rfloor+D_E-B\\
 &=\sum_G y_i\left(\frac{y_i}{2}+t-\frac{\lfloor y_i(t-A')\rfloor}{y_i}\right)+D_E-B.
 \end{aligned} \tag{8}
```
令 $`\Delta=A-A'`$。由 $`y_i\ge1`$ 和 $`|G|\le t`$，
```math
 \sum_G b_i=\sum_G\left(\frac{c}{t y_i}+O_\lambda(t^{-2})\right)
      =\frac Yt A+O_\lambda(t^{-1}).
```
又 $`b_i\le c/(t y_i)`$，所以 $`0\le\Delta\le C'_\lambda(1+B)/t`$，其中 $`C'_\lambda`$ 不依赖分解参数 $`K`$。式 (8) 的和恰等于
```math
 Y\bigl[J_s(\sqrt s(t+\Delta),p)-\Delta\bigr].
```
这使所有临界取整边界一起移动，避免了逐个估计有跳跃的分数部分。由 $`\Phi_\lambda\le C_1`$ 及其 Lipschitz 性，
```math
 D\ge t\Phi_\lambda(t)
   +Y\bigl[J_s(\sqrt s(t+\Delta),p)-\Phi_\lambda(t+\Delta)\bigr]
   +D_E-K_0(1+B), \tag{9}
```
其中 $`K_0`$ 只依赖 $`\lambda,C,L`$，与 $`K`$ 无关。若分解得到 $`\sqrt s\le3+\lambda`$，中括号由最小值定义非负。即使 $`\sqrt s>3+\lambda`$，仍有 $`J_s\ge\sqrt s/2>C_1\ge\Phi_\lambda`$。现在在第 4 节取 $`K=K_0+1`$，由 (6)、(9) 和第 3 节合在一起给出 (1)，并且
```math
 B=O_\lambda(1),\qquad
 J_s(\sqrt s(t+\Delta),p)-\Phi_\lambda(t+\Delta)=O_\lambda(1/t).
```

**最优向量的结构。** 在第 2 节的凸折线上，取夹住 $`\sum p_k v_k`$ 的相邻两点的直线。其他各点到这条直线的竖直差有固定正下界。理由是分解后标签有界，且第 2 节的斜率差下界与相位无关。于是除这两类外，其他各类的 $`p`$ 之和至多 $`O_\lambda(1/t)`$，对应的标签总量为 $`O_\lambda(1)`$。结合 $`B=O_\lambda(1)`$ 和 $`U\le2C`$，即得开头的结构结论。

**精确最大值也有有界种取值的解。** 在所有最优解中取正坐标最少的一个。因为 $`f_t`$ 单调且超可加，若两个正坐标之间是零分边，合并它们不会降分。这与正坐标数最少矛盾。因此至多一个正坐标小于 1。把上述相邻两类外的所有点列为例外，它们总量为 $`O_\lambda(1)`$，所以正例外点也只有 $`O_\lambda(1)`$ 个。所有坐标及每条边的分数都有只依赖 $`\lambda`$ 的上界。

在每种主体标签内，按一个点与各正例外点的得分向量分组，只有 $`O_\lambda(1)`$ 组。把每组中的坐标全改为组内最小值，例外点所连边的分数保持不变。主体之间仍满足第 1 节的门槛条件，也不会降分。剩下的总量补到任一坐标即可，至多再多出一个取值。这样，对充分大的每个 $`t`$，都有仅含 $`O_\lambda(1)`$ 种不同正坐标值的精确最优解。这里没有计算实用的种数上界。

## 6. 独立相位、全部子列极限与原子判据

令 $`\mathcal S=\{s\ge1:s\text{ 无平方因子},\ \sqrt s\le3+\lambda\}`$。相异无平方因子正整数的平方根在 $`\mathbb Q`$ 上线性无关，包括 $`\sqrt1=1`$。可逐个加入涉及的素数平方根证明。假设已加入的素数平方根乘积构成基，且各根可独立变号。若新素数的平方根已经在域内，则每次变号都把它送到自身或其相反数。基中不同乘积有不同的变号规律，故该根只能是某一乘积的有理倍数，比较新素数的指数即矛盾。因此每次扩张次数为二，基和独立变号性质随之归纳成立。

对每个非零整数向量 $`h=(h_s)`$，$`\omega=\sum h_s\sqrt s\ne0`$，从而
```math
 \frac1T\int_T^{2T}e^{2\pi i\omega t}\,dt=O(1/(T|\omega|))\longrightarrow0.
```
由三角多项式对连续周期函数的一致逼近，所有相位联合趋于独立均匀分布。结合 (1)，若 $`U_s`$ 独立且均匀，则
```math
 \boxed{\quad Z=\min_{s\in\mathcal S}P_s(U_s),\qquad
 \Pr(Z>u)=\prod_{s\in\mathcal S}|\{\theta\in[0,1]:P_s(\theta)>u\}|.\quad} \tag{10}
```
竖线表示长度。每一因子分段仿射，故分布函数分段多项式。连续相位空间的像为区间，而上述联合均匀分布给每个非空开集正概率，故支持集和所有子列极限均恰为
```math
 \left[
 \min_{d\ge1,\ d\in\mathbb Z}\left(\frac{\sqrt d}2+\frac{\lambda}{2d}\right),
 \quad\min_{s\in\mathcal S}\max_{\theta\in[0,1]}P_s(\theta)
 \right]. \tag{11}
```
左端由 (3) 丢掉非负余数得到下界，再取纯类并令该类余数为零。右端由各相位能独立选到最大值得到。

**何时可能有原子。** 纯类分段的斜率为 $`1/\sqrt s`$。在 (4) 的混合候选上，$`\alpha=\{\theta-\sqrt s A\}`$ 固定，是 $`m/k`$ 或 $`m/(k+1)`$。由于 $`A=(\theta-\text{常数})/\sqrt s`$，在该段
```math
 \frac{d J_s}{d\theta}
   =\frac1{\sqrt s}\left(1-\frac{2\sqrt s\,B_k(\alpha)}{\lambda}\right).
```
因此若有原子，必有
```math
 \lambda=2\sqrt s\,B_k(\alpha)>0,\quad
 \alpha\in[0,1),\quad k\alpha\in\mathbb Z
     \ \text{或}\ (k+1)\alpha\in\mathbb Z. \tag{12}
```
任意有界 $`\lambda`$ 范围内只用有限多个 $`s,k,\alpha`$，故例外集局部有限。是否真的出现原子以及各原子质量均可用 (4)、(10) 有限判定。没有原子时分布绝对连续。

若 $`k=1`$，(12) 的两个值为 $`4s^{3/2}/3`$ 和 $`4\sqrt s(s-1)/3`$，最小正值为 $`4/3`$，仅 $`s=1,\alpha=0`$ 达到。若 $`k\ge2`$，由
```math
 H_{k+1}-H_k=\frac s2+\frac{\lfloor k\alpha\rfloor-k e_+}{k(k+1)}
 \ge\frac12-\frac1{k+1}\ge\frac16
```
以及 $`v_k-v_{k+1}\le5/36`$，可得 $`B_k\ge6/5`$。所以 $`0<\lambda<4/3`$ 时没有原子。

## 7. 第一个原子为何有三成

令 $`\lambda=4/3`$，$`h=7/6`$。在 $`s=1`$ 的平方类中，$`y/2+\lambda/(2y^2)`$ 的最小值为 $`h`$，且只有 $`y=1,2`$ 取得。相应的 $`a_1=2/3,\ a_2=1/6`$。两类混合时可将 $`A`$ 连续选在 $`[1/6,2/3]`$，使 $`\theta=A`$ 时所有余数同时消失。纯 $`y=2`$ 的零余数相位也只在两个端点。因此
```math
 P_1(\theta)=h\quad\Longleftrightarrow\quad
    \theta\in[1/6,2/3]\pmod1.
```
由 (12)，其他类都没有原子，且这已是 $`P_1`$ 唯一可能的原子值。

对 $`s\ge5`$，$`y\ge\sqrt5`$，$`y/2+2/(3y^2)>h`$，故只须再比较 $`s=2,3`$。设 $`y=\sqrt s`$、$`a=2/(3s)`$、$`L_y=y/2+a`$、$`d=a-a_2=1/(2s)`$。由于 $`k\ge2`$ 的纯类成本至少为 $`y>h`$，相邻混合只需看 $`k=1`$ 和 $`k=2`$，记后者质量比例为 $`q`$。现在 $`A=a-dq`$。按 (4) 分三种候选。

- 纯 $`y`$ 的成本低于 $`h`$ 的相位区间从 $`\theta=ya`$ 往右延伸 $`y(h-L_y)`$。
- $`\alpha=0`$ 的混合成本为 $`L_y+q(y/2-d)`$，相位为 $`ya-ydq`$。低于 $`h`$ 的区间从 $`ya`$ 往左延伸 $`yd(h-L_y)/(y/2-d)`$。
- $`\alpha=1/2`$ 的混合成本为 $`L_y+1/(2y)+q(y/2-1/(2y)-d)`$。系数为正，常数项已超过 $`h`$。

前两段合起来的长度为
```math
 y(h-L_y)\left(1+\frac d{y/2-d}\right)
   =\frac{s(h-L_y)}{\sqrt s-1/s}=\ell_s.
```
代入两种 $`s`$ 都有 $`0<h-L_y<y/2-d`$，两段在圆周上不重叠。于是 $`\Pr(P_s(U_s)<h)=\ell_s`$。用三个相位的独立性即得 (2)。

第一个原子出现的位置与最佳子列的第一次换类不同。最佳子列比较的是所有正整数标签，第一次是 $`1`$ 和 $`\sqrt2`$ 打平。形成有正长度的平段，则需要两个能同时出现的大小，第一次是 $`1`$ 和 $`2`$ 打平。

**算术复核。** 对 $`\lambda=4/3`$，在 $`s=1,2,3`$ 的每一类用 $`200000`$ 个均分小区间的中点计算 (4)，扫描 $`1\le k\le4`$。$`s=1`$ 等于 $`7/6`$ 的比例为 $`0.5`$，$`s=2,3`$ 低于 $`7/6`$ 的比例分别为 $`0.276140,0.168195`$，合成原子质量 $`0.30105518`$。另在 $`11`$ 个参数、$`8`$ 个平方类、每类 $`120`$ 个相位上，将 $`1\le k<j\le10`$ 的任意二点混合与相邻二点的最佳值比较，最大浮点差小于 $`3\cdot10^{-15}`$。这些扫描只复核候选公式和概率计算，逐行误差界由第 3–5 节证明。

## 8. 原子参数的完整分类

用 $`f(y)=y/2+\lambda/(2y^2)`$ 记纯类的最低代价。式 (12) 中令 $`n=k(k+1)`$。在 $`k\alpha`$ 或 $`(k+1)\alpha`$ 为整数的每个分界，正好有
```math
 \frac{\{k\alpha\}}k=\frac{\max(-j,0)}n,\qquad
 \frac{\{(k+1)\alpha\}}{k+1}=\frac{\max(j,0)}n,
 \qquad -k\le j\le k-1,\quad j\in\mathbb Z.
```
对应的 $`\alpha`$ 在 $`j\ge0`$ 时是 $`j/k`$，在 $`j<0`$ 时是 $`1+j/(k+1)`$。因此平段的必要条件为
```math
 \boxed{\quad \lambda=\sqrt s\,L,\quad
 L=\frac{n(sn+2j)}{2k+1}>0,\qquad
 h=\sqrt s\,H,\quad H=\max_{i=k,k+1}
       \left(\frac i2+\frac{L}{2s i^2}\right).\quad} \tag{13}
```
这里 $`h`$ 是可能的原子位置。事实上固定 $`\alpha`$ 时，混合的代价是两种纯类最低代价加上各自余数后的加权平均。要出现平段，两端必须相等。两种余数至少有一种为零，所以 $`h`$ 恰为 $`f(k\sqrt s),f((k+1)\sqrt s)`$ 中的较大值。

下表列出全部实际产生原子的参数。$`w`$ 是仅看第 $`s`$ 类时的原子质量，最后一列是取所有平方类最小值后的质量。第 9 节给出统一截断，第 10 节给出每一行的精确概率公式，第 11 节提供有限部分的有理数验证。只有有限部分用到了计算机辅助证明。

| $`(s,k,j)`$ | $`\lambda`$ | 原子位置 $`h`$ | $`w`$ | 原子质量约值 |
|---|---:|---:|---:|---:|
| $`(1,1,0)`$ | $`4/3`$ | $`7/6`$ | $`1/2`$ | $`0.301054238249`$ |
| $`(2,1,0)`$ | $`8\sqrt2/3`$ | $`7\sqrt2/6`$ | $`1`$ | $`0.0279263718104`$ |
| $`(1,2,0)`$ | $`36/5`$ | $`19/10`$ | $`1/2`$ | $`0.153916580139`$ |
| $`(1,3,-1)`$ | $`120/7`$ | $`71/28`$ | $`151/1548`$ | $`0.000732549732933`$ |
| $`(1,3,0)`$ | $`144/7`$ | $`37/14`$ | $`1/2`$ | $`0.0802834088219`$ |
| $`(1,4,0)`$ | $`400/9`$ | $`61/18`$ | $`1/2`$ | $`0.0251912219175`$ |
| $`(1,4,1)`$ | $`440/9`$ | $`127/36`$ | $`1/2440`$ | $`1.3378974878\cdot10^{-8}`$ |
| $`(1,5,-1)`$ | $`840/11`$ | $`134/33`$ | $`13/480`$ | $`1.33137861924\cdot10^{-6}`$ |
| $`(1,5,0)`$ | $`900/11`$ | $`91/22`$ | $`1/2`$ | $`0.00700703149163`$ |
| $`(1,6,0)`$ | $`1764/13`$ | $`127/26`$ | $`1/2`$ | $`0.00691156092356`$ |
| $`(1,6,1)`$ | $`1848/13`$ | $`194/39`$ | $`221/70770`$ | $`3.31724569559\cdot10^{-9}`$ |
| $`(1,7,-1)`$ | $`1008/5`$ | $`223/40`$ | $`143/19880`$ | $`5.71466434946\cdot10^{-9}`$ |
| $`(1,7,0)`$ | $`3136/15`$ | $`169/30`$ | $`1/2`$ | $`0.00192585770343`$ |
| $`(1,9,0)`$ | $`8100/19`$ | $`271/38`$ | $`1/2`$ | $`0.000235317090957`$ |

第一个原子由大小 1 和 2 的最低代价打平产生。较后的一些原子源自另外一种打平，例如 $`\lambda=440/9`$ 时，大小 4 和 5 的最低代价相差 $`1/20`$，恰好能用余数补上这个差。即使一个平方类自身存在平段，其他平方类也可能在每个相位都压过它。表中少了 $`(1,8,0)`$ 却保留了 $`(1,9,0)`$，原因就在这里。

## 9. 为什么所有足够大的参数都不再有原子

记 $`x=(2\lambda)^{1/3}`$。直接分解得
```math
 f(y)-f(x)=\frac{(y-x)^2(2y+x)}{4y^2},\qquad f(x)=3x/4.
```
在相同距离处，右侧的损失更小。式 (13) 中至少有一个 $`y`$ 离 $`x`$ 不少于 $`c=\sqrt s/2`$，所以
```math
 h-f(x)\ge f(x+c)-f(x)=\frac{c^2(3x+2c)}{4(x+c)^2}. \tag{14}
```
只需找出能在所有相位都严格低于 $`h`$ 的其他构造。

**先排除 $`x\ge64`$。** 取 $`m`$ 为 $`x^2/36`$ 的最近整数，$`y=6\sqrt m`$，$`z_\pm=(6\pm1)\sqrt m`$。即使 $`m`$ 含平方因子，这三个数仍属于同一平方类，允许在 (3) 使用。因为 $`|y^2-x^2|\le18`$，有
```math
 |y-x|\le10/x,\qquad 399/400\le y/x\le401/400,\qquad
 f(y)-f(x)\le 76/x^3 .
```
记 $`a_y=x^3/(4y^2)`$，其他下标同理，$`\Delta_\pm=|a_{z_\pm}-a_y|`$。设当前纯类的相位余数为 $`r=\{y(t-a_y)\}`$。可用以下任一种比例混入相应大小，使 $`y`$ 类余数恰为零，
```math
 p_+=\frac{1-r}{y\Delta_+},\qquad p_-=\frac{r}{y\Delta_-}.
```
这里 $`t`$ 只用来表示该平方类的任意相位。由于 $`\Delta_+=13x^3/(196y^2)`$，$`\Delta_-=11x^3/(100y^2)`$，两个比例均在 $`[0,1]`$ 内。新类的余数至多为 $`1/z_\pm`$。令 $`b=y/x`$，计算得
```math
 \begin{aligned}
 \frac{f(z_+)-f(y)+1/z_+}{\Delta_+}
   &=\frac{49}{39}b^3-1+\frac{168b}{13x^2}<0.28,\\
 \frac{f(z_-)-f(y)+1/z_-}{\Delta_-}
   &=1-\frac{25}{33}b^3+\frac{120b}{11x^2}<0.28.
 \end{aligned}
```
取两种方案较低者，所需代价至多为
```math
 f(y)+\frac{0.28}y\min(r,1-r)
 \le f(x)+\frac{76}{x^3}+\frac{0.14}y
 <f(x)+\frac{0.17}x .
```
而 (14) 取 $`c\ge1/2`$ 给出 $`h-f(x)>0.18/x`$。这排除了所有 $`x\ge64`$ 的原子。

**再限制 $`s,k`$。** 若 $`s\ge16`$，由 (13) 和 $`j\ge-k`$ 得 $`x>4`$。事实上
```math
 x^3\ge \frac{2\sqrt s\, k^2(k+1)[s(k+1)-2]}{2k+1}\ge\frac83\sqrt s(s-1).
```
取距 $`x`$ 最近的正整数 $`y`$，纯类代价至多为
```math
 f(x)+\frac{3x-1}{16(x-1/2)^2}+\frac1{x-1/2}< f(x)+\frac{1.5}x .
```
而 (14) 取 $`c\ge2`$ 给出 $`h-f(x)\ge(3x+4)/(x+2)^2>1.5/x`$。所以 $`s\le15`$。当 $`k\ge2`$ 时上式对 $`x^3`$ 的下界也给出
```math
 x^3\ge\frac{2k^2(k^2-1)}{2k+1}>(k-1)^3.
```
结合 $`x<64`$ 得 $`k\le64`$。

**最后排除 $`s\ge2,\ j\ne0`$。** 将所有代价及 $`a_i`$ 乘以 $`\sqrt s`$，写成 $`F_i=si/2+A_i`$，$`A_i=L/(2i^2)`$。有 $`A_k-A_{k+1}=s/2+j/n`$。让混合后的两类余数同时取零，则相位扫过区间 $`[A_{k+1},A_k]`$，内部的代价严格低于 $`\sqrt s h`$。若 $`j>0`$，区间长已超过 1。若 $`j<0`$，纯 $`k`$ 的代价还在右端之后长 $`-j/n`$ 的一段低于该水平，因为 $`F_{k+1}-F_k=-j/n<1/k`$。总长度为 $`s/2\ge1`$，故平段不可能有正测度。

## 10. 每个原子质量的局部公式

给定候选 $`(s,k,j,L,H)`$，对任意无平方因子的正整数 $`d`$，记
```math
 \rho=\frac{\lambda}{2\sqrt d}=\frac{\sqrt{sd}\,L}{2d},\quad
 b=h\sqrt d=\sqrt{sd}\,H,\quad
 A_i=\rho/i^2,\quad F_i=di/2+A_i.
```
令 $`W_d(\rho,b;\triangleleft)`$ 为 $`\sqrt d\,P_d(\theta)\triangleleft b`$ 的相位长度，$`\triangleleft`$ 可以取 $`<`$ 或 $`\le`$。这里 $`P_d`$ 的参数由 $`\lambda=2\sqrt d\,\rho`$ 确定。式 (4) 直接给出如下闭式。把下列区间投到模 1 的圆周，合并后取总长度即可，区间端点是否取到不影响长度。

1. 纯类 $`i`$ 在 $`F_i<b`$ 时，从每个 $`A_i+m/i`$ 起向右延伸 $`b-F_i`$，其中 $`0\le m<i`$ 为整数。
2. 对相邻 $`i,l=i+1`$，令 $`r`$ 遍历 $`-i,\ldots,i-1`$，$`\beta=r/i`$（$`r\ge0`$）或 $`\beta=1+r/l`$（$`r<0`$）。设
   $`\displaystyle p=F_i+\frac{\max(-r,0)}{il},\qquad q=F_l+\frac{\max(r,0)}{il}. `$
   在区间 $`[\beta+A_l,\beta+A_i]`$ 上取仿射函数，左值 $`q`$，右值 $`p`$。保留函数值 $`\triangleleft b`$ 的部分。若两端都符合就取整段，都不符合就舍弃。只有一个端点符合时，分割点为
   $`\displaystyle \beta+A_i-(A_i-A_l)\frac{b-p}{q-p}. `$
   这个区间正好遍历余数跳变位置 $`\theta-\sqrt d A=\beta`$ 上的一切混合比例。

只需 $`i\le 2b/d`$，因为两个相邻大小的对角代价都不小于 $`di/2`$。若 $`d=s`$，两个 $`W_s`$ 都是有理数，局部原子质量就是
```math
 w=W_s(L/2,sH;\le)-W_s(L/2,sH;<).
```
在 $`j=0`$ 时，$`F_k=F_{k+1}=sH`$，其余纯类最低代价严格更大，这可由 $`f`$ 严格凸直接看出。取得该水平只能用两类余数都为零的混合，或两个纯类各自余数为零的有限个点，故 $`w=\min(1,s/2)`$。

不同的无平方因子 $`s,d`$ 满足 $`\sqrt{s/d}\notin\mathbb Q`$，由 (13) 它们不可能在同一参数下都有平段。利用独立性可得精确质量
```math
 \boxed{\displaystyle
 \Pr(Z=h)=w
 \prod_{\substack{d\ne s,\ d\le4sH^2\\ d\text{ 无平方因子}}}
 \left(1-W_d\left(\frac{\sqrt{sd}\,L}{2d},\sqrt{sd}\,H;<\right)\right).} \tag{15}
```
这里 $`d>4sH^2`$ 时已有 $`\sqrt d/2>h`$。为方便也可把 (1) 中原本截掉的大平方类全部加回。它们总被 $`C_1`$ 的上界压住，故不改变最小值。

## 11. 有限部分的有理数验证

下面的 Python 程序只用标准库，逐个检查第 9 节留下的 $`(s,k,j)`$。每一个排除步骤都比较整数或分数。最后一列概率的输出才使用浮点格式。

对 $`d\ne s`$，用相差 $`10^{-25}`$ 的有理数 $`a,b`$ 夹住 $`\sqrt{sd}`$。$`W_d`$ 随第一自变量不增，随第二自变量不减。前者是因为固定任意权重后，$`\sqrt d A`$ 随 $`\rho`$ 增加，且
```math
 \sqrt d A+\frac{\{i(\theta-\sqrt d A)\}}i
   =\theta-\frac{\lfloor i(\theta-\sqrt d A)\rfloor}i
```
单调不减。因而用 $`a`$ 算第一自变量、用 $`b`$ 算第二自变量，所得长度为上界。互换即得下界。若 (15) 某一因子的上界是零，整个候选就可排除。若上界非零，程序要求下界严格为正。若分辨率不足，断言会失败。对全部保留下来的原子，还要求所得概率区间宽度小于 $`10^{-18}`$。

```python
from fractions import Fraction as F
from math import isqrt

def width(d, rho, h, weak=False):
    def cmp(v):
        return v <= h if weak else v < h
    def shift(k):
        return rho / (k*k)
    def cost(k):
        return F(d*k, 2) + shift(k)
    intervals = []
    def add(a, b):
        if a >= b:
            return
        b -= a // 1
        a %= 1
        intervals.append((a, min(1,b)))
        if b > 1:
            intervals.append((0,min(1,b-1)))
    for k in range(1, int(2*h/d)+1):
        l, n = k+1, k*(k+1)
        u, v = cost(k), cost(l)
        x, y = shift(k), shift(l)
        if u < h:
            if h-u >= F(1,k):
                return F(1)
            for b in range(k):
                a = x + F(b,k)
                add(a, a+h-u)
        if not (cmp(u) or cmp(v)):
            continue
        if cmp(u) and cmp(v) and x-y >= 1:
            return F(1)
        for j in range(-k,k):
            a = F(j,k) if j >= 0 else F(j+l,l)
            p, q = u+F(max(-j,0),n), v+F(max(j,0),n)
            if not (cmp(p) or cmp(q)):
                continue
            if cmp(p) and cmp(q):
                add(a+y, a+x)
            else:
                r = a+x-(x-y)*(h-p)/(q-p)
                add(a+y if cmp(q) else r, a+x if cmp(p) else r)
    total, right = F(0), F(0)
    for a, b in sorted(intervals):
        total += max(0,b-max(right,a))
        right = max(right,b)
    return total

def flat(s,k,j):
    n = k*(k+1)
    L = F(n*(s*n+2*j),2*k+1)
    H = max(F(i,2)+L/(2*s*i*i) for i in (k,k+1))
    return L,H

def sf(n):
    return all(n%(i*i) for i in range(2,isqrt(n)+1))

def bounds(s,L,H,d):
    M = 10**25
    r = isqrt(s*d*M*M)
    a, b = F(r,M), F(r+1,M)
    lo = width(d,a*L/(2*d),b*H)
    hi = width(d,b*L/(2*d),a*H)
    return 1-lo, 1-hi

def verify():
    survivors = []
    for s in range(1,16):
        if not sf(s):
            continue
        for k in range(1,65):
            for j in (range(-k,k) if s==1 else [0]):
                L,H = flat(s,k,j)
                if not L:
                    continue
                if j==0:
                    w = min(F(s,2),1)
                else:
                    a=width(s,L/2,s*H)
                    if a==1:
                        continue
                    w=width(s,L/2,s*H,True)-a
                    if w==0:
                        continue
                lo=hi=w
                for d in range(1,int(4*s*H*H)+1):
                    if d==s or not sf(d):
                        continue
                    p,q=bounds(s,L,H,d)
                    if q==0:
                        break
                    assert p>0
                    lo*=p
                    hi*=q
                else:
                    assert 0<lo<=hi and hi-lo<F(1,10**18)
                    survivors.append((s,k,j,L,H,w,lo,hi))
    for s,k,j,L,H,w,lo,hi in survivors:
        print(s,k,j,L,H,w,format(float(lo),'.12g'),format(float(hi-lo),'.2g'))

verify()
```

程序输出十四行，依次为 $`s,k,j,L,H,w`$、概率下界的显示值和夹逼区间的宽度。表中将 $`L,H`$ 乘以 $`\sqrt s`$ 还原为 $`\lambda,h`$，再按 $`\lambda`$ 排序。
