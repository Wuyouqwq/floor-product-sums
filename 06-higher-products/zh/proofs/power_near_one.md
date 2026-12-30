# 从均值到幂矩，所有样本数共用一个右邻域

[幂次预算与接触条件](power_tail.md) · [二点比较](power_binomial.md) · [两次抽样](power_pair.md)

**定理。** 存在绝对常数 $`\epsilon>0`$。对所有整数 $`k\ge2`$、$`1<p<1+\epsilon`$ 和 $`0<v<1`$，令 $`W_1,\ldots,W_k`$ 为非负随机变量 $`W`$ 的独立副本，则
```math
 \boxed{\displaystyle
 \max_{\mathbb E W^p\le v}\Pr\left(\sum_{i=1}^k W_i\ge k\right)
   =\max\{v^k,\ 1-(1-r)^k\}.} \tag{1}
```
这里 $`0<r<1/k`$ 由下式唯一确定。记 $`q=p-1`$，
```math
 \begin{gathered}
 z=(1+T)^{-q},\quad g=1-(1-z)/k,\quad
 r=z/(kg),\quad \ell=\frac1{1+T/k},\quad H=(1+T)\ell,\quad
 v=\ell^q/g .
 \end{gathered} \tag{2}
```
取等者恰为达到较大值的下列候选，交点处两种都取等。

* 团以概率 $`v`$ 取 $`1`$，否则取 $`0`$。
* 一次命中以概率 $`r`$ 取 $`H`$，否则取 $`\ell`$。有 $`H+(k-1)\ell=k`$。

证明不提供 $`\epsilon`$ 的有效数值。$`k=1`$ 直接用马尔可夫不等式，$`k=2`$ 已由[两次抽样稿](power_pair.md)对全部 $`p>1`$ 证明。以下 $`k\ge3`$。

**外部依赖。** 以下 CSS 指 Cheng Chi、Shuang Sun、Yan Wang 的[预印本第 2 版](https://arxiv.org/abs/2610.16203v2)。使用其[定理 1.2](https://arxiv.org/pdf/2610.16203v2#page=4)的均值预算结论和等号分类，另用第 3、4 节的几个独立不等式，均在使用处注明。将该文的单项乘以 $`k`$ 后，$`p=1`$ 的两支是 $`v^k`$ 与 $`1-(1-v/k)^k`$，支点分别为 $`0,1`$ 和 $`0,k`$。本文只在这一端点援引该极值定理。

## 1　反例只须看两类参数

记 $`P_+=1-(1-r)^k`$，$`P`$ 为实际最优值，$`f=1-P`$。对极大分布 $`\mu`$ 记
```math
 F(x)=\Pr\left(x+\sum_{i=2}^k W_i\ge k\right).
```
由[幂次稿第 2 节](power_tail.md)，极大者存在，支撑包含在 $`[0,k]`$，并有
```math
 \begin{gathered}
 \mathbb E W^p=\mathbb E W^q=v,\qquad
 F(x)\le P+\beta(x^p-v)\quad(x\ge0),\\
 F(x)=P+\beta(x^p-v)\quad(x\in\operatorname{supp}\mu),
 \qquad 0<\beta\le P/v .
 \end{gathered} \tag{3}
```
置
```math
 D=f/\beta,\qquad A=(D+v)^{1/p},\qquad Y=(W^p-v)/D.
 \tag{4}
```
由 (3) 有 $`\operatorname{supp}\mu\subset[0,A]`$，由 $`F(k)=1`$ 有 $`A\le k`$。条件于整组失败，单项分布相对于 $`\mu`$ 的密度恰为 $`1-Y`$。因 $`\mathbb E Y=0`$，用 $`\sum_iY_i`$ 与失败指标的协方差，有
```math
 V:=k\mathbb E Y^2\le P/f. \tag{5}
```

假设定理不成立，取 $`p\downarrow1`$ 的反例序列。由[幂次稿第 3.1、3.3 节](power_tail.md)，每行可改取下列两种情形之一。这里仅用曲线单交及混合求导，均对每个 $`p>1`$ 有效。

1. **交点。** $`P_+=v^k`$，存在不同于两个候选的极大者。
2. **内部。** $`P_+>v^k`$，存在不同于一次命中的极大者，而且 (3) 可取 $`\beta=f/(H^p-v)`$，即 $`A=H`$。

确实，由高预算向下混入零点可将团支归至交点，开区间取等时的接触条件强迫团。若低预算一侧有反例，就在交点以下令 $`f/(1-P_+)`$ 取内部极小值。若只涉及额外等号，可直接取该点。对分布局部混合，利用 $`dP_+/dv=k(1-r)^{k-1}/(H^p-\ell^p)`$，即得上述斜率。

### 1.1　内部参数还有一次缩减

写 $`M=kr`$。在内部情形，若 $`M`$ 离开 $`1`$，则 $`z=(k-1)r/(1-r)\le M`$ 也离开 $`1`$，$`1+T`$ 至少按 $`e^{c/q}`$ 增长。这时[幂次稿第 3.2 节](power_tail.md)的割线证明可直接用，只须重验两个符号。为此令
```math
 U(x)=x^p-\frac pq\ell x^q+\frac1q\ell^p,\qquad
 b=r-\frac{(1-r)-(1-r)^k}{k-1}.
```
所需条件是
```math
 U(H)\ge U(0),\qquad
 \frac{U(H)}{H^p-\ell^p}>\frac{b}{r(1-r)^{k-1}}.
```
前者由 $`T>1/q`$ 得到。后者左端为 $`1-p(1-z)/(q(1+T-z))\to1`$。右端随 $`r`$ 递增，在 $`r=1/k`$ 时等于 $`1`$，因为
```math
 b/r=1-\frac1{k-1}\sum_{i=1}^{k-1}(1-r)^i .
```
当 $`k\to\infty`$、$`M\to m<1`$ 时，右端趋于 $`e^m-(e^m-1)/m<1`$，$`m=0`$ 时按连续性取 $`0`$。所以所需的严格余量在固定或增长的 $`k`$ 下都有。沿用该节式 (8) 及其后的割线比较，就只能取 $`\ell,H`$ 两点。故内部反例必有 $`M\to1`$。

### 1.2　增长样本数下的参数

以下写
```math
 f_0=e^{-1},\qquad P_0=1-e^{-1},\qquad \alpha=-\log P_0 .
```
当 $`k\to\infty`$ 时，交点也有 $`M\to1`$。事实上
```math
 P_+/v^k=[g^k-(1-1/k)^k](1+T/k)^{qk}.
```
若 $`M`$ 离开 $`1`$，方括号至少为 $`(1-1/k)^{k-1}z`$，且 $`q\log(1+T)\ge c>0`$。对任意固定的大整数 $`K`$ 和 $`k\ge K`$，
```math
 qk\log(1+T/k)\ge qK\log(1+T/K)
 \ge qK\log(1+T)-qK\log K .
```
于是比值趋于无穷，矛盾。若 $`T`$ 有界，比值趋于 $`P_0<1`$，也矛盾。故交点及其低预算侧都有 $`T\to\infty`$。由此两类反例都满足
```math
 M\to1,\quad z\to1,\quad v\to1,\quad P_+\to P_0,\quad f\le f_0+o(1).
 \tag{6}
```
这里 $`\ell^q\ge z`$。又由 $`m=\mathbb EW\le v^{1/p}`$ 和 CSS 定理 1.2，
```math
 P\le\max\{v^{k/p},\,1-(1-v^{1/p}/k)^k\}.
```
在两类反例中 $`v^k\le P_+\to P_0`$，所以均有 $`f\to f_0`$。交点处另有
```math
 d:=k(1-v)\to\alpha. \tag{7}
```
内部反例中 $`A=H\to\infty`$。

## 2　两种局部排除都不需一致的曲率

本节沿任意序列使用。幂次 $`p\downarrow1`$ 时，普通的二阶成本下界会丢掉一个 $`p-1`$。以下改用独立小偏移之和在越过一条水平线时多走了多少。

### 2.1　越界后的平均偏差

设 $`X_1,\ldots,X_j`$ 独立、中心化、绝对值至多为 $`\eta=o(1)`$，总方差为 $`\sigma^2=o(1)`$。记 $`V_i=\sum_{a\le i}X_a`$。对任何 $`t=o(1)`$，一致有
```math
 \mathbb E(t-V_j)_+\le o(1)\Pr(V_j<t). \tag{8}
```
取 $`\sigma>0`$，在含初始值 $`0`$ 的部分和中，第一次低于 $`t-2\sigma`$ 时停下。停下时到 $`t`$ 的距离至多为 $`2\sigma+\eta+|t|`$，余下增量的均值为零，方差至多为 $`\sigma^2`$。条件于停下时的信息，终值低于 $`t`$ 的概率至少为 $`3/4`$，终值到 $`t`$ 的平均绝对距离至多为 $`3\sigma+\eta+|t|`$。未停下的路径只需付 $`2\sigma\Pr(V_j<t)`$，故得 (8)。$`\sigma=0`$ 直接成立。

再者，固定 $`0<c_1<c_2`$，任意 $`i\le j`$ 都有
```math
 \Pr(V_i\ge c_2)\le o(1)\Pr(V_j>c_1). \tag{9}
```
第一次走到 $`(c_1+c_2)/2`$ 时停，其超出量至多为 $`\eta`$。若在第 $`i`$ 步或之前停下，终值 $`V_i\ge c_2`$ 的条件概率为 $`o(1)`$，$`V_j>c_1`$ 的条件概率为 $`1-o(1)`$。若未在前 $`i`$ 步停下，则 $`V_i<c_2`$。这证明 (9)。

### 2.2　靠近团

设一组普通值质量为 $`\pi`$，其中 $`W=1+o(1)`$ 一致成立，$`k(\mathbb E_GW-1)=o(1)`$，$`k\operatorname{Var}_G W=o(1)`$，下标 $`G`$ 表示普通组内的条件分布。其余值均为 $`o(1)`$，且 $`k(1-\pi)/\pi=O(1)`$。若 $`P\ge v^k`$ 且 $`\mathbb EW^p\le v`$，则最终必为团。

写 $`B=k(\mathbb E_GW-1)`$，$`V_i`$ 为 $`i`$ 个普通值各减去其均值后的和。令 $`J=\Pr(V_k<-B)`$、$`R=\Pr(V_k>1/4)`$。由 (8)，
```math
 B=\mathbb E(V_k+B)_+-\mathbb E(-B-V_k)_+\ge R/5-o(J).
```
若有至少一个普通组外的值，余下普通值的中心化和至少要达到 $`1/2`$ 才能通过。由 (9) 及 $`\pi^{-k}=O(1)`$，
```math
 1+pB\le(1+B/k)^{pk}\le (v/\pi)^k\le P/\pi^k\le1-J+o(R).
```
因此 $`J=R=B=0`$。全取普通值时和至少为 $`k`$ 且期望恰为 $`k`$，故普通值恒为 $`1`$，进而 $`\pi=v`$ 且其余值全为零。

### 2.3　靠近一次命中

设单项只在高低两组中，高组概率为 $`\rho`$。记 $`a`$ 为低组均值，$`b=k-(k-1)a`$。假设有尺度 $`A`$，其下限为正，满足
```math
 \begin{gathered}
 k\rho\asymp1,\qquad kr\asymp1,\qquad
 b/A\to1,\qquad a/A\to0,\\
 W_H/A=1+o(1),\quad W_L/A=o(1)\quad\text{在两组内分别一致成立},\\
 k\operatorname{Var}W_L/A^2=o(1).
 \end{gathered} \tag{10}
```
这里 $`W_H,W_L`$ 分别取两组条件分布，另要求 $`\rho`$ 与 $`1`$ 保持正距离。若 $`P\ge P_+`$、$`\mathbb EW^p\le v`$，则最终必为一次命中。

取 $`V_i`$ 为 $`i`$ 个独立 $`(W_L-a)/A`$ 之和，另取独立的 $`\delta=(b-W_H)/A=o(1)`$。恰有一个高值时的条件失败率是 $`J=\Pr(V_{k-1}<\delta)`$。令 $`R=\Pr(V_{k-1}>1/4)`$。由 (8) 对 $`\delta`$ 条件化，
```math
 B:=-\mathbb E\delta
 =\mathbb E(V_{k-1}-\delta)_+-\mathbb E(\delta-V_{k-1})_+
 \ge R/5-o(J).
```
全取低值时，通过要求 $`V_k\ge k(1-a)/A=(b-a)/A\to1`$。最后一个增量为 $`o(1)`$，由 (9) 知这种通过率为 $`o(R)`$。于是
```math
 P_+\le1-(1-\rho)^k-k\rho(1-\rho)^{k-1}J+o(R),\qquad
 k(\rho-r)\ge cJ-o(R) \tag{11}
```
其中 $`c>0`$。第二步用 $`1-(1-\rho)^k`$ 的凹性，在 $`r`$ 处取切线。

另一方面，固定概率 $`r`$，由 (2) 的最小成本性质有 $`rb^p+(1-r)a^p\ge v`$。对高值的幂在 $`b`$ 处取切线，低值用 Jensen 不等式，得
```math
 0\ge(\rho-r)(b^p-a^p)+p\rho b^{p-1}A B .
```
上式中 $`k\rho p b^{p-1}A/(b^p-a^p)`$ 有正下界和有限上界。与 (11) 合用，得 $`R=J=B=0`$。此时 $`\rho=r`$，成本不等式各处取等。由严格凸性和 (2) 的唯一极小点，分布必须为所列一次命中候选。

## 3　固定 $`k`$ 的序列

先取 $`k`$ 固定。[CSS 定理 1.2](https://arxiv.org/pdf/2610.16203v2#page=4) 中两支的交点记为 $`\beta_k`$，置 $`a_k=k\beta_k`$。有 $`a_k=(1+c_k/k)^{-1}`$，$`0<c_k<1/2`$，见该文引理 2.1。

幂次交点的 $`M`$ 及 $`v`$ 均趋于 $`a_k`$。事实上，固定 $`M\in(0,1)`$，由 (2) 有 $`z<1`$ 固定，故 $`\ell\to0`$、$`H\to k`$、$`v\to M`$。在 $`a_k`$ 两边各取一点，再用单交性即可。尤其内部反例的 $`M`$ 不可能趋于 $`1`$，按第 1.1 节已被排除。

在交点反例中取弱极限。因支撑在 $`[0,k]`$，幂次成本收敛到均值，通过事件闭。由 CSS 定理 1.2，极限只能是团或一次命中，且通过率收敛到对应值。将各项与极限独立地按分位耦合。极限未通过时，距门槛至少为 $`1`$，所以通过事件的对称差概率趋于零。

* 若为团，条件于首项的极限值为 $`0`$，有 $`F(W)`$ 的条件均值趋于零。由 (3) 得 $`\beta\to a_k^{k-1}`$。若一列支撑点有极限 $`x`$，则 (3) 的右端趋于 $`a_k^{k-1}x`$。在 $`0<x<1`$ 时条件通过率上极限为零，在 $`1<x<2`$ 时至多为 $`a_k^{k-1}`$。在 $`x\ge2`$ 时右端大于 $`1`$，因为 $`a_k^{1-k}<e^{1/2}<2`$。所以全部支撑渐近集中到 $`0,1`$ 的任意小邻域，第 2.2 节适用。
* 若为一次命中，条件于首项的极限值为 $`k`$，有 $`F(W)`$ 的条件均值趋于 $`1`$。故 (3) 的直线在极限中经过 $`(k,1)`$ 和 $`(0,1-(1-\beta_k)^{k-1})`$。对任何 $`0<x<k`$，条件通过率上极限至多为该直线在零点的值，严格低于直线在 $`x`$ 处的值。因而全部支撑渐近集中到 $`0,k`$ 附近，第 2.3 节取尺度 $`k`$ 即可。

以上条件通过率上界均由其余 $`k-1`$ 项的耦合及闭事件得到。这就排除了固定样本数。

## 4　当接触直线给出的尺度趋于无穷

以下 $`k\to\infty`$。本节处理 $`A\to\infty`$，第 5、6 节再处理 $`A`$ 有界。允许沿途取子列。

### 4.1　把接触条件换成普通的方差

写 $`m=\mathbb EW,\ \Delta=k(1-m)`$，$`d=k(1-v)`$。先证
```math
 q\log A=o(1),\qquad \Delta=o(A).
 \tag{12}
```
在 $`0<q\le1/2`$ 时，令
```math
 J(x)=x^p-\frac pq x^q+\frac1q,\qquad
 R(x)=x^p-1-p(x-1).
```
这些量非负，且由 (3)
```math
 k\mathbb E J(W)=d/q,\qquad p\Delta=d+k\mathbb E R(W).
```
在 $`0\le x\le A`$ 上有绝对常数 $`C`$ 使
```math
 (x-1)^2\le C(1+A)J(x),\qquad
 R(x)\le C q(1+\log A)J(x). \tag{13}
```
第一式对 $`J'(x)=p x^{q-1}(x-1)`$ 积分即可。第二式在 $`0<x<1`$ 用
$`(1-x^q)x^{1-q}/(1-x)\le q`$，即 $`x^{1-q}\le q+(1-q)x`$。在 $`x>1`$ 用
$`(x^q-1)x^{1-q}/(x-1)\le q x\log x/(x-1)`$。对导数的比较从 $`1`$ 积分并取连续延拓。

在交点，$`d=O(1)`$，故 $`\Delta=O(1+\log A)=o(A)`$。若 $`qA\to\infty`$，由 (13) 有 $`k\operatorname{Var}W/A^2\to0`$。于是 $`F(A/2)\to1`$，和 (3) 矛盾，因为其上界为 $`P+f((A/2)^p-v)/D`$，而 $`f\to f_0`$。所以 $`qA=O(1)`$，得 (12)。

内部情形有 $`A=H`$，由 (6) 直接得 $`q\log A=o(1)`$。若 $`A\le k/2`$，由 $`T=(A-1)/(1-A/k)\le2A`$ 及 (2) 有 $`d\le qT`$，所以 (13) 仍给 $`\Delta=o(A)`$。若 $`A>k/2`$，用 $`m\ge v/A^q\to1`$ 即可。

取 $`S=(\sum_i W_i-k)/A`$，令 $`R_f=\mathbb E(-S\mid S<0)`$。因为 $`q\log A=o(1)`$，在整个 $`[0,A]`$ 上
```math
 x^p-1=(x-1)(1+o(1)),\qquad D/A\to1 .
```
这里割线斜率在 $`1`$ 和 $`pA^q`$ 之间。又 $`d\le p\Delta=o(A)`$。由 (5) 及 $`f\to f_0`$ 有 $`V=O(1)`$，于是
```math
 \operatorname{Var} S=V+o(1),\qquad
 R_f=\Delta/A+(k/A)\mathbb E[(W-m)Y]=V+o(1). \tag{14}
```
第二式用到了失败时的边缘密度 $`1-Y`$。具体地，将
$`\mathbb E(W^p-1)^2=\mathbb E(W^p-v)^2+(1-v)^2`$ 及
$`\mathbb E[(W-1)(W^p-1)]=\mathbb E[(W-m)(W^p-v)]+(m-1)(v-1)`$ 与 $`\mathbb E(W-1)^2`$ 比较，误差乘 $`k/A^2`$ 后为 $`o(1)`$。若 $`V\to0`$，仍由 $`F(A/2)\to1`$ 与 (3) 矛盾。因此 $`V`$ 有正下界。

还要用一次条件方差估计。记 $`s=\min\operatorname{supp}\mu`$。函数
```math
 Q(x)=\mathbb E\left(k-x-\sum_{i=2}^k W_i\right)_+
```
在 $`[s,\infty)`$ 的 Lipschitz 常数至多为 $`1-F(s)\le f(1+v/D)`$。因此
```math
 \begin{aligned}
 \operatorname{Cov}(S,(-S)_+)&=(k/A^2)\operatorname{Cov}(W,Q(W))\\
 &\ge -f(1+v/D)\operatorname{Var}S,\\
 \mathbb E(S^2\mid S<0)&\le(1+v/D)\operatorname{Var} S+(\Delta/A)R_f .
 \end{aligned} \tag{15}
```
协方差下界只须取两个独立副本相减。这个估计沿用 CSS 引理 4.3 的思想。

### 4.2　小幅改变抽样权重

这里用 [CSS 引理 3.3](https://arxiv.org/pdf/2610.16203v2#page=16) 的如下直接推论。对一列非负有界独立同分布的单项，仍以 $`k`$ 为总和门槛、$`A`$ 为尺度，记单项均值为 $`m'`$，$`f'`$ 为失败概率，$`R'`$ 为条件于失败时的平均缺口除以 $`A`$，$`\Delta'=k(1-m')`$。若
```math
 m'>0,\qquad m'=O(1),\qquad A\to\infty,\qquad
 R'\asymp1,\qquad |\Delta'|/A\le R'/2,
```
则
```math
 \log f'\ge-1+\frac{\Delta'}{A R'}+o(1). \tag{16}
```
确实，将单项除以 $`k`$，在该引理中取 $`h=\lfloor(A R'-\Delta')/m'\rfloor`$，则
```math
 f'\ge (1-m'/(A R'))^h\,\frac{\Delta'+h m'}{A R'} .
```
最后的分式趋于 $`1`$。该引理允许 $`\Delta'`$ 为负，这对下面的双向变动很重要。

取小的固定实数 $`t`$，用密度 $`1+tY`$ 改变单项分布，各次仍独立。带下标 $`t`$ 表示改变后的量。有
```math
 \begin{aligned}
 f_t&=f(1-tV)+O(t^2),\\
 \Delta_t/A&=\Delta/A-t(R_f-\Delta/A),\\
 R_t&=R_f+O(|t|).
 \end{aligned} \tag{17}
```
第一式由条件密度 $`1-Y`$ 给出一阶项。余项在 $`k`$ 上一致，因为乘积密度去掉常数项和一次项后，余项的平方期望为
$`(1+t^2V/k)^k-1-t^2V=O(t^4)`$。由 $`\mathbb ES^2=O(1)`$ 同样得到第三式。新均值为正且有界，因为 $`A\le k`$。

沿子列设 $`V\to V_0>0`$。对正负小 $`t`$ 都用 (16)，先令 $`k\to\infty`$，由 $`f\to e^{-1}`$、(14)、(17)，得到
```math
 -1-t V_0+O(t^2)\ \ge\ -1-t+O(t^2).
```
所以 $`V_0=1`$。再用 (15)，得
```math
 V\to1,\qquad R_f\to1,\qquad
 \mathbb E\big[(S+1)^2\mid S<0\big]\to0 . \tag{18}
```
也就是说，失败时几乎总是恰差一个尺度 $`A`$。

### 4.3　从条件等式到全支撑

若某列支撑点 $`x`$ 满足 $`x/A\to c\in(0,1)`$，因 $`W_1\ge0`$，有
```math
 F(x)\le\Pr(S\ge-x/A)\le P+o(1)
```
其中末步用 (18)。但 (3) 给出 $`F(x)=P+f(c+o(1))`$，矛盾。故全部支撑分成 $`W/A=o(1)`$ 和 $`W/A=1+o(1)`$ 两组。

高组质量记为 $`\rho`$。由 (5)、(18)，$`k\rho\le1+o(1)`$，而由支撑接触条件，任何高值处的条件失败率均为 $`o(1)`$。所以有高值且失败的概率至多为 $`k\rho\,o(1)=o(1)`$。全取低值时 $`S`$ 的分布因而在 $`-1`$ 附近保有固定正质量。

在全低条件下，$`S`$ 的均值及方差有界，因为全低概率有正下界。各增量支撑直径均为 $`o(1)`$，故总方差只要沿子列趋于正数，中心化和就趋于非退化正态分布。此处也可逐项展开特征函数，三阶余项之和为总方差乘 $`o(1)`$。这和 $`-1`$ 处的原子矛盾。于是全低条件下方差趋零，均值趋于 $`-1`$。把单项方差按高低组拆开，由 $`\operatorname{Var}S\to1`$ 知 $`k\rho\to1`$。若 $`a`$ 为低组均值，已有 $`k(1-a)/A\to1`$，故 $`[k-(k-1)a]/A\to1`$。第 2.3 节的全部条件满足，从而不可能有反例。

## 5　有界尺度，怎样合法引入零原子

剩下 $`k\to\infty`$ 而 $`A`$ 有界。由第 1.2 节，只可能是交点。下面先说明本节与均值问题的区别。均值问题的极大者可以直接分出规定质量的零原子。这里幂次即使只比 $`1`$ 大一点，真实分布也可能没有任何零原子。需要用 (3) 提取近零质量，再把通过概率和平均缺口同向传到一个辅助模型。

### 5.1　记号与条件方差

取子列使 $`D\to D_0`$，由 $`\beta\le P/v`$ 知 $`D_0\ge f_0/P_0>0`$。此时 $`A\to1+D_0`$。仍写 $`m=\mathbb EW`$、$`\Delta=k(1-m)`$，另记
```math
 S=\sum_{i=1}^kW_i,\quad
 a_f=\mathbb E(k-S\mid S<k),\quad v_f=\operatorname{Var}(S\mid S<k).
```
由 (5) 及 $`x^p-1=(x-1)(1+o(1))`$ 在有界支撑上一致成立，得 $`k\mathbb E(W-1)^2=O(1)`$。又 $`x^p-1-p(x-1)=O(q)(x-1)^2`$ 在此区间成立。后者在 $`x\ge1/2`$ 用二阶导数，在 $`x<1/2`$ 用 $`x^u\log x`$ 对 $`u\ge1`$ 一致有界。故 $`\Delta=d+o(1)\to\alpha`$。由 (3) 的失败密度和 (15) 的同一协方差证明，
```math
 \begin{aligned}
 a_f&=\Delta+k\mathbb E[(W-m)Y]=\alpha+\frac{k\operatorname{Var}W}{D_0}+o(1),\\
 v_f+a_f^2&\le (1+v/D)k\operatorname{Var}W+\Delta a_f .
 \end{aligned} \tag{19}
```
取子列使 $`a_f\to a_*`$，于是
```math
 \limsup v_f\le (a_*-\alpha)(1+D_0-a_*).
 \tag{20}
```

### 5.2　取出近零质量，保留通过事件

仍记 $`a_k=k\beta_k`$，$`c_k=k(1-a_k)/a_k`$。由 $`a_k^k=1-(1-a_k/k)^k`$ 及 $`0<c_k<1/2`$，有 $`c_k\to\alpha`$。对固定 $`\epsilon>0`$ 和 $`x\ge\epsilon`$，在当前支撑上有
```math
 0\le1-x^q+q(x-1)\le O_\epsilon(q)(x-1)^2 .
```
在 $`x<\epsilon<1`$ 时该量至多为 $`1`$。因其期望的 $`k`$ 倍为 $`d-q\Delta\to\alpha`$，故
```math
 \liminf k\Pr(W<\epsilon)\ge\alpha \qquad(\epsilon>0).
```
将单项分位最低的 $`1-a_k`$ 质量标记为底组，原子可随机分组。底组条件均值趋于零，因为 $`k(1-a_k)\to\alpha`$ 且支撑有界。余下组的条件变量记为 $`Z`$，有 $`\mathbb EZ=1+o(1/k)`$。

构造平均值恰为 $`1`$ 的变量 $`Q`$。先将 $`Z`$ 提高 $`\eta_k/k`$，再以概率 $`o(1/k)`$ 改取零，使均值回到 $`1`$。这里 $`\eta_k\downarrow0`$ 足够慢，使 $`k|\mathbb EZ-1|=o(\eta_k)`$ 且底组条件均值为 $`o(\eta_k)`$。辅助变量 $`\widetilde W`$ 在底组取零，否则按此法从 $`Z`$ 得到 $`Q`$，故
```math
 \mathcal L(\widetilde W)=(1-a_k)\delta_0+a_k\mathcal L(Q),\qquad
 \mathbb E\widetilde W=a_k,\qquad k\mathbb E|\widetilde W-W|=o(1).
```
独立复制这个耦合。对 $`j=k,k-1`$，以概率 $`1-o(1)`$，底组总和至多为 $`\eta_k/3`$，余下组至少有 $`k/2`$ 个，且没有额外改取零。于是 $`\sum_{i\le j}\widetilde W_i\ge\sum_{i\le j}W_i`$。这一步的单向余量保住了可能恰在门槛的大原子。

记 $`\widetilde P_j=\Pr(\sum_{i\le j}\widetilde W_i\ge k)`$、$`\widetilde E=\mathbb E(\sum_{i\le k}\widetilde W_i-k)_+`$。由上述耦合、CSS 定理 1.2 及 (3)，
```math
 \begin{gathered}
 \widetilde P_k=a_k^k+o(1),\qquad
 \widetilde P_{k-1}\ge F(0)-o(1)\quad\text{若 }0\in\operatorname{supp}\mu,\\
 \widetilde E=\mathbb E(S-k)_++o(1)=f_0 a_*-\alpha+o(1).
 \end{gathered}
```

还需要 $`\widetilde P_{k-1}\ge P_0-f_0/D_0-o(1)`$，而 (3) 在零点可能没有等号。为此在原来 $`k-1`$ 项外另加一个独立的底组条件变量。其均值是 $`o(\eta_k)`$，故如上用 $`\eta_k/3`$ 控制它，所需两份总和的上界可分别改用 $`\eta_k/5`$。于是辅助的 $`k-1`$ 项仍以概率 $`1-o(1)`$ 支配这 $`k`$ 项。对底组条件化使用支撑等式 (3)，得到
```math
 \boxed{\displaystyle
 \widetilde P_{k-1}\ge P_0-f_0/D_0-o(1).} \tag{21}
```

### 5.3　辅助模型要么接近团，要么有大的条件缺口

本节列清所用的 CSS 不等式。该文以 $`1`$ 为门槛，故输入其引理的是 $`Q/k`$ 与 $`\widetilde W/k`$，均在 $`[0,1]`$ 中。两种模型都不要求精确达到极值。

令 $`w=\mathbb E(\sum_{i=1}^k Q_i-k)_+`$，其中 $`Q_i`$ 独立同分布。因 $`k\mathbb E(Q-1)^2=O(1)`$，$`w`$ 有界。写
```math
 u_s=s(1-1/s)^s,\qquad
 H_k(u_s)=(1-1/s)^s,\qquad
 B_k(u_s)=\sum_{\ell=1}^{s-1}\binom k\ell(c_k/k)^\ell
              [1-(1-1/s)^{s-\ell}] .
```
在每个 $`[u_s,u_{s+1}]`$ 上，$`B_k`$ 线性插值，$`H_k`$ 取 $`x[1-(x/s)^{1/s}]`$，后者严格凹且非降。由 [CSS 引理 3.5、3.7 及推论 3.8 的证明](https://arxiv.org/pdf/2610.16203v2#page=18)，
```math
 H_k(w)\le \Pr\left(\sum_{i=1}^k Q_i<k\right)\le B_k(w)+o(1). \tag{22}
```
具体地，第一步是其引理 3.5。按辅助模型的底组次数展开 $`\widetilde P_k`$，利用 $`\widetilde P_k=a_k^k+o(1)`$ 及 $`a_k^k\to P_0>0`$，中项等于
$`\sum_{\ell=1}^{k-1}\binom k\ell(c_k/k)^\ell\Pr(\sum_{i\le k-\ell} Q_i\ge k)+o(1)`$。对这个和用其引理 3.7，恰得 (22)。所以这里可以容许 $`o(1)`$，无需直接套用推论中对极大者的陈述。

在 $`s=2,3,4`$ 的节点上，$`H_k(u_s)-B_k(u_s)`$ 的极限均严格为正。把 $`\binom k\ell(c_k/k)^\ell`$ 换成 $`\alpha^\ell/\ell!`$ 即可，三个极限分别大于 $`0.020,0.006,0.001`$，用 $`\alpha<0.45868`$ 可验。$`s=1`$ 两者相等。故取收敛子列后，只可能 $`w\to0`$ 或 $`\lim w>u_4`$。

**若 $`w\to0`$。** 由于和的均值为 $`k`$，其中心化和的绝对一阶矩为 $`2w`$。四阶矩有界，由独立展开及 $`Q`$ 有界、总方差有界即知。因此 $`k\operatorname{Var}Q\to0`$，进而 $`k\mathbb E(Z-1)^2=o(1)`$。条件于首项出自底组时，其他普通项的偏移和依概率趋于零，所有底组值之和也依概率趋于零，所以条件通过率趋零。由 (3) 得 $`\beta\to P_0`$。

如第 3 节，任一支撑点的极限 $`x`$ 在 $`0<x<1`$ 时条件通过率上极限为零，在 $`1<x<2`$ 时至多为 $`P_0`$，因为后一种情形不能再有底组值，而 $`(a_k)^{k-1}\to P_0`$。在 $`x\ge2`$ 时接触直线的极限 $`P_0x>1`$。所以全部支撑分成趋于 $`0`$ 与趋于 $`1`$ 两组。取趋于 $`1`$ 的一组为 $`G`$。由于 $`k\mathbb E(Z-1)^2=o(1)`$ 及底组均值趋零，重新分组引起的错配概率为 $`o(1/k)`$，从而 $`k\operatorname{Var}_G W=o(1)`$，$`k(1-\pi)\to\alpha`$，$`k(\mathbb E_G W-1)\to0`$。这由第 2.2 节排除。

**若 $`\lim w>u_4`$。** 对全取 $`Q`$ 时的失败事件，随机将各项以概率 $`1-a_k`$ 置零。失败必保持，故
```math
 f_0 a_*+o(1)=\mathbb E\left(k-\sum_{i=1}^k\widetilde W_i\right)_+
 \ge a_k w+k(1-a_k)H_k(w).
```
因此 $`a_*\ge(4+\alpha)(3/4)^4/f_0>15/4`$。由 (20) 知 $`D_0>11/4`$。

再用 [CSS 引理 4.8、4.9](https://arxiv.org/pdf/2610.16203v2#page=38) 得
```math
 \frac{[k(1-a_k)+\widetilde E-a_k f_k]\,
             [a_k^k-\widetilde P_{k-1}]}{a_k f_k^2}>\frac{23}{24},
 \qquad f_k=1-a_k^k. \tag{23}
```
为核对这一步的适用范围，沿用该文式 (4.13) 的 $`E^*,V^*`$。其引理 4.8 只要求保留部分均值为 $`1/k`$ 及 $`a_k\ge(k-1)/k`$。存在 $`t\in[0,w]`$ 使 $`\widetilde P_{k-1}=V^*(t)`$、$`\widetilde E\ge kE^*(t)+a_k^k(w-t)`$。若 $`t<u_3`$，可改取 $`u_3`$，因为 $`V^*`$ 递增，且
```math
 k E^*(t)\ge a_k^k t,\qquad
 k E^*(u_3)=a_k^k(u_3+c_k/3)<a_k^k u_4 .
```
故总可在 $`[u_3,u_k]`$ 找到同一个参数使 $`\widetilde P_{k-1}\le V^*`$、$`\widetilde E\ge k E^*`$。该文引理 4.9(i) 给出第二方括号的正性，第一方括号即使只用 $`\widetilde E\ge0`$ 也最终为正。用 4.9(ii) 即得 (23)，同样无须辅助模型为精确极大者。代入 (21) 及 $`\widetilde E`$ 的极限，
```math
 D_0>11/4,\qquad
 0\le \xi:=\frac{1+D_0-a_*}{D_0}\le\frac1{24}.
 \tag{24}
```

## 6　分离与再加权排除最后一种情形

以下是 [CSS 第 4.4、4.5 节](https://arxiv.org/pdf/2610.16203v2#page=32) 在当前极限中的版本。与精确均值问题相比，本节允许 (24) 右端取等，不需要原分布真的有零原子。

### 6.1　出现间隙

由 (19)、(20)、(24)，有
```math
 \begin{aligned}
 B&:=\lim\frac{k\operatorname{Var}W}{D_0^2}
     =1-\xi+\frac{1-\alpha}{D_0},
 &\frac{23}{24}<B<1+\frac{13}{66},\\
 \limsup\frac{v_f}{D_0^2}
 &\le B\xi\le\frac1{24}\left(\frac{23}{24}+\frac{13}{66}\right)
 <\frac7{144}.
 \end{aligned} \tag{25}
```
这里用到 $`\alpha>11/24`$。若支撑点有极限 $`x=1+\tau D_0`$，$`1/10\le\tau\le7/8`$，则因单项非负，失败条件下缺口不超过该支撑点的概率下极限至少为 $`\tau`$。确实，缺口大于该点要求其他 $`k-1`$ 项加该点后仍失败，用 (3) 再除以 $`f`$ 即得。由单侧二阶矩界，
```math
 \liminf v_f/D_0^2\ge
 \frac{\tau(23/24-\tau)^2}{1-\tau}
 \ge\frac7{96}\frac23=\frac7{144}.
```
最后一步分别估计 $`\tau(23/24-\tau)`$ 及 $`(23/24-\tau)/(1-\tau)`$。矛盾。

支撑必须还有高于 $`1+7D_0/8`$ 的一组。否则令 $`X=(W-m)/D_0`$，$`|X|\le\max(1/D_0,1/10)+o(1)`$。由 CSS 定理 4.6 所列 Berry–Esseen 不等式，记 $`\Phi`$ 为标准正态分布函数，
```math
 f_0\ge\Phi\left(\frac{\alpha}{D_0\sqrt B}\right)
    -\frac{0.475}{\sqrt B}\max(1/D_0,1/10)>\frac38 .
```
确实正态分布的自变量在 $`[0,1/2]`$，可用 $`\Phi(x)\ge1/2+x/3`$，再用
$`(0.475-11/72)/(11/4)<0.118`$ 和 $`\sqrt B>\sqrt{23/24}`$。这与 $`f_0=e^{-1}`$ 矛盾。

### 6.2　最低高值的条件失败率太小

取高组的最小支撑点 $`y`$。通过子列，可写
```math
 y\to1+(1-\gamma)D_0,\qquad 0\le\gamma\le1/8 .
```
低组条件变量记为 $`Z`$，均值为 $`m_0`$，高组质量为 $`\rho`$。由 (25) 和支撑有界，可再取子列使
```math
 \tau=\lim k\rho,\quad M=\lim k(m-m_0),\quad
 V_L=\lim k\operatorname{Var}(Z)/D_0^2
```
均存在且有限，$`m_0\to1`$。按高低组拆方差，利用高值与 $`m_0`$ 的差介于 $`(1-\gamma)D_0+o(1)`$ 与 $`D_0+o(1)`$ 之间，得
```math
 \tau\le B/(1-\gamma)^2<5/3,\qquad
 M\ge \tau(1-\gamma)D_0,\qquad V_L\ge B-M/D_0 . \tag{26}
```
其中最后一式也可将高组的二阶矩以上界乘一阶矩控制。由支撑接触等式，
```math
 \pi:=\limsup\Pr(Z_1+\cdots+Z_{k-1}<k-y)
      \le f_0\gamma e^\tau .
 \tag{27}
```
这里 $`Z_i`$ 为独立副本。只需在条件于首项为 $`y`$ 的失败事件中保留其余全低的部分。

若 $`M\ge(1-\gamma)D_0`$，则 $`k-y-(k-1)m_0`$ 的极限至少为 $`\alpha`$。由 CSS 定理 1.2 对 $`Z/(k-y)`$ 的结论，$`\pi\ge\min(1-e^{-\alpha},e^{-1})=f_0`$。这与 (27)、$`\gamma\le1/8`$、$`\tau<5/3`$ 矛盾。故可置
```math
 u=1-\frac{M}{(1-\gamma)D_0}>0,\quad
 t=(1-\gamma)u,\quad s=t+\gamma=1-M/D_0 .
```
有 $`\tau\le1-u,\ \pi\le\gamma e^{-u}`$。由 (25)、(26)，
```math
 V_L>s-1/24.
```
另一方面，全取低值时总和的平均缺口趋于 $`\alpha+M`$。由单侧二阶矩界，
```math
 e^{-1}\ge e^{-\tau}
   \frac{(\alpha+M)^2}{V_L D_0^2+(\alpha+M)^2},
 \qquad
 V_L\ge(e^u-1)\left(\frac{\alpha+M}{D_0}\right)^2>t(1-s)^2 .
```
因此 $`V_L>t/2`$。否则第一条方差下界及 $`t\le s`$ 给 $`s<1/12`$，和第二条矛盾。

### 6.3　让低组自己面对均值门槛

以
```math
 1-\frac{t}{V_L}\frac{Z-m_0}{D_0}
```
为密度改动每个低值的分布。由于 $`t/V_L<2`$ 且 $`(Z-m_0)/D_0\le 1/10+o(1)`$，这确为正密度。改动后均值 $`m'`$ 满足
```math
 (k-y)-(k-1)m'\ \longrightarrow\
 \alpha+M-(1-\gamma)D_0+tD_0=\alpha .
```
因此由 CSS 定理 1.2，改动后 $`k-1`$ 项总和小于 $`k-y`$ 的概率下极限至少为 $`f_0`$。但乘积密度的二阶矩趋于 $`\exp(t^2/V_L)`$。由柯西不等式，这一概率的平方的上极限至多为
```math
 \pi\exp(t^2/V_L)
 \le\gamma\exp\!\left(-u+\frac{t^2}{V_L}\right)
 \le\gamma\exp\!\left(2(1/24-\gamma)_+\right)
 \le1/8<e^{-2}.
```
这里用了 $`t\le u`$、$`t-V_L<1/24-\gamma`$ 及 $`t/V_L<2`$。最后一个非严格不等式在 $`[0,1/24]`$ 上看单调性，在 $`[1/24,1/8]`$ 上直接成立。矛盾排除了最后一种序列。

至此，固定与增长的样本数、交点与内部预算均已覆盖。由反证法得到与 $`k,v`$ 无关的右邻域以及 (1) 的全部等号。

## 7　整个 $`1<p\le2`$ 区间的支撑界与交点归约

本节起不再要求 $`p`$ 充分靠近 $`1`$。以下证明**接触直线给出的上端点**不超过一次命中的高值。这比只限制实际支撑略强。关键是截去最高分位时还保留其中的失败事件。若忽略这一项，原先割线论证所需的系数在 $`p`$ 接近 $`1`$、$`k`$ 很大时确会变号。

**定理二。** 令 $`k\ge3,\ 1<p\le2,\ 0<v<1`$。若 $`P_+\ge v^k`$，则 (3) 中任一极大者和任一可用斜率均满足
```math
 \boxed{\displaystyle A=\left(v+\frac{1-P}{\beta}\right)^{1/p}
       \le H .} \tag{28}
```
等号仅在一次命中候选上出现。故仅须在两支的唯一交点验证 (1)，即可得全部预算的值以及两边开区间的唯一性。交点本身的等号分类仍须另行检验。

以下到第 10 节给出定理二的证明。最后的常数比较附精确有理数程序。本节的归约不需要 CSS 的结果。

### 7.1　保留被删掉的失败事件

记 $`f_*=1-P_+=(1-r)^k`$、$`M=kr`$，并写
```math
 w(s)=1-\frac{f_*}{(1-s)^k},\qquad
 c=\frac1r\int_0^r w(s)\,ds
 =1-\frac1{k-1}\sum_{i=1}^{k-1}(1-r)^i .
```
反设 $`A\ge H`$。令 $`x(s)`$ 为 $`\mu`$ 的非增分位函数，定义
```math
 y(s)=\frac{(x(s)-1)_+}{A-1},\qquad a=\frac1r\int_0^r y(s)\,ds .
```
因 $`A\ge H>1`$，有 $`0\le y\le1`$。在截去最高的 $`s`$ 比例后独立抽取，即各分位均在 $`[s,1]`$ 内均匀分布，记通过率为 $`P_s`$，平均超额为 $`I_s=\mathbb E_s(\sum W_i-k)_+`$。

如果原样本的最小分位是 $`t`$，则在该分位以外的各项均来自截短后的分布。它们逐点不大于原来的样本，所以条件失败率至少为
```math
 1-F(x(t))=f\,\frac{A^p-x(t)^p}{A^p-v}
 \ge f\,\frac{A-1}{A}(1-y(t)).
```
即使有原子也可按连续均匀分位排序。最小分位的密度为 $`k(1-t)^{k-1}`$，由此
```math
 P_s\ge1-\frac{f}{(1-s)^k}
    +\frac{k f}{(1-s)^k}\frac{A-1}{A}
       \int_0^s (1-t)^{k-1}(1-y(t))\,dt .
```
第一项和第二项乘 $`P_+/P`$ 再减去 $`w(s)`$，余量为
$`(1-P_+/P)[(1-s)^{-k}-1]`$。利用 $`(1-s)^{-k}-1\ge ks`$、$`(1-t)^{k-1}\ge(1-s)^k`$ 及 $`1-P_+/P+fP_+/P=f_*`$，得到
```math
 \frac{P_+}{P}P_s\ge w(s)+k f_*\frac{A-1}{A}
                  \int_0^s(1-y(t))\,dt . \tag{29}
```

截短积分的各个面给出 $`-[(1-s)I_s]'\ge k(x(s)-1)P_s`$，几乎处处成立。具体地，将一个坐标换为当前最大值 $`x(s)`$，平均超额至少为 $`I_s+(x(s)-1)P_s-I_s/k`$。乘以 $`k`$ 再减去 $`(k-1)I_s`$ 正是对截短积分求导后的下界。积至 $`\min(r,\Pr(W>1))`$，保留 $`I_s\ge0`$，即有
```math
 \frac{P_+I_0}{kP}\ge(A-1)\int_0^r y(s)\frac{P_+}{P}P_s\,ds .
```
由于 $`-w'\ge kf_*`$，分离积分均值可得
```math
 \int_0^r y(s)w(s)\,ds-cra
 =\frac1r\int_{0<t<s<r}(y(t)-y(s))(w(t)-w(s))\,dt\,ds
 \ge\frac{k f_*}{2}\int_{0<t<s<r}(y(t)-y(s))\,dt\,ds .
```
末步用了相同二重积分在 $`w(s)=-s`$ 时的恒等式。将此式与 (29) 合并，利用
```math
 \int_{0<t<s<r}[y(t)-y(s)+2y(s)(1-y(t))]\,dt\,ds=r^2 a(1-a)
```
就有
```math
 \frac{P_+I_0}{kP}\ge cr(A-1)[a+\kappa a(1-a)],\qquad
 \kappa=\frac{M f_*}{2c}\frac{A-1}{A}<1 . \tag{30}
```
最后用 $`w(s)\ge kf_*(r-s)`$ 得 $`c\ge M f_*/2`$。

### 7.2　与同样的两个矩相配的低点

沿用[幂次稿第 11.1 节](power_tail.md)的构造。取唯一 $`0<u<1`$，使支撑于 $`u,A`$ 的二点分布也满足两矩等式 (3)，其高点概率记为 $`s`$。此后 $`s`$ 不再作分位截断参数。有
```math
 \frac1v=\frac{(A-1)u^{-q}+(1-u)A^{-q}}{A-u},\qquad
 s=\frac{v(1-u)}{(A-u)A^q},\qquad
 u\ge\ell,\quad s\le r .
```
第一式右端是严格凸函数 $`x^{-q}`$ 的割线在 $`1`$ 处的值，随 $`u`$ 严格下降，随 $`A`$ 严格上升。由 $`A=H`$ 时 $`u=\ell,\ s=r`$ 即有后两个比较，$`A>H`$ 时均严格。

定义
```math
 \begin{aligned}
 D_u(x)&=x^p-\frac pq u x^q+\frac1q u^p,\qquad
 d(x)=D_u(x)/D_u(A),\\
 I&=\frac{\mathbb E[(W-1)_+d(W)]}{r(A-1)} .
 \end{aligned}
```
函数 $`D_u`$ 在 $`u`$ 取最小值零，之后严格递增。由相同的矩，$`\mathbb E d(W)=s`$。在 $`x>1`$ 时 $`d(x)\le1`$，所以 $`0\le I\le a`$。这是用 $`d(W)\mathbf1_{\{W>1\}}`$ 作权时，质量至多为 $`r`$ 的非增分位积分比较。

另一方面，令
```math
 \bar\beta=\frac{f_*}{A^p-v},\qquad U(x)=P_++\bar\beta(x^p-v).
```
由 (3)、$`\beta/P\le\bar\beta/P_+`$ 及 $`\operatorname{Cov}(W,W^p)\ge0`$，
```math
 \mathbb E[(W-1)U(W)]\ge\frac{P_+I_0}{kP}
 \ge cr(A-1)[I+\kappa I(1-I)] . \tag{31}
```
第一步用 $`I_0/k=\mathbb E[(W-1)F(W)]`$，末步用 (30) 及 $`x+\kappa x(1-x)`$ 在 $`[0,1]`$ 上递增。

## 8　割线余项可以有错号

写 $`L=(A/u)^q,\ \gamma=p/q`$，
```math
 c_0=1-U(u)L,\qquad
 C_0=\frac{c_0-\bar\beta D_u(A)}c .
```
先说明 $`c_0\le c`$。由 $`U(u)=(P_+-s)/(1-s)`$ 及配矩公式，
```math
 U(u)L=P_+ A^q/v+(P_+ A^q/v-1)\frac{1-u}{A-1}.
```
在 $`A=H`$ 时等于 $`1-c`$。当 $`P_+ A^q/v<1`$ 时右端随 $`A`$ 严格递增，因为 $`u`$ 也递增。当 $`P_+ A^q/v\ge1`$ 时它至少为 $`1`$。因此比较成立。

### 8.1　一个适用于 $`0<q\le1`$ 的逐点界

令
```math
 B(x)=x^p-u^p-\frac{A^p-u^p}{A^q-u^q}(x^q-u^q),
 \qquad \Psi(x)=(u-x)B(x).
```
则
```math
 0\le\Psi(x)\le(A-x)D_u(x)\qquad(0\le x\le A). \tag{32}
```
第一式由 $`x^p`$ 关于 $`x^q`$ 的严格凸性得出。为证第二式，注意
```math
 \frac{D_u(x)}{(x-u)(x^q-u^q)}
 =\frac pq\frac{\int_0^1 t[u+t(x-u)]^{q-1}\,dt}
                     {\int_0^1 [u+t(x-u)]^{q-1}\,dt}
```
按连续性处理端点。随 $`x`$ 增大，右端不增，因为新权与旧权之比关于 $`t`$ 非增。故该比值至少为 $`x=A`$ 时的值。移项即得
```math
 \Psi(x)=\frac{D_u(A)}{A^q-u^q}(x-u)(x^q-u^q)-(x-u)D_u(x)
 \le(A-x)D_u(x).
```

由两点取值和首项系数，有恒等式
```math
 U(x)-U(u)x^q/u^q=c_0d(x)-\frac{c C_0}{D_u(A)}B(x).
```
乘以 $`W-1`$ 取期望，使用 (3) 和 $`\mathbb E B(W)=0`$，得
```math
 \mathbb E[(W-1)U(W)]=c_0\mathbb E[(W-1)d(W)]
                  +\frac{c C_0}{D_u(A)}\mathbb E\Psi(W).
```
若 $`c_0<0`$，可将右端的 $`c_0`$ 增到零，同时按定义更新右端的 $`C_0`$，使之仍为负。这样只会放宽上界，因为 $`c_0`$ 每增加一单位，右端增加
```math
 \frac{\mathbb E[(W-1)(W^q-u^q)]}{A^q-u^q}
   =\frac{u^q(1-\mathbb EW)}{A^q-u^q}>0 .
```
若 $`C_0\le0`$，因此直接有 $`\mathbb E[(W-1)U(W)]\le cr(A-1)I`$。若 $`C_0>0`$，则 $`c C_0<c_0\le c`$，用 (32) 及
$`A-x=(A-1)-(x-1)_++(1-x)_+`$。含 $`(1-x)_+`$ 的净系数为负，故
```math
 \mathbb E[(W-1)U(W)]\le cr(A-1)[I+C_0(s/r-I)] .
```
与 (31) 合并，得到
```math
 \kappa I(1-I)\le (C_0)_+(1-I). \tag{33}
```

若 $`I=1`$，则 $`s=r`$ 且 $`d(W)`$ 的全部正质量都在 $`W=A`$，所以 $`A=H`$ 并且恰为一次命中。若 $`I=0`$，则 $`W\le1`$，由 (3) 只能取 $`0,1`$。但团在零点的接触斜率为 $`P/v`$，大于 $`\bar\beta`$，因为
```math
 \bar\beta\le \frac{1-P_+}{H^p-v}<P_+/v .
```
第二个严格不等号即 $`P_+/v^k`$ 在交点及低预算侧对 $`v`$ 的导数严格为负，见[幂次稿第 3.1 节](power_tail.md)。这和 $`A\ge H`$ 矛盾。所以只须排除
```math
 0<I<1,\qquad 0<\kappa I\le C_0 . \tag{34}
```

### 8.2　一个只含候选参数的上界

记 $`G=(1-r)^{k-1}`$。利用 $`A^p-v=(1-s)(A^p-u^p)`$，可化为
```math
 C_0=\frac1c\left[
 \frac{f_*}{1-s}\frac{\gamma(L-1)}{L^\gamma-1}
   -\left(1-\frac{f_*}{1-s}\right)(L-1)\right].
```
这里 $`L\ge A^q/v\ge H^q/v=1/M`$。因 $`(L-1)/(L^\gamma-1)`$ 递减，并且 $`s\le r`$，得到
```math
 C_0\le\widehat C:=
 \frac{1-M}{cM}
  \left[G\left(1+\frac{(1+q)M}{q(M^{-1/q}-M)}\right)-1\right].
 \tag{35}
```
第 10 节将用初等比较证明，在 $`P_+\ge v^k`$ 的参数域内，
```math
 \boxed{\displaystyle
 \widehat C>0\ \Longrightarrow\
 M\ge0.86,\quad k\ge20,\quad H\ge12,\quad
 (1+q)M\le1,\quad \widehat C\le0.024 .} \tag{36}
```

## 9　支撑端点很高时，平均缺口不能太小

在 (34) 和 (36) 的条件下，写 $`m=\mathbb EW,\ \Delta=k(1-m)`$。先证
```math
 m\ge u+v(1-u)/A^q,\qquad \Delta/A\le1-M . \tag{37}
```
第一式右端是配矩二点分布的均值。若 $`q=1`$，两边相等。若 $`q<1`$，用 $`y=x^q`$ 作坐标，比较 $`\phi(y)=y^{1/q}`$ 与 $`B_1(y)=y^{p/q}`$。两者二阶导数之比严格递减。在 $`u^q`$ 处各自减去切线后，两个余项之比仍递减。确实先将二阶导数之比按 $`B_1''`$ 加权积分，再将一阶差之比按一阶差的绝对值加权积分，两次都保留单调性。所以在 $`y\le A^q`$ 上，余项之比至少为 $`A^q`$ 处的值。对 (3) 取期望，与 $`u,A`$ 上配矩分布比较，即得第一式。于是
```math
 \frac{\Delta}{A}\le \frac{k(1-u)}A(1-v/A^q)
 \le \frac HA[1-M(H/A)^q]\le 1-M .
```
中间一步用 $`k(1-u)\le k(1-\ell)=H-\ell`$。末步因 $`(1+q)M\le1`$，函数 $`x(1-M x^q)`$ 在 $`[0,1]`$ 递增。

### 9.1　对整条接触上界积分

仍用第 4.1 节的 $`Q(x)=\mathbb E(k-x-\sum_{i=2}^kW_i)_+`$。由失败时的边缘密度与 Jensen 不等式，
```math
 f\left(\Delta+\frac{k\operatorname{Cov}(W,W^p)}{A^p-v}\right)
 =\mathbb E Q(W)\ge Q(m)
 \ge\frac f{A^p-v}\int_m^A(A^p-x^p)\,dx .
```
末步将 $`1-F(x)`$ 的下界积分，原子不影响结果。因此
```math
 k\operatorname{Cov}(W,W^p)\ge A^{p-1}(A-1)^2/2-A^p\Delta .
 \tag{38}
```
这里 $`m\le1`$，且 $`x^p\le A^{p-1}x`$ 在 $`[0,A]`$ 上成立。

相反，由 (37)、$`v\ge u^q`$，
```math
 \operatorname{Cov}(W,W^p)\le\mathbb E[(W-u)(W^p-u^p)]
 \le 2\mathbb E[\max(W,u)D_u(W)].
```
第二步在 $`x\ge u`$ 时用
```math
 D_u(x)=\int_u^x\frac{t-u}{t}\,d(t^p)
 \ge\frac{x-u}{2x}(x^p-u^p)
```
因为 $`p t^{p-1}`$ 递增。在 $`x\le u`$ 时用
```math
 D_u(x)=p\int_x^u(u-t)t^{q-1}\,dt
 \ge \frac{p(u-x)}2\int_x^u t^{q-1}dt
 \ge\frac{u-x}{2u}(u^p-x^p)
```
因为 $`t^{q-1}`$ 非增。故
```math
 k\operatorname{Cov}(W,W^p)
 \le 2kD_u(A)[s+r(A-1)I]\le2M A^p[1+(A-1)I].
 \tag{39}
```
这里用 $`D_u(A)\le A^p`$。合并 (37) 至 (39)，置 $`x=1-1/A`$，得到
```math
 I\ge \frac{x^2/2-(1-M)}{2Mx}-\frac1{A-1}>0.086 .
```
下界对 $`A,M`$ 递增，代入 $`12,0.86`$ 即可。又 $`c\le M/2`$，这是将定义中的 $`(1-r)^i`$ 以下界 $`1-ir`$ 代替。由 $`G\ge e^{-M}`$ 和 $`k\ge20`$ 得
```math
 \kappa\ge f_*(1-1/A)\ge e^{-1}\frac{19}{20}\frac{11}{12}>0.32 .
```
故 $`\kappa I>0.0275>0.024`$，与 (34) 至 (36) 矛盾。这给出所需的 (28)。

### 9.2　低预算一侧的传播与幂次方向的极值

由 (28)，第 1 节列出的内部反例对整个 $`1<p\le2`$ 都不可能存在。所以定理二的交点归约成立。还可以直接接入[幂次稿第 12.2 节](power_tail.md)的幂次变分。若 $`1<p<2`$ 内某处有更大值或额外等号，则存在某个 $`k`$、某个 $`1<p<2`$ 在交点处有额外极大者，满足该稿式 (35) 的全部条件。两边边界分别用本文的定理一与平方定理封住，故对固定 $`k`$ 取到最坏比值时幂次可以双向变动。该稿第 11.2 节关于对数矩的严格比较只用真实支撑小于 $`H`$，其余求导全部适用。

注意此处只须有 (28)，它没有预设 $`\beta/P\ge\beta_*/P_+`$。若要得到[幂次稿式 (35)](power_tail.md)中关于支撑上端的最后一个比较，直接由最坏点的斜率 $`h=\eta/(\eta+\mathcal L)`$ 及 $`P\ge P_*`$ 推出即可，其中 $`\mathcal L=\mathbb E W^p\log W/v`$。

## 10　候选参数的有理数核验

这里验证 (36)。写 $`t=1/k,\ E=-\log P_+,\ x=-\log M,\ J=\log[(1-t M)/(1-t)]`$，以及
```math
 w(M,t)=-\log(1-tM)/t,\quad G=e^{-(1-t)w(M,t)},\quad
 E=-\log(1-e^{-w(M,t)}).
```
当 $`t=0`$ 时取连续延拓。$`w`$ 对两个自变量递增，$`G`$ 对 $`M`$ 递减、对 $`t`$ 递增。最后一条可用
$`(1-t)w=\int_0^M(1-t)/(1-ty)\,dy`$ 得出。

由 (2) 有 $`H^q=v/M,\ \ell^q=ve^{-J}`$，故
```math
 v^{-1/q}=t M^{-1/q}+(1-t)e^{-J/q}.
```
将 $`v^k\le P_+`$ 代入，得到必要条件
```math
 R:=q(e^{x/q}-1)
 \ \ge\ \frac q t(e^{tE/q}-1)
       +\frac{q(1-t)}t(1-e^{-J/q}).
 \tag{40}
```
特别地 $`R\ge E`$，又 $`H\ge1/(t+(1-t)e^{-x/q})`$。所以若 $`11q\le(1-12t)E`$，则
```math
 H\ge\frac{q+E}{q+tE}\ge12,\qquad e^{x/q}\ge12.
```
继而 $`q<x\le(1-M)/M`$。若 $`M\ge0.86`$，则 $`c\ge 1-(1-e^{-M})/M>0.32`$。事实上定义中的 $`(1-r)^i\le e^{-Mi/k}`$，而这些指数在 $`i=1,\ldots,k-1`$ 的均值不超过 $`\int_0^1 e^{-Mu}du`$。将 $`[0,1]`$ 等分为 $`k-1`$ 段，各段中点向 $`1/2`$ 收缩比例 $`(k-1)/k`$ 即为 $`i/k`$，由凸性可知。

在 $`M\le0.3`$ 时，因 $`\gamma\ge2`$，
```math
 \frac{\gamma}{M^{-\gamma}-1}\le\frac{2M^2}{1-M^2}\le\frac{2M}3,\qquad
 G\le e^{-2M/3} .
```
故 $`\widehat C\le0`$。余下只须检查
$`0.3\le M\le1,\ 0<t\le1/3,\ 0<q\le1`$。

### 10.1　矩形上的三个退出条件

用 $`[m,n]\times[t,T]\times[q,Q]`$ 表示三个参数区间。以下程序的 $`G`$ 取左上角 $`(m,T)`$ 的上界，$`E`$ 取 $`(n,T)`$ 的下界，$`X,Y`$ 分别为 $`-\log m,-\log n`$ 的上、下界。$`J`$ 取 $`(n,T)`$ 处的下界。式 (40) 第一项随 $`t,E`$ 递增、随 $`q`$ 递减。第二项随 $`q`$ 和 $`1-M`$ 递增，随 $`t`$ 递减。末一条令 $`a=(1-t)/t`$，把它写成
```math
 qa\left[1-(1+(1-M)/a)^{-1/q}\right],
```
用方括号关于 $`(1-M)/a`$ 的凹性即可。因此程序中 $`B`$ 是 (40) 右端的下界，$`R`$ 本身对 $`x`$ 递增、对 $`q`$ 递减。

1. 若 $`B`$ 大于 $`R`$ 的上界，即排除该矩形。
2. 用 (40) 和 $`R\ge Q(e^{Y/Q}-1)`$ 的较大者作 $`R`$ 的下界，计算 (35) 方括号的上界。它非正时结束。
3. 否则，只要已得到 $`M\ge0.86,\ k\ge20,\ 11q\le(1-12t)E`$，就可按上述估计使用 $`c>0.32`$，直接验证 $`\widehat C\le0.024`$。

程序全用有理数。函数 `logneg` 用 $`2\operatorname{arctanh}((1-x)/(1+x))`$ 的正项级数和几何尾项。`exphi` 用 $`e^x`$ 的前 $`32`$ 阶，最后一项加倍足以覆盖 $`0\le x\le5`$ 的剩余项。`L` 是 $`(e^x-1)/x`$ 的正项截断下界。调用 `lo` 和 `hi` 只向外取整。三种情形的最终矩形数分别为 $`1079,1432,32`$，最大分割深度为 $`26`$。

```python
from fractions import Fraction as F
from functools import lru_cache

def lo(x):
    return F((10**14*x)//1,10**14)

def hi(x):
    return -lo(-x)

@lru_cache(None)
def logneg(x):
    assert F(1,4) <= x <= 1
    z = (1-x)/(1+x)
    s = 2*sum(z**(2*i+1)/(2*i+1) for i in range(26))
    return lo(s), hi(s + 2*z**53/(53*(1-z*z)))

def exphi(x):
    assert 0 <= x <= 5
    s = 2
    for i in range(32,0,-1):
        s = 1 + s*x/i
    return hi(s)

def L(x):
    v = 1
    for i in range(8,1,-1):
        v = 1 + x*v/i
    return lo(v)

@lru_cache(None)
def w(m,t):
    a,b = logneg(1-t*m)
    return lo(a/t), hi(b/t)

def check(m,n,t,T,q,Q):
    G = hi(1/(1+(1-T)*w(m,T)[0]*L((1-T)*w(m,T)[0])))
    E = logneg(hi(1-1/exphi(w(n,T)[1])))[0]
    X = logneg(m)[1]
    Y = logneg(n)[0]
    J = logneg((1-T)/(1-n*T))[0]
    B = E*L(t*E/Q)
    if q:
        B += q*(1-T)/T*(1-1/(1+J/q*L(J/q)))
        if X <= 5*q and B > q*(exphi(X/q)-1):
            return 1
    C = G*(1+(1+Q)*n/(q*(1-n)+max(B,Y*L(Y/Q))))-1
    if C <= 0:
        return 2
    if (m >= F(86,100) and T <= F(1,20) and 11*Q <= (1-12*T)*E
        and C*(1-m) <= F(24,1000)*m*F(32,100)):
        return 3
    return 0

stack = [([F(3,10),F(1),F(0),F(1,3),F(0),F(1)],0)]
counts = [0]*4
depth = 0
while stack:
    box, d = stack.pop()
    i = check(*box)
    if i:
        counts[i] += 1
        depth = max(depth,d)
        continue
    assert d < 32, box
    j = max((0,2,4),key=lambda j: box[j+1]-box[j])
    a,b = box.copy(),box.copy()
    a[j+1] = b[j] = (box[j]+box[j+1])/2
    stack.extend([(a,d+1),(b,d+1)])
print(counts,depth)
```
