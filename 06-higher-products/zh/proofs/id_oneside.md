# 单向负跳的泊松尾界与混合跳跃的交点判据

[临界函数的来历](dense_edge.md) · [两个候选的相交位置](star_scale.md) · [单向正跳的精确尾界](id_single.md)

设 $`X`$ 均值为零、方差为 1、分布无穷可分。允许有高斯部分。按[临界函数](dense_edge.md)式 (5)，对 $`C=2d>0`$ 有
```math
 W_1(d)=\sup_X\Pr(X\ge\sqrt C).
```
事实上把 $`Y`$ 写成 $`-\sigma X`$，再对 $`\sigma>0`$ 最小化 $`d/\sigma+\sigma/2`$ 即得。两个最简单的下界是
```math
 B_-(C)=e^{-C},\qquad B_+(C)=1-e^{-M(C)},\qquad
 M(C)=\frac{2}{2+C+\sqrt{C^2+4C}} .
```
前者让负跳一次都不发生，后者让正跳至少发生一次。两者在 $`C_*=1.2259690\ldots`$ 相交。

**定理一。** 若 $`X`$ 没有正跳，则
```math
 \boxed{\displaystyle
 \Pr(X\ge\sqrt C)\le
 \begin{cases}
 e^{-C}, &0<C\le C_0,\\[2pt]
 e^{-(C+C_0)/2}, & C\ge C_0,
 \end{cases}
 \qquad C_0=\frac{123}{100}.}
 \tag{1}
```
第一行对每个 $`C`$ 都是精确最大值，取 $`X=(C-\operatorname{Pois}(C))/\sqrt C`$ 即达。第二行严格低于 $`B_+(C)`$。因此单用负跳无法超过这两条曲线的较大者。这里 $`1.23`$ 是为覆盖交点而选的有理常数，没有声称它是负跳自身第一次换形的位置。

以下先只考虑有限复合泊松，记
```math
 S=\sum_i a_i N_i,\qquad a_i>0,\qquad
 N_i\sim\operatorname{Pois}(\lambda_i)\text{ 独立},\quad
 m=\sum_i\lambda_i a_i,\quad V=\sum_i\lambda_i a_i^2>0 .
```
要估计的是 $`X=(m-S)/\sqrt V`$ 的右尾。整个证明允许不同跳幅，个数不设上限。

## 1　全部参数只需验证一点

令 $`P(C)`$ 是有限复合泊松中 $`\Pr(S\le m-\sqrt{CV})`$ 的上确界。对 $`0<C<D`$，有双侧比较
```math
 \boxed{\qquad e^{-(D-C)}P(C)\le P(D)\le e^{-(D-C)/2}P(C).\qquad}
 \tag{2}
```

**左边。** 令 $`s=m-\sqrt{CV}`$。把 $`a_i,s`$ 同时缩放，使 $`m-s=V=C`$。再加一个单位跳，强度为 $`D-C`$。新的 $`m-s=V=D`$，不发生新跳时原来通过的样本全部保留。

**右边。** 从 $`s=m-\sqrt{DV}\ge0`$ 出发，令强度变为 $`\lambda_i(u)=\lambda_i e^{-u a_i}`$，保持 $`s`$ 不变。记 $`p(u)=\Pr_u(S\le s)`$、$`D(u)=(m(u)-s)^2/V(u)`$。当 $`m(u)>s`$ 时
```math
 \begin{aligned}
 (\log p)'&=m(u)-\mathbb E_u(S\mid S\le s)\ge m(u)-s,\\
 D'&=-2(m(u)-s)+
 \frac{(m(u)-s)^2}{V(u)^2}\sum_i\lambda_i(u)a_i^3\ge-2(m(u)-s).
 \end{aligned}
```
第一式直接对各计数的概率求导。因此 $`\log p+D/2`$ 非减。沿此路径总能遇到 $`D(u)=C`$。若 $`s>0`$，只须走到 $`m(u)=s`$ 以前。若 $`s=0`$，有 $`D(u)\le\sum_i\lambda_i(u)\to0`$。这给出 (2)。若 $`s<0`$，原概率就是零。

由 (2)，只须证明 $`P(C_0)\le e^{-C_0}`$。以下第 2 至 5 节恒取 $`C=C_0`$。

## 2　极大化序列和条件余量

把问题等价地写成
```math
 s=m-(V+C)/2,\qquad p=\Pr(R\ge0),\qquad R=s-S .
 \tag{3}
```
由算术几何平均，(3) 的分数不高于相同跳幅的原分数。反之每个原构造都能如第 1 节一样缩放至 $`V=C`$。故 (3) 的上确界仍为 $`P(C)`$。

反设 $`P(C)>e^{-C}`$，取趋于上确界的序列。把超过 1 的跳幅都改成 1，$`S`$ 只减不增，且
```math
 2s+C=\sum_i\lambda_i b(a_i),\qquad b(a)=2a-a^2
```
只增不减。对每一张有限跳幅表补入 1，允许强度为零，在表内最大化 (3)。这样的最大值存在。事实上均值、方差给出 $`p\le 4V/(4V+(V+C)^2)`$，故只须看 $`V`$ 的一个紧区间，固定有限表上的强度也就有界。对每组固定计数，事件条件为闭不等式，泊松尾部一致趋零，故目标上半连续。此后只取这些表内最优者，仍有 $`p\to P(C)`$。

沿此序列
```math
 V\to C .
 \tag{4}
```
因为 (3) 实际使用的标准化距离平方为 $`D=(V+C)^2/(4V)=C+(V-C)^2/(4V)`$，由 (2)，$`p\le P(C)e^{-(D-C)/2}`$。

记 $`\mathbb E_*,\Pr_*`$ 为给定 $`R\ge0`$ 的条件期望和概率。固定 $`s`$，对强度求导有
```math
 \partial_{\lambda_i}\log p=\Pr_*(R\ge a_i)-1 .
```
在约束 $`\sum\lambda_i b(a_i)=2s+C`$ 下，正强度之间能双向移动，零强度只能向上移动。因此有 $`0\le\gamma\le1`$，使每个正强度跳幅都满足
```math
 \Pr_*(R\ge a_i)=1-\gamma b(a_i).
 \tag{5}
```
具体地，各个正强度的 $`(1-\Pr_*(R\ge a_i))/b(a_i)`$ 相等，零强度时该比值至少为这个公共值。用表内的 1 即得 $`\gamma\le1`$。

令
```math
 w_i=\lambda_i a_i^2/V,\qquad
 t=\sum_i w_i a_i,\qquad e=1-t,\qquad \delta=1-\gamma .
```
这里 $`e`$ 只表示平均跳幅与 1 的差，自然指数写作 $`\exp`$ 或 $`e^{(\cdot)}`$。由泊松移位恒等式 $`\mathbb E_*N_i=\lambda_i\Pr_*(R\ge a_i)`$，得到
```math
 \mathbb E_* R=\gamma V(2-t)-(V+C)/2.
 \tag{6}
```
抽取子列，使 $`t,e,\delta`$ 都有极限，以下用 $`t_\infty,e_\infty,\delta_\infty`$ 表示。于是
```math
 \mathbb E_*R\longrightarrow C\,[e_\infty-\delta_\infty(1+e_\infty)]\ge0.
 \tag{7}
```
这会把剩余预算的均值与尾部概率联系起来。

## 3　傅里叶上界排除小跳占优

这一节证明在反设下必有
```math
 t_\infty>0.61,\qquad
 \max_{\lambda_i>0}a_i>0.77\quad\text{最终成立}.
 \tag{8}
```
固定 $`\theta=8/5`$，取特征函数为 $`\exp(-\theta|u|)`$ 的柯西变量 $`T`$，密度为 $`\theta/(\pi(\theta^2+y^2))`$。于是
```math
 \begin{aligned}
 p
 &\le \mathbb E \exp(\theta R-\theta |R|)\\
 &\le \mathbb E_T\left|\mathbb E \exp((\theta+\mathrm iT)R)\right|\\
 &=\exp(-\theta(V+C)/2)\,
 \mathbb E_T\exp\left(V\sum_i w_i f_T(a_i)\right),\\
 f_y(x)&=\frac{e^{-\theta x}\cos(yx)+\theta x-1}{x^2}.
 \end{aligned}
```
对方差权重 $`w_i`$ 使用凸性，再用 (4)，便得
```math
 e^C p\le \sum_i w_i F(a_i)+o(1),\qquad
 F(x)=\mathbb E_T\exp\big(C[1-\theta+ f_T(x)]\big).
 \tag{9}
```
误差一致，因为 $`f_y(x)\le\theta^2/2`$，在 $`V`$ 接近 $`C`$ 时 $`|u|e^{Vu}`$ 对 $`u\le\theta^2/2`$ 一致有界。

下面是仅含一个实变量的数值引理。第 5 节给出使用有理数的可复核证明。
```math
 \begin{aligned}
 F(x)&\le 1+0.18(x-0.61) &&(0<x\le1),\\
 F(x)&\le 1 &&(0<x\le0.77).
 \end{aligned}
 \tag{10}
```
把 (10) 代入 (9)，因 $`e^C P(C)>1`$，得到 (8)。

## 4　删除大跳后，再用一次指数矩

现在改用 $`\rho=5/2`$，令 $`J(u)=\exp(\rho u)-1-\rho u`$。取
```math
 b=0.883,\qquad \mathcal B=\{i:a_i\ge b,\ \lambda_i>0\},\qquad
 K=\sum_{i\in\mathcal B}N_i .
```
我们从两侧估计
```math
 L=\mathbb E[\exp(\rho R)\mathbf1_{\{K=0\}}].
```

**上界。** 直接使用泊松矩母函数，得到
```math
 \begin{aligned}
 \log(e^C L)
 &=(1-\rho/2)(C-V)+V\sum_i w_i \phi(a_i),\\
 \phi(x)&=1-\rho+
   \frac{\mathbf1_{\{x<b\}}e^{-\rho x}+\rho x-1}{x^2}.
 \end{aligned}
```
对 $`0<x\le1`$，有
```math
 \phi(x)\le \frac{13}{8}(1-x) .
 \tag{11}
```
在 $`x<b`$，分式等于 $`\int_0^\rho(\rho-u)e^{-ux}\,du`$，所以只须检验凸函数与直线的两个端点。零点恰好相等，在 $`b`$ 的左极限比值 $`\phi(b-)/(1-b)<1.622`$。在 $`x\ge b`$，直接分解为 $`(1-x)((\rho-1)x-1)/x^2`$ 即得。因此
```math
 \limsup e^C L\le\exp\left(\frac{13}8 C e_\infty\right).
 \tag{12}
```

**下界。** 删除含大跳的成功样本，用其大跳个数 $`K`$ 作上界。每一个被计入的跳都可以通过泊松移位还原。因此
```math
 \frac Lp\ \ge\
 \mathbb E_* e^{\rho R}
 -\sum_{i\in\mathcal B}\lambda_i
          \mathbb E_*[e^{\rho(R-a_i)}\mathbf1_{\{R\ge a_i\}}].
```
对 $`R\ge a>0`$，有 $`e^{\rho(R-a)}\le J(R)/J(a)`$，因为 $`J(u)e^{-\rho u}`$ 在正半轴上递增。于是
```math
 \frac Lp\ge 1+\rho\mathbb E_*R+
 \left(1-\sum_{i\in\mathcal B}\frac{\lambda_i}{J(a_i)}\right)
 \mathbb E_*J(R).
 \tag{13}
```

最后一项足以抵消 (7) 中与 $`\delta_\infty`$ 有关的负项。为此只须用 (5) 在一个跳幅处的值。分两种情况，必要时再取子列。

* 若 $`\mathcal B`$ 非空，则 $`\mathbb E_*J(R)\ge\delta J(b)`$，而括号至少为 $`1-V/(b^2 J(b))`$，最终为正。因此最后一项的下极限至少为
```math
 \delta_\infty[J(b)-C/b^2]>4.30\delta_\infty
```
在 $`\delta_\infty>0`$ 时成立，为零时取非严格下界。
* 若 $`\mathcal B`$ 为空，选取最大正强度跳幅，抽子列使它趋于 $`a\in[0.77,b]`$。由 (5)，最后一项的下极限至少为
```math
 J(a)[\delta_\infty+(1-\delta_\infty)(1-a)^2]
 \ \ge\ \delta_\infty J(a)\left[1+\frac{(1-a)^2}{0.39}\right]
 \ \ge\ 4.46\delta_\infty .
```
第一步用 (7)、(8) 给出的 $`\delta_\infty\le0.39(1-\delta_\infty)`$。方括号乘 $`J(a)`$ 在该区间递增，因为 $`J'/J>\rho`$，而方括号的对数导数绝对值至多是 $`1/\sqrt{0.39}<\rho`$。代入左端点便得最后一式。

由于 $`\rho C(1+e_\infty)\le 2.5\cdot1.23\cdot1.39<4.28`$，(7)、(13) 给出
```math
 \liminf L/p\ge1+\rho C e_\infty .
 \tag{14}
```
然而 $`0\le e_\infty\le0.39`$，在这个区间
```math
 \exp(13 C e_\infty/8)\le 1+\rho C e_\infty .
```
再一次只要检验两个端点，在右端 $`2.181<2.199`$ 就足够。结合 (12)、(14) 得 $`e^C P(C)\le1`$，矛盾。这里的几处小数不等式均可将 $`\exp(x)`$ 夹在第 5 节的 $`\mathrm{lo}(x),\mathrm{hi}(x)`$ 之间复算。至此，有限复合泊松只剩 (10) 的数值引理。

## 5　数值引理的有理数证书

本节只证 (10)。全部网格都在一个变量 $`x`$ 上。

**靠近零。** 令 $`0<x\le1/50`$。在 $`|y|\le5`$，
```math
 \frac{C e^{-\theta x}}{x^2}(1-\cos(yx))
 \ \ge\ \tfrac12 C(1-\theta/50)(1-25/(12\cdot50^2))y^2
 \ >\ 0.59 y^2
```
在 $`y=0`$ 时末步取等号。对 $`5\le|y|\le50\pi`$，用余弦在 $`[0,\pi]`$ 的单调性，得到下界 $`0.59\cdot25`$。柯西变量的剩余尾部至多为 $`\theta/(25\pi^2)`$。所以
```math
 F(x)\le \exp(0.68 C)\left[
 \frac{2\theta}\pi\int_0^5\frac{\exp(-0.59y^2)}{\theta^2+y^2}\,dy
 +\exp(-0.59\cdot25)+\frac\theta{25\pi^2}\right]<0.89 .
```
积分用步长 $`1/100`$ 的左端矩形和上界即可。

**其余区间。** 若 $`Z_1,Z_2`$ 独立、均为参数 $`u`$ 的泊松变量，特征函数直接给出
```math
 \begin{aligned}
 F(x)&=\exp(A(x))\, \mathbb E z(x)^{|Z_1-Z_2|},\\
 A(x)&=C\left[1-\theta+\frac{e^{-\theta x}+\theta x-1}{x^2}\right],\\
 z(x)&=e^{-\theta x},\qquad u(x)=C e^{-\theta x}/(2x^2).
 \end{aligned}
 \tag{15}
```
事实上对 $`T`$ 先取期望即得 $`z(x)^{|Z_1-Z_2|}`$。$`A,z,u`$ 均随 $`x`$ 递减，$`A`$ 可用 (11) 的积分表示验证。在 $`0<z<1`$ 固定时，$`\mathbb E z^{|Z_1-Z_2|}`$ 随 $`u`$ 递减。取 $`z=e^{-b}`$，用尺度为 $`b`$ 的柯西变量 $`Y`$，该期望等于 $`\mathbb E\exp[-2u(1-\cos Y)]`$，立即可见。因此在每个小区间 $`[a,b]`$ 上，取 $`A(a),z(a)`$ 的上界和 $`u(b)`$ 的下界，就给出整个区间的上界。

为便于复核，下面的程序只用整数与分数。$`\mathrm{lo}(x)`$ 为指数级数前 22 项，$`0\le x\le3`$ 时，首个遗漏项的两倍足以界住余项。令 $`d_j=u^j/j!`$，(15) 的期望等于
```math
 \frac{\sum_j d_j(d_j+2V_j)}{(\sum_j d_j)^2},
 \qquad V_0=0,\quad V_j=z(d_{j-1}+V_{j-1}).
```
分子各量乘相应的 $`D=10^{22}`$ 次幂后向上取整，分母向下取整。若截到 $`n`$ 且 $`2u\le n+1`$，则 $`\sum_{j>n}d_j\le d_n`$，遗漏的分子至多为 $`d_n^2+2d_n(d_n+V_n)`$，代码中用更松的上界。每格验证 (10) 中两个适用的上界，右端一律按格子左端计算。

```python
from fractions import Fraction as Q
from math import factorial
theta=Q(8,5)
C=Q(123,100)
def lo(x):
    assert x>=0
    return sum((x**j/factorial(j) for j in range(22)),Q(0))
def hi(x):
    assert 0<=x<=3
    return lo(x)+2*x**22/factorial(22)
S=Q(0)
for j in range(500):
    t=Q(j,100)
    S+=1/((theta**2+t*t)*lo(Q(59,100)*t*t))
pi=Q(314,100)
B=(2*theta/pi*S/100 + 1/lo(Q(59,4))+theta/25/pi**2)
assert hi(Q(68,100)*C)*B<Q(89,100)
print(float(hi(Q(68,100)*C)*B))
D=10**22
def ceil(x):
    return -((-x.numerator)//x.denominator)
def interval(a,b):
    z=1/lo(theta*a)
    w=ceil(D*z)
    s=int(D*C/(2*b*b*hi(theta*b)))
    e=D
    T=D
    U=D**2
    V=0
    for j in range(1,2*s//D+45):
        V=(w*(e+V)+D-1)//D
        e=(s*e+j*D-1)//(j*D)
        U+=e*(e+2*V)
    n=j
    assert 2*s<=(n+1)*D
    U+=4*e*(3*e+V)
    e=D
    for j in range(1,n+1):
        e=(s*e)//(j*D)
        T+=e
    A=C*(1-theta+(theta*a-1+z)/a**2)
    return hi(A)*Q(U,T*T)
t=20000
q=0
gap=1
while t<10**6:
    k=min(10**6,t+min(600,t//200))
    if t<770000:k=min(k,770000)
    a,b=Q(t,10**6),Q(k,10**6)
    J=interval(a,b)
    bound=1+Q(18,100)*(a-Q(61,100))
    if b<=Q(77,100):bound=min(bound,1)
    assert J<bound,(t,float(J),float(bound))
    gap=min(gap,bound-J)
    t=k
    q+=1
print(q,float(gap))
```

运行结果为起始段上界约 $`0.8792030906`$，随后检查 $`1828`$ 个闭区间，最小剩余量大于 $`0.00256`$。显示结果最后才转为浮点数，断言全部在有理数上比较。

## 6　任意强度、高斯部分与另一条候选

对有限方差、没有正跳的无穷可分变量，使用[临界函数稿](dense_edge.md)式 (20) 的方差测度表示。在负半轴和零点上把有限方差测度用有限个严格负的原子逼近，保持总方差为 1。零点的原子对应高斯部分，也用趋于零的负跳替代。特征指数中的核在零点连续，故得到中心化有限复合泊松变量 $`X_j`$ 弱收敛至 $`X`$。任取 $`0<C'<C`$，
```math
 \Pr(X\ge\sqrt C)\le\Pr(X>\sqrt{C'})
 \le\liminf_j\Pr(X_j>\sqrt{C'}).
```
先用有限情形的 (1)，再令 $`C'\uparrow C`$，便得包括门槛原子在内的上界。

最后验证 (1) 第二行小于 $`B_+(C)`$。由 $`C=(1-M)^2/M`$，有
```math
 -\frac{d}{dC}\log B_+(C)=\frac{M^2}{(1-M^2)(e^M-1)}
 \le\frac M{1-M^2}<\frac12
 \qquad(C\ge1.23),
```
这里 $`M\le M(1.23)<0.35`$。在 $`1.23`$ 处，$`M(1.23)>0.346`$ 且 $`1-e^{-0.346}>e^{-1.23}`$。由导数比较，第二行在整段严格更小。定理一证毕。

---

## 7　两条候选相交时，允许正负跳同时出现

前六节是负跳的完整比较。下文借用同一组估计，处理交点 $`C=C_*`$ 上一般极值的一个乘子区间。另一段乘子的证明见[超额矩估计](id_tensor.md)。

采用[跳幅接触条件](id_variation.md)的尺度。令中心化无穷可分随机量 $`S_0`$ 有方差 $`C`$，记
```math
 R=S_0-C,\qquad p=\Pr(R\ge0),\qquad
 G(u)=\frac{\Pr(R\ge-u)}p .
```
若为全局极值，则可取此尺度，并且没有高斯部分。由该稿定理一、二，有 $`0<h\le1`$ 使
```math
 G(u)\le 1+h u(2+u),\qquad
 G(u)=1+h u(2+u)\quad(u\ne0\text{ 为跳跃支撑点}).
 \tag{16}
```
这里 $`h`$ 等于该稿的 $`\rho/(2p)`$，不要与第 4 节指数矩中的固定参数混同。

**定理二。** 设 $`C=C_*`$，$`p\ge e^{-C}`$，没有高斯部分，满足 (16)，并且 $`h\ge2/5`$。那么
```math
 R\ \stackrel{\rm law}{=}\ -\operatorname{Pois}(C),\qquad h=1,\qquad p=e^{-C}.
 \tag{17}
```
只须假设 (16) 及上述条件，无须二阶变分。实际上以下证明对所有 $`1.2259\le C\le1.226`$ 都适用。交点在这个区间内可直接用[交点方程](star_scale.md)检验。令 $`C(u)=(1-u)^2/u`$，在 $`u=0.347393,0.347396`$ 两点，$`1-\exp(-u)-\exp(-C(u))`$ 分别为正与负，且两点的 $`C(u)`$ 都在该区间内。

### 7.1　正跳和负跳分别给出的约束

用 $`A`$、$`B`$ 分别表示正跳的最大幅度、负跳的最大绝对值，某一方向没有跳时记为零。由 (16) 和 $`G`$ 的单调性，不可能有小于 $`-1`$ 的接触点，且
```math
 0\le B\le1,\qquad h A(2+A)\le e^C-1<2.408,\qquad A<1.65 .
 \tag{18}
```
支撑有界，故非零的端点都是接触点。

为方便使用前六节，设 $`x`$ 为实际跳幅的相反数，$`\Pi`$ 表示按这个方向记的跳跃测度。写
```math
 dw(x)=\frac{x^2}{C}\,d\Pi(x),\qquad t=\int x\,dw(x),\qquad
 -A\le x\le B.
```
$`w`$ 是概率测度。仍以 $`\mathbb E_*,\Pr_*`$ 表示给定 $`R\ge0`$。与式 (6) 同样的泊松移位给出
```math
 \boxed{\quad
 C[h(2-t)-1]=\mathbb E_*R
 \ \ge\ B[1-h B(2-B)]\ \ge\ B(1-h).
 \quad} \tag{19}
```
事实上，对所有 $`x`$ 的移位比是 $`\Pr(R\ge x)/p=G(-x)`$。故
```math
 \mathbb E_*R=-C+\int x[1-G(-x)]\,d\Pi(x),
```
再用 (16) 即得。严格处理无限跳时，先仅对 $`|x|>\epsilon`$ 的中心化泊松和取条件期望，事件仍用完整的 $`R\ge0`$。有限强度时可以按跳数求和并提出一个指定跳，所以一般跳幅测度也有同一移位公式。令 $`\epsilon\downarrow0`$，中心化和按均方收敛，右边因 (16) 变为对方差测度的有界积分。第一个下界来自 $`\Pr_*(R\ge B)=1-hB(2-B)`$。

### 7.2　傅里叶核的两边都可以用

对 $`\theta>0`$ 记
```math
 F_{\theta,C}(x)
 =\mathbb E_T\exp\left(C\left[
  1-\theta+\frac{e^{-\theta x}\cos(Tx)+\theta x-1}{x^2}\right]\right),
 \quad T\text{ 为尺度 }\theta\text{ 的柯西变量}.
```
零点取连续极限。由于跳幅有界，中心化和的所有固定指数矩都存在，截去小跳后指数矩公式仍可传递到极限。具体地，特征指数中的分子在零点为 $`O(x^2)`$，用两倍指数也得统一上界，从而有一致可积性。与第 3 节同样取模并对 $`w`$ 用凸性，得到
```math
 \boxed{\displaystyle
 1+h A(2+A)e^{-2\theta A}
 \ \le\ e^C\mathbb E e^{\theta R-\theta |R|}
 \ \le\ \int F_{\theta,C}(x)\,dw(x) .}
 \tag{20}
```
左端除了成功事件，还计入 $`-A\le R<0`$ 的样本。这一段概率由 (16) 恰为 $`p h A(2+A)`$，每个样本贡献至少 $`\exp(-2\theta A)`$。当 $`A=0`$ 时该项就是零。

## 8　最大正跳至少为 $`0.05`$ 的情形

下面九行覆盖 $`0.05\le A\le1.65,\ 0\le B\le1`$。表内每个数均写成实际数值的 **1000 倍**。每行给出 $`A\in[a_0,a_1]`$、$`B\in[b_0,b_1]`$ 时用的 $`\theta`$ 和两个常数 $`u,v`$，使得
```math
 F_{\theta,C}(x)\le u+vx\qquad(-a_1\le x\le b_1).
 \tag{21}
```

| $`a_0`$ | $`a_1`$ | $`b_0`$ | $`b_1`$ | $`\theta`$ | $`u`$ | $`v`$ |
|---:|---:|---:|---:|---:|---:|---:|
| 50 | 300 | 0 | 1000 | 1600 | 1000 | 75 |
| 300 | 950 | 0 | 1000 | 1200 | 1100 | 65 |
| 950 | 1300 | 0 | 1000 | 800 | 1250 | 115 |
| 1300 | 1650 | 0 | 600 | 800 | 1170 | 10 |
| 1300 | 1650 | 600 | 750 | 800 | 1215 | 40 |
| 1300 | 1650 | 750 | 850 | 800 | 1240 | 55 |
| 1300 | 1650 | 850 | 900 | 800 | 1255 | 65 |
| 1300 | 1550 | 900 | 1000 | 800 | 1272 | 85 |
| 1550 | 1650 | 900 | 1000 | 800 | 1281 | 80 |

记 $`C_1=1.226`$，
```math
 k=\min_{a\in\{a_0,a_1\}}a(2+a)e^{-2\theta a},
 \qquad H=\min\{1,2.408/[a_0(2+a_0)]\}.
```
取两个端点就够了，因为 $`a(2+a)e^{-2\theta a}`$ 的对数严格凹。由 (18) 有 $`2/5\le h\le H`$。由 (19)、(20)、(21)，
```math
 1+hk\le u+vt
 \le u+2v-v/h-\frac{v b_0(1-h)}{C_1 h}.
```
但在表内各行，下列二次式在整个 $`[2/5,H]`$ 上严格为正，
```math
 k h^2+(1-u-2v-v b_0/C_1)h+v(1+b_0/C_1)>0 .
 \tag{22}
```
这与上一式矛盾。式 (21)、(22) 均在第 10 节给出有理数证书。

## 9　正跳全部小于 $`0.05`$ 的情形

用 $`\theta=1.6`$。第 10 节也验证下面两条辅助估计，
```math
 \begin{aligned}
 F_{\theta,C}(x)&<1+0.195(x-0.64) &&(-0.05\le x\le1),\\
 F_{\theta,C}(x)&<1 &&(-0.05\le x\le0.77).
 \end{aligned}
 \tag{23}
```
由 (20) 得 $`t>0.64`$、$`B>0.77`$。写 $`e=1-t`$、$`\delta=1-h`$，则 $`0\le e<0.36`$，且
```math
 \mathbb E_* R=C[e-\delta(1+e)]\ge0 .
```
第 4 节的删除大跳论证可以直接用在这里。为避免混用两个 $`C`$，下面写出需要调整的全部常数。仍用 $`\rho=2.5`$、$`b=0.883`$、$`J(y)=\exp(\rho y)-1-\rho y`$，令 $`K`$ 为 $`x\ge b`$ 的跳数，$`L=\mathbb E[e^{\rho R}\mathbf1_{\{K=0\}}]`$。

第一，式 (11) 在 $`[-0.05,1]`$ 上改为
```math
 \phi(x)\le 1.68(1-x).
```
在 $`[-0.05,b)`$ 仍然是凸函数与直线比较。负端点 $`\phi(-0.05)/1.05<1.676`$，右端点仍用第 4 节的数值。于是
```math
 e^C L\le\exp(1.68 C e).
```

第二，式 (13) 中的和改成 $`\int_{x\ge b}d\Pi(x)/J(x)`$ 即可，因为只对这些有限强度的跳计数。若 $`B\ge b`$，在最大负跳幅 $`B`$ 处用 (16)，余项至少是 $`\delta[J(b)-C/b^2]\ge4.30\delta`$。若 $`0.77<B<b`$，则没有要删除的跳，余项用 $`\delta\le0.39(1-\delta)`$ 和第 4 节同样的下界 $`4.46\delta`$。两者均足以抵消 $`\rho C\delta(1+e)`$，所以
```math
 e^C L\ge L/p\ge1+2.5 C e.
```
若 $`e>0`$，两式矛盾。事实上在 $`0<y\le1.226\cdot0.36`$ 有 $`\exp(1.68 y)<1+2.5 y`$，只须用凸性及右端的 $`2.100<2.103`$。因此 $`t=1`$，而 $`w`$ 支撑在 $`[-0.05,1]`$，只能全部集中于 1。回到实际跳幅，只有强度 $`C`$ 的单位负跳，由 (19) 也有 $`h=1`$。这证明了 (17)。

## 10　双向跳跃时的有理数证书

式 (22) 只须把 $`k`$ 向下取界，再取二次式顶点在区间上的投影。式 (21)、(23) 可以复用第 5 节的方法。这里处理 $`C_0'=1.2259\le C\le C_1=1.226`$ 的整个区间。

* 对 $`|x|\le1/100`$，式 (15) 中的指数 $`A(x)`$ 至多为
```math
 C_1[1-\theta+10^4(e^{\theta/100}-1-\theta/100)].
```
在 $`|T|\le5`$ 的积分中，二次衰减系数统一取 $`0.602`$。在 $`5\le|T|\le100\pi`$ 时衰减指数至少为 $`0.602\cdot25`$，其余尾概率至多 $`\theta/(50\pi^2)`$。与第 5 节一样用单调矩形和。
* 在其余部分，把每格写成 $`x=\pm y,\ l\le y\le r`$，固定符号。式 (15) 仍然成立，只把其中的 $`z(x)`$ 换为 $`e^{-\theta |x|}`$。用最小 $`x`$ 和 $`C_1`$ 计算 $`A(x)`$ 上界。事实上其方括号随 $`x`$ 递减，在 $`x=1`$ 仍为正。用 $`l`$ 计算 $`z`$ 上界，用 $`r`$ 和 $`C_0'`$ 计算泊松参数 $`u`$ 下界。负号时最后一步用到 $`\theta r<2`$，故 $`e^{\theta y}/y^2`$ 仍递减。
* 为缩小整数规模，把第 5 节的 $`d_j=u^j/j!`$ 全体同时除以 $`d_m`$，其中 $`m=\lfloor u\rfloor`$。分子分母的比值不变，最大一项等于 1。从这一项向两边递推，向上和向下的舍入各做一次。$`n=2m+45`$，在分子加上第 5 节的 $`3d_n^2+2d_nV_n`$ 即可。全部严格比较均在整数或分数上完成。

```python
from math import factorial
from fractions import Fraction as Q
C0,C1=Q(12259,10000),Q(1226,1000)
def lo(x):
    assert x>=0
    return sum((x**j/factorial(j) for j in range(22)),Q(0))
def hi(x):
    assert 0<=x<=3
    return lo(x)+2*x**22/factorial(22)
def upper(x):
    return hi(x) if x>=0 else 1/lo(-x)
D=10**24
def ceil(x):
    return -((-x.numerator)//x.denominator)
def small(th):
    eta=Q(602,1000)
    assert C0*(1-th/100)*(1-Q(25,120000))/2>=eta
    pi=Q(314,100)
    H=sum(1/((th**2+Q(j,200)**2)*lo(eta*Q(j,200)**2)) for j in range(1000))
    A=C1*(1-th+(upper(th/100)-1-th/100)*10000)
    return hi(A)*(2*th/pi*H/200+1/lo(25*eta)+th/50/pi**2)
def skellam(w,s):
    m=s//D
    n=2*m+45
    assert 0<w<D and s>0 and 2*s<=(n+1)*D
    d=[0]*(m+1)
    d[m]=E=D
    T=D
    for i in range(m,0,-1):
        d[i-1]=(d[i]*i*D+s-1)//s
        E=E*i*D//s
        T+=E
    U=V=0
    E=D
    for i in range(n+1):
        if i<=m:H=d[i]
        else:
            H=(H*s+i*D-1)//(i*D)
            E=E*s//(i*D)
            T+=E
        U+=H*(H+2*V)
        W=V
        V=(w*(H+V)+D-1)//D
    return Q(U+3*H*H+2*H*W,T*T)
def interval(th,sign,l,u):
    assert 0<l<=u and th*u<2
    x=l if sign>0 else -u
    w=ceil(D/lo(th*l))
    s=int(D*C0/(2*u*u*upper(sign*th*u)))
    A=C1*(1-th+(upper(-th*x)-1+th*x)/(x*x))
    return hi(A)*skellam(w,s)
rows=[
    (50,300,0,1000,1600,1000,75),
    (300,950,0,1000,1200,1100,65),
    (950,1300,0,1000,800,1250,115),
    (1300,1650,0,600,800,1170,10),
    (1300,1650,600,750,800,1215,40),
    (1300,1650,750,850,800,1240,55),
    (1300,1650,850,900,800,1255,65),
    (1300,1550,900,1000,800,1272,85),
    (1550,1650,900,1000,800,1281,80)]
lines=[]
gap=Q(1)
for row in rows:
    a,A,b,B,th,u,v=[Q(i,1000) for i in row]
    lines.append((th,A,B,u,v))
    k=min(x*(2+x)/hi(2*th*x) for x in (a,A))
    g0,g1=Q(2,5),min(1,Q(2408,1000)/a/(2+a))
    h=max(g0,min(g1,(u-1+2*v+v*b/C1)/(2*k)))
    margin=k*h*h+(1-u-2*v-v*b/C1)*h+v*(1+b/C1)
    assert margin>0
    gap=min(gap,margin)
print('quadratic',float(gap))
lines.extend([(Q(8,5),Q(1,20),Q(1),Q(1)-Q(195,1000)*Q(64,100),Q(195,1000)),
              (Q(8,5),Q(1,20),Q(77,100),Q(1),Q(0))])
for th in (Q(8,5),Q(6,5),Q(4,5)):
    chosen=[(A,B,u,v) for t,A,B,u,v in lines if t==th]
    gap=min(u-v/100 for A,B,u,v in chosen)-small(th)
    assert gap>0
    count=1
    for sign in (-1,1):
        i=10000
        ends=sorted(set(int(10**6*(A if sign<0 else B)) for A,B,u,v in chosen))
        for end in ends:
            L=[(u,v) for A,B,u,v in chosen if 10**6*(A if sign<0 else B)>=end]
            while i<end:
                j=min(end,i+min(1000,i//200))
                l,r=Q(i,10**6),Q(j,10**6)
                X=interval(th,sign,l,r)
                x=l if sign>0 else -r
                Y=min(u+v*x for u,v in L)
                assert X<Y,(th,sign,i,float(X),float(Y))
                gap=min(gap,Y-X)
                count+=1
                i=j
    print(float(th),count,float(gap))
```

实际运行的证书输出如下，余量只在展示时取浮点近似。

| 检验项目 | 区间数 | 剩余量的下界 |
|---|---:|---:|
| 式 (22) | 9 | 0.002343 |
| $`\theta=1.6`$ | 2108 | 0.001999 |
| $`\theta=1.2`$ | 2757 | 0.014000 |
| $`\theta=0.8`$ | 3457 | 0.002911 |

至此，定理二中的大乘子区间全部排除，留下纯负跳的等号。在交点处，[超额矩估计](id_tensor.md)处理 $`0<h\le2/5`$，只留下纯正跳的等号。两段合并后，[变分归约第 6 节](id_variation.md)即可将交点结论推广到整个参数轴。
