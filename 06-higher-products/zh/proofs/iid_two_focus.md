# 同一组独立样本过两道门槛

[多道门槛](iid_multiple.md) · [单门槛精确值](iid_small.md) · [两次抽样的单门槛](iid_pair.md) · [二点候选的交点](iid_binomial.md)

## 1　精确值与两组样本的归约

设 $`k\ge2`$ 为整数，$`Z_1,\ldots,Z_k`$ 独立同分布，均值 0、方差 1，$`Y=\sum_j Z_j/\sqrt k`$。允许同时选择公共分布及两道门槛 $`s_1\ge s_2`$，只要求 $`s_1+s_2=2\sqrt C`$，$`C>0`$。沿用[多道门槛稿](iid_multiple.md)的记号，令
```math
 z=1/k,\quad u=2C,\quad
 \theta=2\lambda,\quad R=1-z\lambda,\quad
 u=\frac{(1-2\lambda)^2}{2\lambda R},\quad 0<\lambda<1/2 .
```
最后一个方程在指定区间上有唯一解。两种候选的总失败率为
```math
 A=2[1-(1+zC)^{-k}],\qquad B=R^k.
```

**定理。** 有
```math
 \boxed{\displaystyle U_{k,2}(C)=
 \max_{Z,s_1,s_2}\big[\Pr(Y\ge s_1)+\Pr(Y\ge s_2)\big]
 =\max\{2-A,2-B\}.} \tag{1}
```
全部取等情形如下，门槛次序忽略不计。

* $`A\le B`$ 时，$`Z_i`$ 为参数 $`C/(k+C)`$ 的伯努利变量标准化后取反。两道门槛都等于 $`\sqrt C`$。
* $`B\le A`$ 时，$`Z_i`$ 为参数 $`\lambda/k`$ 的伯努利变量标准化，门槛乘以 $`\sqrt{\lambda R}`$ 后分别是 $`1-\lambda,-\lambda`$。低门槛必过，高门槛恰在至少命中一次时通过。

两种构造直接给出对应的通过数。两支的交点唯一。确实，$`u\le1/2`$ 时 $`A\le u\le1/2<B`$，$`u\ge2`$ 时 $`A\ge 2u/(2+u)\ge1>B`$。关于 $`u`$ 求导有
```math
 A'=(1+zu/2)^{-k-1}\ge e^{-3u/4},\qquad
 0<B'\le-\theta'/2
 =\frac{\theta^2R^2}{2(1-\theta)(1+\theta-z\theta)}.
```
在 $`[1/2,1]`$ 与 $`[1,2]`$ 上，分别有 $`\theta<0.53`$ 与 $`\theta<0.41`$，直接代入 $`u`$ 的公式即可。因此 $`B'`$ 分别小于 $`0.30`$ 与 $`0.15`$，均小于 $`A'`$。

### 1.1　两组样本合并

令 $`q_i=\Pr(Y<s_i)`$，$`P=1-q_1`$，$`L=q_1+q_2`$，$`F=2-L=1+P-q_2`$。只须研究
```math
 L\le\min(A,B),\qquad F>1,\qquad F-1\le P\le F/2.
```

独立再取一组同样的样本，记其标准和为 $`Y'`$。若两组中一组通过高门槛、另一组通过低门槛，则 $`Y+Y'\ge2\sqrt C`$。对合并后的 $`2k`$ 项用[单门槛定理](iid_small.md)，得到
```math
 2FP-3P^2
 =2P(F-P)-P^2
 \le\Pr(Y+Y'\ge2\sqrt C)
 \le\max\{(1-A/2)^2,1-B^2\}. \tag{2}
```
这里合并后单门槛参数为 $`2C`$，正伯努利支的期望命中数为 $`2\lambda`$。

若 $`P\ge F/6`$，则式 (2) 左边至少是 $`F^2/4`$，且等号只可能在 $`P=F/2`$ 或 $`F/6`$。右边第一项至多是 $`F^2/4`$。若 $`F\le6/5`$，第二项满足
```math
 1-B^2\le 1-(2-F)^2\le F^2/4 .
```
若 $`F>6/5`$，且第二项不小于第一项，由[单门槛交点界](iid_binomial.md)，它至多为单门槛交点的通过率
```math
 (1+C_{2k}/(2k))^{-2k}\le(1+1.2/4)^{-4}<0.36<F^2/4 .
```
同理 $`F=6/5`$ 时也不可能由正支达到 $`F^2/4`$。所以当 $`P=F/2`$ 时，合并后的单门槛必由负伯努利支取等。由单门槛等号分类，公共分布恰为第一种构造的分布，$`Y`$ 的最大值为 $`\sqrt C`$。高门槛有正通过率，故两道只能相等。

其余情形均有 $`P\le F/6`$。因为 $`P\ge F-1`$，只需证明
```math
 \boxed{\quad P\le1/5,\quad L\le\min(A,B)
     \quad\Longrightarrow\quad\text{只能是第二种构造}.\quad} \tag{3}
```
特别地，若 $`q_1\ge0.6`$，第一种构造已被排除，因为它要求 $`P=F/2>1/2`$。

## 2　集中失分的参数范围

以下假定式 (3) 左端。令
```math
 S=\sqrt{\lambda R}\,Y,\qquad t_i=\sqrt{\lambda R}\,s_i,\qquad
 H=1-B .
```
则 $`\mathbb E S=0,\ \operatorname{Var}S=\lambda R,\ t_1+t_2=1-2\lambda`$，且 $`0\le q_2\le P-H`$。本节证明
```math
 0<\lambda<0.19,\qquad 3/4<t_1\le1,\qquad P-H<0.07 . \tag{4}
```

首先 $`A\ge1-P\ge0.8`$。若 $`\lambda\ge0.19`$，则 $`C\le0.506/(1-0.19z)`$，故
```math
 k\log(1+z C)
 \le\frac{\log(1+0.316z)-\log(1-0.19z)}{z}
 \le0.506<\log(5/3).
```
中间的不等式对分子求导即可，最后一步也可用 $`\log(5/3)>2(1/4+(1/4)^3/3)`$。这与 $`A\ge0.8`$ 矛盾。

设 $`\chi=H/(1-H),\ \sigma=P/(1-P)-\chi`$。单侧二阶矩界给 $`t_1^2P/(1-P)\le\lambda R`$，又 $`\lambda+\lambda^2/2\le e^\lambda-1\le\chi\le1/4`$，所以 $`t_1\le1`$。对 $`S<t_1`$ 的条件分布使用同一二阶矩界，得到
```math
 1-2\lambda\le (1-\chi-\sigma)t_1+
 \sqrt{d\sigma[\lambda R-(\chi+\sigma)t_1^2]},
 \qquad d=\frac{1-H}{1-2P+H}. \tag{5}
```
确实，若 $`a=\mathbb E(S\mid S\ge t_1)\ge t_1`$，则条件于高门槛未过，均值为 $`-Pa/(1-P)`$，方差至多为 $`(\lambda R-Pa^2/(1-P))/(1-P)`$，低门槛失败率至多为 $`(P-H)/(1-P)`$，代入即得。

式 (5) 的根号项至多为 $`\sqrt{0.2\cdot0.19/(0.8\cdot0.6)}`$，故 $`t_1>0.33`$。固定 $`t=t_1`$，将式 (5) 右端对 $`\sigma`$ 放宽到整个根号有意义的非负区间求最大，得
```math
 1-2\lambda\le t(1-\chi)+\frac{D}{t}(\lambda R-\chi t^2),
 \qquad D=\frac{\sqrt{1+d}-1}{2}.
```
这是用 $`\max_{0\le r\le1}[-r+\sqrt{dr(1-r)}]=D`$。因 $`d\le5/3,\ D<0.317`$，右端对 $`t\ge0.33`$ 严格递增。若 $`t_1\le3/4`$，在 $`x=3/4`$ 必有
```math
 x-(1+D)x(\lambda+\lambda^2/2)+D\lambda/x-1+2\lambda\ge0 .
```
左端对 $`D,\lambda`$ 都递增。$`\lambda\le0.14`$ 时代入 $`0.317,0.14`$ 得负。若 $`\lambda>0.14`$，则 $`H\ge\lambda-\lambda^2/2>0.13`$，故 $`d<1.2,\ D<0.242`$，代入 $`0.242,0.19`$ 仍得负。于是 $`t_1>3/4`$。最后用
```math
 P-H\le\min\{1/5,\lambda/(\lambda+9/16)\}-\lambda+\lambda^2/2<0.07 ,
```
右边在 $`\lambda=9/64`$ 最大。式 (4) 得证。

## 3　普通样本与大值样本

### 3.1　分界及矩恒等式

把 $`S`$ 写成 $`k`$ 个独立同分布的 $`X_i`$ 之和。沿用[多道门槛稿第 4 节](iid_multiple.md)的分法，在原坐标中按某个正数分界，称较小的一侧为普通类。其条件均值记为 $`-a\le0`$。写
```math
 A_0=ka,\qquad b=t_1+A_0,\qquad c=t_2+A_0,\qquad
 \mu=k\Pr(\text{大值}),\quad W=1-z\mu,\quad \alpha=1-z.
```
两类都平移 $`a`$，普通类的条件变量记为 $`X_0`$，大值类的非条件分布乘以 $`k`$ 记为 $`\Pi`$。可使
```math
 \mathbb E X_0=0,\qquad X_0\le b/2,\qquad
 x\ge b/2\quad(\Pi\text{ 几乎处处}).
```
确实，原分界 $`\tau`$ 需满足 $`2\tau-(k-2)a=t_1`$。从 $`t_1/2`$ 起增加 $`\tau`$，此时 $`a`$ 非增，遇到原子可按比例随机分开以填满跳跃。$`k=2`$ 时把分界处全部原子交给大值类，使普通类严格低于 $`b/2`$。

记 $`v=k\operatorname{Var} X_0`$，$`E=\int(x-1)^2\,d\Pi(x)`$。由平移后的两个矩，
```math
 \begin{aligned}
 \int x\,d\Pi&=A_0,\qquad Wv+\int x^2\,d\Pi=\lambda R+zA_0^2,\\
 [2-z(A_0+\lambda)](A_0-\lambda)&=\mu-\lambda-Wv-E .
 \end{aligned} \tag{6}
```
由柯西不等式 $`A_0^2\le\mu\int x^2\,d\Pi`$，有
```math
 \frac{\mu b}2\le A_0,\qquad
 A_0^2\le\mu\left(\frac{\lambda R}{W}-v\right),\qquad
 \frac{\mu b^2}4+v\le\frac{\lambda R}W,\qquad
 b\ge\frac{3/4}{1-\mu/2}. \tag{7}
```
最后一式由 $`b>A_0+3/4`$，同时得 $`\mu<2`$。于是
```math
 \mu<0.77,\qquad A_0<1/2,\qquad 3/4<b<3/2 .
```
事实上若 $`\mu\ge0.77`$，式 (7) 中 $`\lambda R/W`$ 至多为 $`0.19(1-0.19/2)/(1-\mu/2)`$，与 $`b`$ 的下界矛盾。再用 $`A_0^2\le\mu\lambda R/W`$ 即可。还会用到 $`bW\ge3/4`$ 和 $`A_0\le2\int x^2\,d\Pi/b\le 8\lambda/3`$。

### 3.2　只保留零次和恰一次大值的失败

令 $`S_0,S'_0`$ 分别是 $`k,k-1`$ 个独立 $`X_0`$ 之和，写
```math
 p=\Pr(S_0<c),\quad R_0=\Pr(S_0\ge b),\quad
 r(x)=\Pr(S'_0+x<b),\quad
 K=\left[\frac1k\sum_{i=0}^{k-1}(R/W)^i\right]^{-1}.
```
由 $`L\le R^k`$，只计普通样本的两种失败，再加恰有一次大值时的高门槛失败，
```math
 K\left[\int r\,d\Pi+W(p-R_0)\right]\le\mu-\lambda,\qquad
 p\le\frac{P-H}{W^k}\le\frac{0.07}{(1-\mu/2)^2}<0.19. \tag{8}
```
这里 $`W^k\ge(1-\mu/2)^2`$，由 $`(1-\mu/k)^k`$ 随 $`k`$ 递增即可。另有
```math
 1-\delta\le K\le\frac1{1+\delta},\qquad
 \delta=\frac{\alpha(\mu-\lambda)}{2W}. \tag{9}
```
写 $`y=R/W-1`$，则 $`\delta=(k-1)y/2`$。上界由 $`(1+y)^i\ge1+iy`$ 得到。下界在 $`y>0`$ 时，展开 $`(1-\delta)((1+y)^k-1)-ky`$，各项系数非正。$`y<0`$ 时置 $`a=-y/(1+y)>0`$，所需不等式等价于
```math
 [1+(k+1)a/2][(1+a)^k-1]\le ka(1+a)^k .
```
左减右的 $`a^i`$ 系数为 $`\binom{k}{i-1}(k+1)(1/i-1/2)`$，$`2\le i\le k+1`$，一次项为零。$`y=0`$ 时显然。

### 3.3　大值类的代价

令
```math
 q=\frac{1-2\lambda}{2-z(A_0+\lambda)},\qquad
 B_0=b-q,\qquad h(x)=x-qx(2-x),\qquad D=(1-K)B_0 .
```
这里 $`q`$ 是代价系数，$`0.31<q\le1/2`$，最后一个界由 $`A_0\le8\lambda/3`$。由 $`b+c=1+2(A_0-\lambda)`$ 和式 (6)，
```math
 \mu b-A_0=(\mu-\lambda)B_0+qWv+qE-\lambda c .
```
另一方面，由 $`\operatorname{Var}S'_0=\alpha v`$，
```math
 b-x\le\mathbb E(b-x-S'_0)_+
 \le (b-x)r(x)+\sqrt{\alpha v r(x)(1-r(x))}.
```
积分后用式 (8)，再用 $`b-x-q(x-1)^2=B_0-h(x)`$，得到
```math
 \begin{aligned}
 KWB_0(p-R_0)+qWv&\le\lambda c-\int G(x,r(x))\,d\Pi(x),\\
 G(x,r)&=(h(x)-D)r+q(x-1)^2(1-r)-\sqrt{\alpha v r(1-r)} .
 \end{aligned} \tag{10}
```

本稿使用下列两个界，详细有理数核验在第 5 节。
```math
 \boxed{\quad h(x)-D>0,\qquad G(x,r)\ge-\tfrac34\alpha v x\quad}
 \qquad (x\ge b/2,\ 0\le r\le1). \tag{11}
```
第二式的关键是损失与 $`x`$ 成正比。积分后只支付 $`3\alpha v A_0/4`$，而 $`A_0`$ 与普通样本方差 $`v`$ 同受式 (7) 约束。

## 4　留下一项后的正部估计

### 4.1　普通样本通过高门槛的代价

反设 $`v>0`$。令 $`\eta=b/2`$，$`f(s)=(s-c-\eta)_+`$。与[多道门槛稿的式 (15)](iid_multiple.md)相比，保留下一项正部的扣除项。由凸性及 $`X_0\le\eta`$，对独立的 $`X_0,S'_0`$ 有
```math
 \begin{aligned}
 \eta\,\mathbb E[X_0 f(X_0+S'_0)]
 &=\eta\,\mathbb E[X_0(f(X_0+S'_0)-f(S'_0))]\\
 &\le\frac vk\,\mathbb E[f(S'_0+\eta)-f(S'_0)] .
 \end{aligned}
```
这是因为从 0 到 $`X_0`$ 的割线斜率至多为从 0 到 $`\eta`$ 的割线斜率。将 $`k`$ 项相加，得到
```math
 \eta\,\mathbb E[S_0 f(S_0)]+v\mathbb E f(S'_0)
 \le v\mathbb E(S'_0-c)_+\le v\mathbb E(S_0-c)_+ . \tag{12}
```
最后一步用均值为 0 的独立项和凸性。

在同一组 $`k`$ 项中轮流删一项，余下和的平均恰为 $`\alpha S_0`$。故 $`\mathbb E f(S'_0)\ge\mathbb E f(\alpha S_0)\ge R_0(\alpha b-c-\eta)`$。又 $`c+\eta=1-2\lambda-t_1/2+3A_0/2>0`$，所以 $`S_0 f(S_0)`$ 非负，在 $`S_0\ge b`$ 时至少为 $`b(\eta-c)`$。令
```math
 J_0=\frac{b^2R_0}{2v},\qquad
 y=\frac{J_0+R_0}{1-p-J_0-R_0}.
```
分母严格为正。确实，由单侧二阶矩界和式 (7)，
```math
 J_0+R_0\le\frac{b^2+2v}{2(b^2+v)},\qquad
 \frac{v}{b^2}\le\frac{0.19}{(3/4)^2},\qquad
 0\le y\le\frac{1+2v/b^2}{1-2p(1+v/b^2)}. \tag{13}
```
$`k=2`$ 时普通项严格低于 $`b/2`$，故 $`R_0=y=0`$。

由式 (12) 及 $`\mathbb E(S_0-c)_+\le\sqrt{vp(1-p)}-c(1-p)`$，
```math
 (J_0+R_0)(b/2-c)-zbR_0\le\sqrt{vp(1-p)}-c(1-p).
```
移项得到
```math
 c\le (1+y)\sqrt{\frac{vp}{1-p}}
 -\frac b2\left(1-\frac{4zv}{b^2+2v}\right)y .\tag{14}
```
这里 $`y`$ 的分子含有完整的 $`J_0+R_0`$，来自式 (12) 左边两项同时起作用。

### 4.2　最后一个严格不等式

将式 (11)、(14) 代入 (10)，除以 $`Wv`$。用 $`R_0/v=2(1-p)y/[(b^2+2v)(1+y)]`$，及
```math
 -KB_0\frac p v+\frac{\lambda(1+y)}W\sqrt{\frac p{v(1-p)}}
 \le \frac{\lambda^2(1+y)^2}{4KW^2B_0(1-p)}
```
得到
```math
 \begin{gathered}
 g\le \frac{C_0 y}{1+y}-D_0y+E_0(1+y)^2,\\
 g=q-\frac{3\alpha A_0}{4W},\qquad
 C_0=\frac{2KB_0}{b^2+2v},\qquad
 D_0=\frac{\lambda b}{2Wv}\left(1-\frac{4zv}{b^2+2v}\right),\qquad
 E_0=\frac{\lambda^2}{4KW^2B_0(1-p)} .
 \end{gathered} \tag{15}
```
但在式 (4)、(7) 至 (9)、(13) 所给范围内，式 (15) 右端严格小于左端。证明见第 5.2 节。于是 $`v=0`$。

### 4.3　取等

现在 $`S_0=0`$，由 $`p<1`$ 得 $`c\le0`$，又 $`R_0=0`$。式 (10)、(11) 迫使 $`c=0`$，且对 $`\Pi`$ 几乎处处有 $`r(x)=0,\ x=1`$。因此 $`A_0=\mu`$ 且 $`\mu(1-z\mu)=\lambda(1-z\lambda)`$。由 $`\mu<0.77,\ \lambda<0.19`$ 只能 $`\mu=\lambda`$。从而 $`b=1`$，$`S`$ 正是 $`\operatorname{Bin}(k,\lambda/k)-\lambda`$，高、低门槛分别为 $`1-\lambda,-\lambda`$。式 (3) 以及定理得证。

## 5　两个有理数证书

只用区间端点和一元二次式最小值。以下各上界和下界可在同一长方体内分别取得，无需这些端点能同时达到。程序中每对同名字母的小写与大写分别表示区间下端与上端。变量依次是 $`z,\lambda,\mu,b`$ 和一个辅助变量，前三个区间的初始范围为
```math
 0\le z\le1/2,\qquad 0\le\lambda\le0.19,\qquad 0\le\mu\le0.77 .
```
$`3/4\le b\le3/2`$。把式 (7) 的 $`b`$ 下界并入当前区间。程序中的 $`V`$ 是 $`\lambda R/W`$ 的上界，因为 $`\lambda(1-z\lambda)`$ 在此处随 $`\lambda`$ 递增。$`q`$ 对 $`A_0,z`$ 递增，对 $`\lambda`$ 递减。用式 (7) 及 $`A_0\le b-3/4`$ 即得程序中的 $`q,Q`$ 两端。$`\delta`$ 的两端用式 (9) 的定义，分子变号时相应切换所用的分母。

### 5.1　大值项

取第五个变量为 $`x`$。只须验 $`b/2\le x\le1`$，因为 $`x\ge1`$ 后 $`h(x)`$、$`(x-1)^2`$ 及 $`x`$ 都递增。由 $`D\le\delta B_0`$，程序取 $`h(x)-D`$ 的下界 $`h`$ 和 $`q(x-1)^2`$ 的下界 $`e`$，此处 $`x-qx(2-x)`$ 随 $`x`$ 递增。令 $`w=\alpha v`$，以 $`C`$ 表示 $`3x/4`$ 的下界。只须
```math
 h>0,\qquad (h+Cw)(e+Cw)\ge w/4
 \quad\text{对}\quad 0\le w\le\alpha(\lambda R/W-\mu b^2/4).
```
事实上将 $`G+3xw/4`$ 看成 $`\sqrt r,\sqrt{1-r}`$ 的二次型，以上正是保证其半正定的充分条件。程序将 $`w`$ 的二次式的顶点投影到允许区间，再检验最小值。

### 5.2　普通项

取第五个变量为 $`\xi=Wv/(\lambda R)\in(0,1]`$。用式 (7) 取
```math
 A_0\le \min\big\{b-3/4,\sqrt{\mu(\lambda R/W)(1-\xi)}\big\}.
```
程序的 $`A`$ 是此式的上界。以该上界同时替换 $`g`$ 内两处 $`A_0`$ 可以得到下界，因为 $`g`$ 对 $`A_0`$ 递减。确实 $`A_0\le A\le3/4`$，
```math
 \frac{z(1-2\lambda)}{[2-z(A_0+\lambda)]^2}
 \le \frac{1/2}{[2-(3/4+0.19)/2]^2}<3/8\le\frac{3\alpha}{4W}.
```
另外 $`\alpha/W=(1-z)/(1-z\mu)`$ 随 $`z`$ 递减，随 $`\mu`$ 递增。

程序用 $`c,d,e`$ 分别记 $`C_0,D_0,E_0`$ 的上、下、上界。求 $`c`$ 时先固定 $`q,v`$ 在下界。函数 $`2(b-q)/(b^2+2v)`$ 在 $`b=q+\sqrt{q^2+2v}`$ 达到峰值，此值是峰值横坐标的倒数。若峰值在区间外，就在较近的端点取值。求 $`d`$ 时使用 $`\lambda/(Wv)=1/(\xi R)`$。$`k=2`$ 时 $`y=0`$，只须检验 $`g>e`$。对 $`k\ge3`$ 使用整段 $`0\le z\le1/3`$。

令 $`Y_0`$ 是由式 (13) 得到的 $`y`$ 的上界。将式 (15) 左减右乘以 $`1+y`$，用 $`-ey^3\ge-eY_0y^2`$，只须下式在 $`[0,Y_0]`$ 严格为正，
```math
 (g-e)+(g+d-c-3e)y+[d-(3+Y_0)e]y^2 .
```
程序的最后一行判据先验两个端点。仅当二次项系数为正且顶点在内部时，才额外检验判别式严格小于零。

### 5.3　复核程序

以下程序在有理数上二分。每次成功检验覆盖整个闭区间盒，失败则沿加权宽度最大的维度平分。深度限制只用于在未能认证时显式报错。平方根用整数平方根向上取界，减去 $`10^{-6}`$ 就给出下界。三次检验的终止盒数分别为 $`45208,905,5`$，依次对应式 (11)、$`k\ge3`$ 的式 (15) 矛盾及 $`k=2`$ 的式 (15) 矛盾。

~~~python
from fractions import Fraction as F
from math import isqrt
def rt(x):
    a=10**6
    return F(1+isqrt(int(x*a*a)),a)

def cost(B):
    (z,Z),(l,L),(m,M),(b,D),(x,X)=B
    w=1-Z*M
    a=1-z*m
    b=max(b,F(3,4)/(1-m/2))
    x=max(x,b/2)
    V=L*(1-z*L)/w
    if b>D or x>X or m*b*b>4*V:return True
    q=(1-2*L)/(2-z*(m*b/2+L))
    Q=min(F(1,2),(1-2*l)/(2-Z*(D-F(3,4)+l)))
    U=(1-z)*(M-l)/(2*w) if M>=l else (1-Z)*(M-l)/(2*a)
    d=U*(D-q if U>=0 else b-Q)
    h=x-Q*x*(2-x)-d
    if h<=0:return False
    e=q*(1-X)**2
    C=F(3,4)*x
    s=min((1-z)*(V-m*b*b/4),max(0,(F(1,4)-C*(h+e))/(2*C*C)))
    return 4*(h+C*s)*(e+C*s)>=s

def check(fun,box,weights):
    cnt=0
    def f(B,t):
        nonlocal cnt
        if fun(B):
            cnt+=1
            return
        if t>=90:raise ArithmeticError(B)
        i=max(range(len(B)),key=lambda j:weights[j]*(B[j][1]-B[j][0]))
        a,b=B[i]
        c=(a+b)/2
        for I in ((a,c),(c,b)):
            f(B[:i]+[I]+B[i+1:],t+1)
    f([tuple(map(F,x)) for x in box],0)
    return cnt

X=[(0,F(1,2)),(0,F(19,100)),(0,F(77,100)),(F(3,4),F(3,2)),(F(3,8),1)]
print(check(cost,X,[1,3,1,1,2]))

def total(B):
    (z,Z),(l,L),(m,M),(b,D),(u,U)=B
    w=1-Z*M
    a=1-z*m
    b=max(b,F(3,4)/(1-m/2))
    V=L*(1-z*L)/w
    A=min(D-F(3,4),rt(M*V*(1-u)))
    if b>D or m*b>2*A or m*b*b>4*V*(1-u):return True
    r=l*(1-Z*l)*u/a
    t=V*U
    p=F(7,100)/(1-M/2)**2
    q=(1-2*L)/(2-z*(m*b/2+L))
    Q=min(F(1,2),(1-2*l)/(2-Z*(A+l)))
    g=(1-2*L)/(2-z*(A+L))-F(3,4)*(1-z)*A/(1-z*M)
    J=(1-z)*(M-l)/(2*w) if M>=l else (1-Z)*(M-l)/(2*a)
    I=(1-Z)*(m-L)/(2*a) if m>=L else (1-z)*(m-L)/(2*w)
    e=L**2/(4*(1-J)*w*w*(b-Q)*(1-p))
    if g<=e:return False
    if z==F(1,2):return True
    if b*b>=2*b*q+2*r:
        c=2*(b-q)/(b*b+2*r)
    elif D*D<=2*D*q+2*r:
        c=2*(D-q)/(D*D+2*r)
    else:
        c=1/(q+rt(q*q+2*r)-F(1,10**6))
    c/=1+I
    d=b/(2*U*(1-z*l))*(1-4*Z*t/(b*b+2*t))
    y=(1+2*t/b**2)/(1-2*p*(1+t/b**2))
    h=g+d-c-3*e
    j=d-(3+y)*e
    return min(g-e,g-e+y*(h+j*y))>0 and (j<=0 or h>=0 or 2*j*y<=-h or 4*j*(g-e)>h*h)

for B in [(0,F(1,3)),(F(1,2),F(1,2))]:
    print(check(total,[B]+X[1:4]+[(0,1)],[1,4,1,2,1]))
~~~
