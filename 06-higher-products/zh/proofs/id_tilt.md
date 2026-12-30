# 双向泊松倾斜与精确到正跳候选的三阶矩约束

[极值的接触条件](id_variation.md) · [正跳的倾斜法](id_single.md) · [过线后的两个矩](id_tensor.md)

本稿研究正负跳同时出现时，如何从门槛处的一阶接触读出方差分布的偏向。正跳在负参数倾斜下便于控制，负跳会多出一个指数因子。减去一个积分恰好为 1 的全导数后，负跳的系数变为跳幅到 $`-1`$ 的距离平方。由此既能比较极值随门槛的变化，也能在两条泊松曲线的交点控制带符号三阶矩。

## 1　指数倾斜的统一不等式

设 $`Y`$ 为均值零、方差 $`C>0`$ 的无穷可分变量，跳跃测度为 $`\Pi`$，高斯方差为 $`\sigma^2`$。记
```math
 F(x)=\Pr(Y\ge C-x),\qquad p=F(0)>0,\qquad D(x)=x(2+x).
```
假设对某个 $`h>0`$，
```math
  F(x)\le p(1+hD(x))\quad(x\in\mathbb R),\qquad
  F(x)=p(1+hD(x))\quad(\Pi\text{ 几乎处处}).                            \tag{1}
```
[变分稿](id_variation.md)定理一给出全局最优者满足的这个条件，按该稿的乘子写就是 $`h=\rho/(2p)`$。由 $`F(-1)\ge0`$ 有 $`h\le1`$。当 $`x<-1`$ 时，$`F(x)\le F(-1)`$ 而 $`D(x)>D(-1)`$，故跳幅全在 $`[-1,A_0]`$ 内，其中
```math
 A_0=\sqrt{1+(1-p)/(ph)}-1.
```
用方差归一化成概率测度，定义带符号三阶矩
```math
 d\nu(x)=\frac{\sigma^2\delta_0(dx)+x^2d\Pi(x)}C,\qquad
 m=\int x\,d\nu(x)=\frac1C\int x^3d\Pi(x).
```
以下 $`\langle\cdot\rangle`$ 表示对 $`\nu`$ 积分。对 $`s\ge0`$ 置
```math
 \begin{aligned}
  f_s(x)&=\frac{e^{-sx}-1+sx}{x^2}
           =\int_0^s(s-u)e^{-ux}\,du,\qquad
  r_s(x)=\partial_s f_s(x)=\int_0^s e^{-ux}\,du,\\
  L(s)&=\exp\{-C(s+\langle f_s\rangle)\},\qquad
  w(x)=(1+\min(x,0))^2 .
 \end{aligned}
```
在零点用积分定义。由有界跳幅，所有实指数矩存在，$`\log\mathbb E e^{-sY}=C\langle f_s\rangle`$。

**引理一。** 在 (1) 下，
```math
 \begin{aligned}
 h^{-1}&\le C\int_0^\infty L(s)
              \big\langle (2+x)e^{-s\min(x,0)}\big\rangle\,ds,            \tag{2}\\
 h^{-1}&\le 1+C\int_0^\infty L(s)
              \big[1+m-\langle w r_s\rangle\big]\,ds .                  \tag{3}
 \end{aligned}
```
两式右端相等。尤其 $`h^{-1}\le 2+m`$。

**证明。** 对实数 $`t`$ 以 $`e^{tY}/\mathbb E e^{tY}`$ 倾斜，记新概率为 $`\Pr_t`$，门槛不变，$`p(t)=\Pr_t(Y\ge C)`$。倾斜后跳跃测度为 $`e^{tx}d\Pi(x)`$，高斯方差不变。对 $`p(t)`$ 求导为倾斜下 $`Y`$ 与通过指标的协方差。对高斯部分分部积分，对每个跳幅用泊松加一恒等式，得
```math
 p'(t)=\sigma^2 g_t(C)+
       \int x e^{tx}\big[\Pr_t(Y\ge C-x)-p(t)\big]d\Pi(x),              \tag{4}
```
其中有高斯部分时 $`g_t`$ 为倾斜密度，否则略去首项。为核对无穷强度的情形，先只计算 $`|x|\ge\epsilon`$ 的中心化跳跃对协方差的贡献。余下中心化跳跃的方差 $`\int_{|x|<\epsilon}x^2 e^{tx}d\Pi`$ 趋于零，因而其贡献也趋于零。积分中的每项非负，取极限即得 (4)。倾斜公式本身由代入对数矩母函数可见，也可由截断后两倍参数的指数矩一致有界得到。

在 $`t=-s\le0`$ 时将各项还原到原分布。若 $`x>0`$，积分项为
```math
 x L(s)\mathbb E[e^{-s(Y-C+x)}\mathbf1_{\{C-x\le Y<C\}}]
 \le x L(s)(F(x)-p).
```
若 $`x<0`$，积分项为
```math
 |x| L(s)\mathbb E[e^{-s(Y-C+x)}\mathbf1_{\{C\le Y<C-x\}}]
 \le x L(s)e^{-sx}(F(x)-p).
```
两种区间在门槛处的开闭不同。若 $`\sigma^2>0`$，由 (1) 在零点相切有 $`g_0(C)=F'(0)=2ph`$，且 $`g_{-s}(C)=L(s)g_0(C)`$。代入 (1)，合并得到
```math
 p'(-s)\le ph C L(s)\big\langle(2+x)e^{-s\min(x,0)}\big\rangle .
```
由 $`\Pr(Y\le0)>0`$ 知 $`p(-s)\to0`$，对 $`s`$ 积分得到 (2)。又
```math
 -L'(s)=C L(s)(1+\langle r_s\rangle),\qquad
 (2+x)e^{-s\min(x,0)}-1-r_s(x)=1+x-w(x)r_s(x).
```
第一式积分为 1，第二式代入即得 (3)。所用积分绝对收敛，因为 $`L(s)\le e^{-Cs}`$、$`0\le w\le1`$，且 $`\int C L(s)\langle r_s\rangle ds\le1`$。扔掉 (3) 的非正项并用 $`m\ge-1`$ 就得最后结论。证毕。

## 2　正跳上界与全参数传播

设
```math
 C=\frac{T^2}{1+T},\qquad \tau=\frac1{1+T},\qquad
 p_+=1-e^{-\tau},\qquad h_+=\frac{1-p_+}{p_+D(T)}.
```
正跳候选为 $`Y=T(\operatorname{Pois}(\tau)-\tau)`$。

**定理一。** 若 (1) 成立、$`p\ge p_+`$，且 $`C\ge\sqrt5-2`$，则
```math
                   A_0\le T,\qquad h\ge h_+.                            \tag{5}
```
任一式取等时必为正跳候选，此候选也确实取等。若另有 $`p\ge e^{-C}`$，则 $`A_0\le T`$ 对所有 $`C>0`$ 成立，在 $`C<\sqrt5-2`$ 时严格。

**证明。** 写 $`a=(\sqrt5-1)/2`$，故 $`a^2=1-a`$，$`a^2/(1+a)=\sqrt5-2`$。先证对每个 $`A\ge a`$、$`-1\le x\le A`$，
```math
  1+x-w(x)r_s(x)\le 1+A-r_s(A),\qquad 1+A-r_s(A)>0 .                   \tag{6}
```
右端随 $`A`$ 递增，且在 $`A=a`$ 为 $`e^{-as}/a`$。对 $`x\ge0`$ 直接用 $`r_s(x)`$ 递减即可。若 $`x=-b`$、$`0<b<1`$，令 $`u=1-b`$，左端为 $`u(1-u e^{bs})/b`$。将其乘 $`e^{as}`$ 后求最大值。若 $`u\ge a`$，最大值在 $`s=0`$，等于 $`u\le1`$。若 $`u<a`$，最大值为
```math
 \frac{u}{a+b}\left(\frac{a}{u(a+b)}\right)^{a/b}.
```
括号至少为 1。若 $`b\ge a`$，指数至多为 1，上式至多 $`a/(a+b)^2\le1/a`$。若 $`b<a`$，则 $`u>1-a=a^2`$、$`a+b>1`$、$`a/b<a/(1-a)<2`$，上式至多 $`a^2/[u(a+b)^3]<1`$。在 $`b=1`$ 时左端为零。这就证明了 (6)。

取能界住全部正跳的任意 $`A\ge a`$。由 $`f_s`$ 递减，$`L(s)\le L_A(s):=\exp\{-C(s+f_s(A))\}`$。用 (6) 和 (3)，再对 $`L_A`$ 作一次相同的全导数积分，得到
```math
 \frac1h\le 1+C\int_0^\infty L_A(s)(1+A-r_s(A))\,ds
        =C(2+A)I(A),\qquad I(A)=\int_0^\infty L_A(s)\,ds .              \tag{7}
```
若 $`\nu`$ 并非 $`\delta_A`$，则对每个 $`s>0`$ 有 $`L(s)<L_A(s)`$，所以 (7) 严格。

固定 $`C`$ 时，$`CI(A)/A`$ 对 $`A>0`$ 严格递减。令 $`\lambda=C/A^2`$，$`\zeta=\lambda(1+A)`$，换元 $`v=\zeta As`$ 即有
```math
 \frac{CI(A)}A=\frac1{1+A}\int_0^\infty e^{-v}
       \exp\left\{\frac v{1+A}\frac{1-e^{-v/\zeta}}{v/\zeta}\right\}dv .  \tag{8}
```
随 $`A`$ 增加，$`\zeta`$ 递减，$`(1-e^{-y})/y`$ 对 $`y>0`$ 递减，结论成立。不论 $`C`$ 多大，取 $`A=T`$ 时都有 $`\zeta=1`$、$`\lambda=\tau`$，故
```math
               CI(T)=T(e^\tau-1),\qquad C(2+T)I(T)=h_+^{-1}.             \tag{9}
```
现在 $`T\ge a`$。若 $`A_0\ge T`$，用 (7) 取 $`A=A_0`$，由 $`hD(A_0)=(1-p)/p`$ 得
```math
   \frac{p_+}{1-p_+}\le\frac p{1-p}
        \le\frac{CI(A_0)}{A_0}\le\frac{CI(T)}T=\frac{p_+}{1-p_+}.
```
于是 $`A_0=T`$ 且 $`\nu=\delta_T`$。这证明 $`A_0\le T`$。再将 (7) 用于 $`A=T`$，结合 (9) 就得 (5) 的第二式及其等号。反向核对正跳候选时，$`x\ge0`$ 的 (1) 显然成立。对 $`x<0`$，有 $`p_+-F(x)\ge\tau e^{-\tau}\ge p_+h_+`$，后一步由 $`T\ge a`$ 得到，故 (1) 也成立。

最后，若 $`0<C<\sqrt5-2`$ 且 $`p\ge e^{-C}`$，由引理一
```math
 A_0\le\frac{1-p}p\le e^C-1\le\frac C{1-C}<\sqrt C<T.
```
第一步用 $`h^{-1}\le2+A_0`$，倒数第二步用 $`C<1/4`$。证毕。

**推论。** 令 $`P(C)=W_1(C/2)`$。则
```math
 H(C)=-\log(1-P(C))-\tau(C)
 \quad\text{在 }(0,\infty)\text{ 上非增，在正值区间严格递减}.            \tag{10}
```
沿用[变分稿第 6 节](id_variation.md)的证明即可。具体地，在 $`H`$ 的任何局部极大点，对任一全局最优者，随跳跃强度变动同步调整 $`C`$ 抵消漂移，由该稿式 (25) 得到满足 (1) 的 $`h=(1-p)/(pD(T))`$，即 $`A_0=T`$。由于 $`p\ge\max(p_+,e^{-C})`$，定理一迫使它是正跳候选且 $`H=0`$。函数 $`H`$ 连续非负，且 $`P(C)\le1/(1+C)`$ 保证 $`H(C)\to0`$。故不能有上升区间或正值平台。此推论将同一论证的适用范围延至所有正参数。

## 3　带符号三阶矩的线性下界

固定任意 $`A\ge1`$ 界住全部正跳，取
```math
 \kappa(A)=\max_{0\le b\le1}\frac{b(2-b)}{A+b}
        =2(1+A-\sqrt{A(A+2)}),\qquad \kappa(A)\le k\le1.
```
最大值由求导或二次式的判别式可得。对 $`-1\le x\le A`$ 有 $`w(x)\ge1-k(A-x)`$。因此
```math
  1+m-\langle w r_s\rangle
      \le B_{A,k}(m,s):=1+m-[1-k(A-m)]r_s(A).
```
这里先用 $`w\ge0`$ 和 $`r_s(x)\ge r_s(A)`$，再用 $`w`$ 的线性下界。右端非负，因为它对 $`m`$ 的斜率 $`1-kr_s(A)\ge0`$，且在 $`m=-1`$ 时由 $`k(A+1)\ge1`$ 得到非负值。将 (3) 中的积分核换为 $`L_A`$ 后，可直接积分。写 $`J_A=CI(A)`$，由 $`C\int L_A r_s(A)\,ds=1-J_A`$ 即得
```math
 h^{-1}\le (2+A)J_A-[J_A-k(1-J_A)](A-m).                              \tag{11}
```

**交点推论。** 取 $`C=C_*=1.2259690\ldots`$ 为两条候选曲线相等处，设 $`p\ge p_+=e^{-C_*}`$，仍只假定 (1)。于是 $`T=1.8785748\ldots`$，$`h_0=h_+=0.3304148\ldots`$。令 $`J=T(e^\tau-1)`$、$`k=\kappa(T)`$、$`D_0=J-k(1-J)`$。由 (5)、(9)、(11)，
```math
 \boxed{\quad
 D_0(T-m)\le\frac1{h_0}-\frac1h,\qquad
 D_0>0.701,\qquad
 m\ge T-4.33\,\frac{h-h_0}h .
 \quad}                                                               \tag{12}
```
确实，$`0.347394120<\tau<0.347394125`$，代入得 $`h_0>0.3304`$、$`J>0.7803`$、$`k<0.359`$。这几个小数只要用指数级数第 20 次及首个遗漏项的两倍作为余项上界即可，且 $`4.33\cdot0.701\cdot0.3304>1`$。式 (12) 中的 $`m`$ 保留负跳的贡献，若只需要正半轴上的三阶矩下界，可再用 $`m\le C^{-1}\int_{x>0}x^3d\Pi(x)`$。

## 4　正跳幅不超过 $`0.35`$ 时只剩单位负跳

**定理二。** 仍在交点 $`C=C_*`$，仍只假设 (1) 和 $`p\ge e^{-C}`$。若所有正跳幅至多为 $`B=7/20`$，则
```math
                  Y=C-\operatorname{Pois}(C),\qquad h=1.               \tag{13}
```
这里没有正跳时也适用。[超额矩稿第 6 节](id_tensor.md)用本稿第 3 节覆盖最大正跳幅至少为 $`7/20`$ 的情形，只留下正跳候选。两段拼起来就给出交点处的完整答案。下面把[单跳稿第 5.3 节](id_single.md)以单位负跳为基准的分部积分与一个加权 Jensen 不等式配合，只需初等函数在几个点上的值。

写 $`r=1+m=\langle1+x\rangle\ge0`$，$`R=e^C-1`$。用到的粗界为
```math
                 1.225<C<1.226,\qquad R<2.408 .
```

### 4.1　向左倾斜

由 (3) 丢弃非正项，并用 $`L(s)\le L_B(s)`$，有
```math
 \frac1h\le 1+J_Br,\qquad J_B=C I(B)<0.711,\qquad
                      \frac{RJ_B}C<1.40 .                              \tag{14}
```
为核对常数，在 (7) 的 $`I(B)`$ 中作代换 $`u=e^{-Bs}`$，并将 $`\exp(C(1-u)/B^2)`$ 展开为非负级数。逐项积分或逐次分部得到
```math
 J_B=\sum_{j\ge0}d_j,\qquad
 d_0=\frac B{1+B},\qquad
 d_j=d_{j-1}\frac C{C(1+B)+jB^2}.
```
将各比值中的 $`C`$ 换成 $`1.226`$ 只会增大它们。取前五项，从第六项起用公比 $`d_5/d_4`$ 的等比和，得上界小于 $`0.7104`$。

### 4.2　向右倾斜并减去单位负跳

对 $`s\ge0`$ 另记
```math
 \begin{aligned}
  M(s)&=\exp\{C(s-\langle f_{-s}\rangle)\},\qquad
  k_s(x)=\int_0^s e^{ux}\,du,\\
  y&=e^{-s},\qquad v=e^{Cy}-1,\qquad
  b_s(x)=(2+x)e^{s\min(x,0)} .
 \end{aligned}
```
这里 $`f_{-s}(x)=(e^{sx}-1-sx)/x^2`$。在 (4) 中取 $`t=s\ge0`$，两个区间上的指数不等式同时反向，给出
```math
 p'(s)\ge ph C M(s)\langle b_s\rangle,\qquad
 \frac Rh\ge \frac{1-p}{ph}
       \ge C\int_0^\infty M(s)\langle b_s\rangle ds .                   \tag{15}
```
因 $`x\ge-1`$，有 $`M(s)\le e^{C(1-y)}`$。将 $`M(s)v`$ 求导，注意 $`M(0)v(0)=R`$、$`M(s)v\to0`$，得到
```math
 \begin{aligned}
 C\int_0^\infty M(s)\langle b_s\rangle ds
    &= R+C\int_0^\infty M(s)\langle H_s\rangle ds,\\
 H_s(x)&=b_s(x)-y-v\,[k_s(x)-1+y].
 \end{aligned}                                                        \tag{16}
```
确实，$`M'=CM(1-\langle k_s\rangle)`$，$`v'=-Cy(1+v)`$，故
$`M\langle H_s\rangle=M\langle b_s\rangle+(Mv)'/C`$。先在有限区间上积分即可。

**核的下界。** 置
```math
 W(s)=
 \begin{cases}
 y(1+0.4s), &0\le s\le1,\\
 y(1+0.24s),&1<s\le2,\\
 0,&s>2 .
 \end{cases}
```
对每个 $`s\ge0`$ 和 $`-1\le x\le1`$，都有
```math
                         H_s(x)\ge (1+x)W(s).                          \tag{17}
```
为证明它，先记
```math
 w_1=y(1+s)-v(s-1+y),\qquad w_2=2-y-v(s-1+y).
```
由 $`v/y\le C/(1-Cy/2)`$，在 $`0\le s\le1`$ 取 $`\alpha=0.4`$，在 $`0\le s\le2`$ 取 $`\alpha=0.24`$，两种情况都有 $`w_1\ge y(1+\alpha s)`$。事实上只须验证
```math
 \left(1-\frac{1-\alpha}{C}\right)s+
                  \left(1+\frac{1-\alpha}2s\right)e^{-s}\le1 .
```
左端二阶导数为 $`e^{-s}[\alpha+(1-\alpha)s/2]\ge0`$，在零点等于 1，两个相应右端点的值分别小于 $`0.989`$ 和 $`0.999`$。这里 $`v/y`$ 的上界来自 $`j!\ge2^{j-1}`$。

在 $`-1\le x\le0`$ 记 $`u=1+x`$。则
```math
 b_s(x)-y\ge yu[1+(1+u)s],\qquad
 k_s(x)-1+y\le u(s-1+y),
```
前者用 $`e^{su}\ge1+su`$，后者用 $`k_s`$ 的凸性。因此 $`H_s(x)\ge u w_1`$，已覆盖 $`s\le2`$。若 $`s\ge2`$，则 $`y<1/7`$ 且 $`v/y<3/2`$。当 $`u\ge1/2`$，上面两式直接给出 $`H_s(x)\ge0`$。当 $`u\le1/2`$，改在 $`[-1,-1/2]`$ 上用割线，得 $`k_s(x)-1+y\le2u(1-e^{-s/2})^2\le2u`$，而 $`b_s(x)-y\ge3yu`$，仍得非负。

在 $`0\le x\le1`$，$`H_s(x)`$ 关于 $`x`$ 凹，只须看两端。零点已由前一段处理，亦即 $`H_s(0)=w_2\ge W(s)`$。在 1 处，
```math
 \frac{H_s(1)}2
   =\frac{3-y-(v/y)(1-y)^2}{2}
   \ge\frac{3-y-C(1-y)}2
   \ge y+0.4(1-y)\ge W(s),
```
这里用 $`1-Cy/2\ge1-y`$ 及 $`sy\le1-y`$。至此 (17) 得证。

### 4.3　一次加权平均封住整个区间

由 $`x\le B`$ 和 $`f_{-s}(x)`$ 递增，$`M(s)\ge\exp(C[s-f_{-s}(B)])`$。于是 (15) 至 (17) 给出
```math
 \frac Rh\ge R+Cr\int_0^2 W(s)\exp(C[s-f_{-s}(B)])\,ds .                \tag{18}
```
该积分严格大于 $`1.42`$。为此令
```math
 U=\int_0^2 W(s)ds,\quad V=\int_0^2 sW(s)ds,\quad
 Z=\int_0^2 e^{Bs} W(s)ds .
```
积分按概率测度 $`W(s)ds/U`$ 用 Jensen 不等式，下界为
```math
 U\exp\left(\frac CU\left[(1+1/B)V+(U-Z)/B^2\right]\right)
   >1.049\exp\left(\frac{1.225\cdot0.26}{1.05}\right)>1.42 .
```
这里用了 $`1.04950<U<1.05`$、$`V>0.77488`$、$`Z<1.38367`$。为便于手算，设
```math
 E_\ell(s,\alpha)=e^{-\ell s}
            \left[\frac{1+\alpha s}{\ell}+\frac{\alpha}{\ell^2}\right],
 \qquad
 Q(\ell)=E_\ell(0,0.4)-E_\ell(1,0.4)+E_\ell(1,0.24)-E_\ell(2,0.24).
```
直接积分得 $`U=Q(1)`$、$`V=-Q'(1)`$、$`Z=Q(0.65)`$。所有指数只需正参数至多为 2 的指数级数第 20 次和首个遗漏项的两倍作上界，负参数取倒数。

联立 (14)、(18)，若 $`r>0`$ 则 $`1.42<RJ_B/C<1.40`$，矛盾。故 $`r=0`$，由 $`x\ge-1`$ 得 $`\nu=\delta_{-1}`$。再由 (14) 得 $`h=1`$，恰为 (13)。证毕。
