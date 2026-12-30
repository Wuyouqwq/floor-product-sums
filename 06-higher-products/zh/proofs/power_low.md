# 幂预算交点的负向倾斜与矩比较

研究 [power_tail.md](power_tail.md) 第 12.2 节式 (35) 的额外极大者。下文用一条倾斜不等式把问题压缩到两个初等积分矩。先给任意 $`k\ge3,\ p\ge2`$ 可用的公式，随后核验参数范围。

## 1　交点参数

记 $`t=1/k,\ q=p-1`$。一次命中候选的低值、高值分别为 $`a=\ell,H`$，高值概率为 $`r`$。沿用交点参数 $`T`$，置
```math
\begin{aligned}
R&=1+T,\quad z=R^{-q},\quad g=1-t+tz,\quad m=kr=z/g,\\
a&=(1+tT)^{-1},\quad H=aR,\quad L=H-a,\quad
d=1-a=tL,\quad B=H-1=(1-t)L,\\
v&=a^q/g,\qquad P_*=1-(1-r)^k=v^k.
\end{aligned} \tag{1}
```
本文用 $`\mathcal L`$ 表示原文的对数矩 $`L`$，以免与支撑间隔混淆。设存在所述额外极大者，记其单项分布为 $`\mu`$，最大支撑为 $`A`$。其成功率为 $`P`$，并有
```math
\begin{gathered}
\mathbb E_\mu W^p=\mathbb E_\mu W^q=v,\qquad
A<H,\qquad 0<\mathcal L:=\mathbb E_\mu W^p\log W/v<\mathcal L_*,\\
\Pr(W_2+\dots+W_k+x\ge k)
=P(1-h+h x^p/v)\qquad(x\in\operatorname{supp}\mu),\\
(1-h)/h=\mathcal L/\eta,\qquad
H^p-A^p\ge(H^p-v)(1-h_*)\frac{\mathcal L_*-\mathcal L}{\mathcal L_*}.
\end{gathered} \tag{2}
```
星号始终表示一次命中候选的值，$`\eta=h_*\mathcal L_* /(1-h_*)`$。给 $`\mu`$ 作幂加权
```math
d\nu(x)=x^q\,d\mu(x)/v,\qquad \mathbb E_\nu W=1,\qquad
V=\operatorname{Var}_\nu W,\qquad
\delta=1-V/V_*.
```
于是 $`\mathcal L=\mathbb E_\nu W\log W`$。候选的 $`\nu_*`$ 在 $`H`$ 处质量为 $`t`$，故 $`V_*=Bd`$。严格凸性和 $`\mathcal L>0`$ 给 $`V>0`$，第 3 节将证 $`\delta>0`$。

## 2　倾斜导数

对 $`s\ge0`$ 置
```math
M_s=\mathbb E_\mu e^{-s(W-1)},\qquad
R_s=\frac1v\iint_{x>y}(x-y)y^p\big(e^{-s(y-1)}-e^{-s(x-1)}\big)\,d\mu(x)d\mu(y).
```
则
```math
\boxed{\quad \frac{\mathcal L}{V}\le k\eta\int_0^\infty M_s^{-k}
\left(1-\frac{R_s}{V M_s}\right)ds .\quad} \tag{3}
```

确实，令 $`P_s`$ 为单项分布改成 $`e^{-s(W-1)}d\mu/M_s`$ 时的成功率。用两个独立单项对协方差作对称化，若 $`S=\sum_{i=2}^k(W_i-1)`$ 仍按原分布抽取，则
```math
-P'_s=k M_s^{-k-1}
\iint_{x>y}(x-y)\mathbb E\big[
e^{-s(x+y-2+S)}{\bf1}_{\{1-x\le S<1-y\}}\big]d\mu(x)d\mu(y).
```
在指示函数非零时指数因子至多为 $`e^{-s(y-1)}`$。由 (2)，该事件的概率为 $`Ph(x^p-y^p)/v`$。于是
```math
-P_s'\le kPh M_s^{-k-1}
\iint_{x>y}(x-y)(x^p-y^p)e^{-s(y-1)}\,d\mu(x)d\mu(y)/v
=kPh M_s^{-k-1}(VM_s+M'_s-R_s).
```
最后一步把含 $`x^p`$ 的项补成全平面的积分，用了 $`\mathbb E_\mu W^{p+1}=v(1+V)`$。因 $`\mathbb E_\mu W\le v^{1/p}<1`$，$`M_s`$ 至少指数增长，$`0\le P_s\le M_s^{-k}\to0`$。积分并用 (2) 即得 (3)。对一次命中候选，接触式成立，翻转时 $`S=1-H`$，故 (3) 取等。

## 3　两个接触点的余项

设 $`\phi`$ 是待比较函数。令
```math
A_\phi(w)=\phi(w)-\phi(a)-\phi'(a)\frac{w^q-a^q}{qa^{q-1}},\qquad
\mathcal R_\phi(w)=A_\phi(w)-\frac{A_\phi(H)}{A_G(H)} A_G(w),
\qquad G(w)=w^p,\ E(w)=w^{p+1}.
```
在坐标 $`X=w^q`$ 中，$`G`$ 严格凸，$`A_G(H)>0`$。记 $`D_\phi=(d^2\phi/dX^2)/(d^2 G/dX^2)`$，视作 $`w`$ 的函数。因 $`\mu,\mu_*`$ 的 $`1,X,G`$ 三个积分相同，
```math
\mathbb E_\mu\mathcal R_\phi=\mathbb E_\mu\phi-\mathbb E_{\mu_*}\phi .
```
若 $`D_\phi`$ 严格递增，则 $`\mathcal R_\phi(w)<0`$ 对 $`0\le w<H,\ w\ne a`$ 成立。事实上余项在 $`a`$ 有二重零点，在 $`H`$ 有零点，二阶导数在 $`(a,H)`$ 有一个从负到正的变号点。先在 $`a`$ 左侧及其右邻域得负号，再用 Rolle 定理排除其余零点，包括连续延拓到 $`w=0`$ 的端点。并且 $`\mathcal R'_\phi(H)>0`$。

特别地 $`D_E=2(p+1)w/p`$。因此
```math
v(V_*-V)=-\mathbb E_\mu\mathcal R_E>0,
```
严格性来自 $`A<H`$ 及 $`\mathbb E_\nu W=1`$。又 $`D_{G\log w}=\log w+1+1/p`$，故 $`D_{G\log w-p E/(2(p+1)H)}`$ 在 $`(0,H)`$ 严格递增。得到
```math
\mathcal L_*-\mathcal L\ge \frac{p(V_*-V)}{2(p+1)H},
\qquad H-A\ge \xi\delta,\qquad
\xi=\frac{(1-v/H^p)(1-h_*)V_*}{2(p+1)\mathcal L_*}. \tag{4}
```
这里用了 (2) 和 $`H^p-A^p\le pH^{p-1}(H-A)`$。

以下令 $`\phi(w)=e^{-s(w-a)}`$，$`s>0`$。有
```math
D_\phi=\frac{s}p\,e^{-s(w-a)}w^{-q}(q-1+sw),
```
它作为 $`w`$ 的函数严格递减且严格凸，直接看作指数与两个非负系数的非增幂之积即可。置 $`c_s=-\mathcal R'_\phi(H)/\mathcal R'_E(H)>0`$。那么
```math
\mathcal R_\phi(w)+c_s\mathcal R_E(w)\ge0\qquad(0\le w\le H).
```
这是因为左端有两个二重零点 $`a,H`$，其对 $`X`$ 的二阶导数除以 $`G`$ 的二阶导数是 $`w`$ 的严格凸函数，故在 $`(a,H)`$ 中有两个零点，在它们之外为正。于是左端在 $`a`$ 的两侧为正，Rolle 定理仍排除任何多余零点。

令 $`u=Ls,\ b_u=e^{-u},\ g_u=1-r+r b_u`$，候选的 $`M_{*,s}=e^{ds}g_u`$。取期望得
```math
\frac{M_s}{M_{*,s}}\ge 1+\delta Y_u,\qquad
Y_u=\frac{vV_* c_s}{g_u}=\frac{t Z_u}{g_u}. \tag{5}
```
为便于核算，这里给出 $`Z_u`$ 的显式形式，直接将 $`A_\phi,A_G,A_E`$ 及其在 $`H`$ 的一阶导数代入即可。
```math
\begin{aligned}
N&=qT^2(2+T)-[(q+2)T^2+2T](1-z),\\
U_1&=R-(1+(q+1)T)z,\quad U_2=(qT+z-1)Rz,\quad U_3=pqT^2z,\\
Z_u&=\frac{(1-t)T}{gN}\big(U_1u+U_2u b_u-U_3(1-b_u)\big).
\end{aligned} \tag{6}
```
其中 $`qT+z-1>0`$ 源于 $`A_G(H)>0`$，且 $`N>0`$ 源于 $`\mathcal R'_E(H)>0`$。

## 4　加权两点差

在 $`x>y`$ 上定义概率测度
```math
d\Pi(x,y)=\frac{(x-y)^2}{V}\,d\nu(x)d\nu(y).
```
约定 $`f(x)=x\log x/(x-1)`$，在 $`0,1`$ 连续延拓。写 $`f[x,y]=(f(x)-f(y))/(x-y)`$，$`F(y)=f[H,y]`$。直接展开得
```math
\begin{aligned}
\frac{\mathcal L}{V}&=\mathbb E_\Pi f[x,y],\\
\frac{R_s}{V}&=v\mathbb E_\Pi\left[y x^{-q}
\int_0^s e^{-(x-1)b-(y-1)(s-b)}\,db\right],\\
\mathbb E_\Pi[(x-1)(y-1)]&=-V,\qquad
\mathbb E_\Pi(y-a)\le d-\frac V{A-1}\le d\delta .
\end{aligned} \tag{7}
```
第一式是 $`\operatorname{Cov}_\nu(W,f(W))=\mathcal L`$。最后一式用到 $`\mathbb E_\Pi[(A-x)(y-1)]\le0`$，这是固定 $`x`$ 后 $`(x-y)_+^2`$ 对 $`y`$ 非增且 $`\mathbb E_\nu y=1`$ 的结果。

由
```math
f[x,y]=\int_0^1\frac{1-b}{(1+(x-1)b)(1+(y-1)b)}\,db
```
可得
```math
\begin{gathered}
f[x,y]\ge F_0-D(y-a)+E_2(y-a)^2+C(H-A),\\
F_0=F(a),\qquad D=\frac{f'(a)-F_0}{L},\quad
E_2=\frac{f'(H)-F_0+DL}{L^2},\qquad C=-f''(H)/2 .
\end{gathered} \tag{8}
```
先将 $`x`$ 增大到 $`H`$，下降量至少为 $`C(H-x)`$。再在 $`y=a`$ 展开到一次，二次余项的系数随 $`y`$ 递减，故在 $`y=H`$ 取到下界 $`E_2`$。具体地，$`D,E_2,C`$ 各为下列函数在 $`[0,1]`$ 上的积分
```math
\frac{b(1-b)}{(1+Bb)(1-db)^2},\qquad
\frac{b^2(1-b)}{(1+Bb)^2(1-db)^2},\qquad
\frac{b(1-b)}{(1+Bb)^3}.
```
特别地 $`\mathcal L_*=V_* F_0`$。对 (7) 第二式也先将 $`x`$ 增大到 $`H`$，再用 $`e^{-(y-a)(s-b)}\ge1-(y-a)(s-b)`$，得到
```math
\frac{R_s}{V M_{*,s}}\ge \rho_u\,\mathbb E_\Pi
\left[\frac ya\left(1-\frac{D_u}{L}(y-a)\right)\right],
\quad \rho_u=\frac{m}{T}\frac{1-b_u}{g_u},\qquad D_u=\frac{u}{1-b_u}-1. \tag{9}
```

## 5　压成标量不等式

置 $`\pi=k\eta/L`$，$`\omega(u)=e^{-u}g_u^{-k}`$，$`X_u=M_s/M_{*,s}`$。以下积分都在 $`u\in(0,\infty)`$ 上。
```math
J=\pi\int\omega X_u^{-k}du,\qquad
I=\pi\int\omega X_u^{-k-1}\rho_u\,du,\qquad
Q=\pi\int\omega X_u^{-k-1}\rho_u\frac{D_u}{aL}\,du .
```
取 $`X_u=1`$ 给出 $`J_*,I_*,Q_*`$。候选在 (3)、(9) 同时取等，故
```math
F_0=J_*-I_*,\qquad
\xi=\frac{1-m/H}{2(p+1)(F_0+\pi/B)} . \tag{10}
```
后一式用了 $`\eta=tL\pi`$ 及 $`\mathcal L_*=BdF_0`$。下列三个简单条件在后面核验
```math
D>I_*/a,\qquad E_2\ge Q_*,\qquad
\frac{m}{aT(1-r)}\le\frac1{1+2t}. \tag{11}
```
由 $`X_u\ge1`$ 可知 $`I\le I_*,Q\le Q_*`$。将 (8)、(9) 代入 (3)，得到
```math
0\ge F_0+I-J+C(H-A)
+(-D+I/a-aQ)\mathbb E_\Pi(y-a)+(E_2-Q)\mathbb E_\Pi(y-a)^2 .
```
记 $`\beta_0=D-I_*/a+aQ_*>0`$。利用 (7)、(11)、$`0<\delta<1`$，以及 $`1+d/a=1/a`$，可得
```math
d\delta\beta_0\ge (J_*-J)-\frac{I_*-I}{a}+C(H-A). \tag{12}
```
这里仅将 $`Q`$ 放大到 $`Q_*`$，将 $`1+d\delta/a`$ 放大到 $`1/a`$。对 $`c=\rho_u/a`$，由 (11) 知 $`w^{-k}-c w^{-k-1}`$ 在 $`w\ge1`$ 上递减且凸。结合 (5) 和 $`0<\delta<1`$ 得
```math
(J_*-J)-\frac{I_*-I}{a}
\ \ge\ \delta\pi\int\omega\left\{
1-(1+Y_u)^{-k}-\frac{\rho_u}{a}\big[1-(1+Y_u)^{-k-1}\big]\right\}du . \tag{13}
```

## 6　只需两个初等矩

写
```math
\begin{gathered}
h_0=\frac{m}{aT(1-r)},\qquad
K=\min\{1,(1+m+m^2/2)(1-(1+t)h_0)\},\\
X=\int_0^\infty e^{-u}Z_u\,du,\qquad W_2=\int_0^\infty e^{-u}Z_u^2\,du .
\end{gathered}
```
这里 $`W_2`$ 仅指显式积分矩。本节给出的充分条件为 (11) 和
```math
\boxed{\qquad
\pi K\,\frac{X^2}{W_2+X/(1+(1-t)X/2)}+C\xi>d\beta_0 .
\qquad} \tag{14}
```
满足它们时，式 (2) 的额外极大者不存在。

证明如下。令 $`w=1-e^{-u}`$。因 $`1-b^{k+1}\le(1+t)(1-b^k)`$ 对 $`0\le b\le1`$ 成立，式 (13) 中除掉 $`\delta\pi e^{-u}`$ 后的被积函数至少为
```math
\frac{1-(r+(1+t)m/(aT))w}{(1-rw)^{k+1}}\,[1-(1+Y_u)^{-k}].
```
前一因子的导数与一个关于 $`w`$ 的递减仿射函数同号，故最小值在端点。又 $`(1-r)^{-k}\ge e^m\ge 1+m+m^2/2`$，故前一因子至少为 $`K>0`$。对后一因子用 $`Y_u\ge t Z_u`$ 及非负二项式前三项，得到
```math
1-(1+Y_u)^{-k}\ge D_0(Z_u),\qquad
D_0(z)=\frac{z+(1-t)z^2/2}{1+z+(1-t)z^2/2}.
```
在概率测度 $`e^{-u}du`$ 下用柯西不等式，继而用 $`z/(1+(1-t)z/2)`$ 的凹性，得到
```math
\int_0^\infty e^{-u}D_0(Z_u)\,du
\ \ge\ \frac{X^2}{\int_0^\infty e^{-u}Z_u^2/D_0(Z_u)\,du}
\ \ge\ \frac{X^2}{W_2+X/(1+(1-t)X/2)} .
```
结合 (12)、(13)、(4) 并约去 $`\delta`$，便与 (14) 矛盾。

为直接复算，置 $`b_0=(1-t)T/(gN)`$，由 (6) 得
```math
\begin{aligned}
X&=b_0(U_1+U_2/4-U_3/2),\\
W_2&=b_0^2\left(2U_1^2+2U_2^2/27+U_3^2/3
+U_1U_2/2-3U_1U_3/2-5U_2U_3/18\right).
\end{aligned} \tag{15}
```

**定理。** 在以下两个范围，交点满足 (11)、(14)，因而排除了 (2) 的额外极大者。
```math
\boxed{\quad k\ge6,\ p\ge2\qquad\text{或}\qquad k=3,4,5,\ p\ge4 .\quad} \tag{16}
```
对每个固定 $`k\ge6`$，这已由 [power_tail.md](power_tail.md) 第 12 节推出任意 $`p\ge2`$、任意预算下的完整两支公式及等号分类。对于 $`k=3,4,5`$，本定理单独给出的是最坏幂次的限制。[小样本稿](power_high.md) 已补足 $`2\le p\le4`$ 的核验，合并后同样得到全部 $`p\ge2`$ 的结论。

## 7　大幂次的直接估计

交点满足 $`\mathcal S=0`$，其中
```math
\begin{aligned}
\lambda(t,x)&=\log(1+tx)/t,\qquad \lambda(0,x)=x,\\
\mathcal P(t,m)&=1-\exp(\lambda(t,-m)),\\
\mathcal S&=\log(P_*/v^k)
=q\big(\lambda(t,T)-\log(1+T)\big)
 +(1-t)\lambda(t,z-1)+\log(\mathcal P(t,m)/m).
\end{aligned} \tag{17}
```
试探 $`T`$ 时，$`P_*`$ 在此式中取 $`1-(1-r)^k`$，$`v`$ 取 $`a^q/g`$。非零交点唯一，见 [power_tail.md](power_tail.md) 第 3.1 节。

设 $`q\ge64`$。我们先有
```math
\frac{1.4}{\sqrt q}<T<\frac{1.9}{\sqrt q} .
```
事实上
```math
\frac{\lambda(t,T)-\log(1+T)}{1-t}
=\int_0^T\frac{x\,dx}{(1+tx)(1+x)} .
```
对 $`T\ge1.4/\sqrt q`$，由 $`\log(1+x)\ge x/(1+x)`$ 得
$`z\le e^{-1.19\sqrt q}\le0.000075`$，且 $`qz\le0.0048`$。后两界只需代 $`q=64`$，再用单调性，$`e^{9.52}>1/0.000075`$ 可由前 21 项核验。在试探下端，$`\mathcal S/(1-t)\le0.98-(1-z)<0`$。在上端，首项除以 $`1-t`$ 后至少为 $`3.61/[2(1+0.2375/3)(1+0.2375)]>1.35`$。第二项的绝对值除以 $`1-t`$ 后至多 $`-\log(1-t)/t\le1+t/(2(1-t))\le1.25`$。最后一项的绝对值除以 $`1-t`$ 后至多 $`-\log(1-m/2)/(1-t)<0.001`$，这里用了 $`\mathcal P(t,m)\ge m-m^2/2`$ 及 $`m\le1.5z`$。由此得所需夹逼。

所以
```math
T<0.2375,\quad a>0.92,\quad m<0.000113,\quad
m/T<0.00065,\quad m/T^2<0.0037.
```
由 (8) 的积分表示，
```math
0.404<F_0<0.544,\qquad
0.13<D<0.198,\qquad E_2>0.054 .
```
因 $`g_u^{-k}\le(1-m)^{-1}`$、$`\rho_u<0.00066`$，由 (10) 得 $`0.40<\pi<0.55`$。故 $`I_*/a<0.0004`$，并有
```math
Q_*\le \frac{\pi m}{a^2T^2(1-m)(1-r)}
\int_0^\infty e^{-u}(u-1+e^{-u})\,du <0.0013 .
```
这就给出 (11)、$`\beta_0<0.2`$ 及 $`K>0.998`$。

再将 $`N`$ 改写为 $`qT^2(R+z)-2RT(1-z)`$。由 $`1.96<qT^2<3.61`$ 及以上各界，逐项有
```math
\begin{aligned}
1.485 R<N<3.611 R,\qquad
&0.998 R<U_1\le R,\qquad 0<U_2<0.002R,\quad 0<U_3<0.018R,\\
&0.276 T<b_0R\le T/1.485<0.16 .
\end{aligned}
```
此处 $`b_0=(1-r)T/N`$。于是 $`0.98 b_0 R u\le Z_u\le1.002 b_0R u`$，从而 $`X>0.27T`$，$`W_2/X<0.33`$。式 (14) 左侧第一项已大于 $`0.40\cdot0.998\cdot0.27T/1.33>0.08T`$，右侧小于 $`0.2T/3`$。这就完成了 $`q\ge64`$ 的证明。

## 8　紧参数区间的有理与区间核验

### 8.1　几项单调性

在 $`1\le q\le64`$ 上核验 (16)。程序将 $`3\le k\le15`$ 分列，$`k\ge16`$ 统一放进 $`0\le t\le1/16`$。每个闭矩形先给出两个正试探值 $`T_-,T_+`$，严格验证 $`\mathcal S(T_-)<0<\mathcal S(T_+)`$，从而夹住该矩形内所有交点。产生试探值的普通浮点计算不参与符号证明。

为说明试探值的严格检验，注意对固定 $`x`$，$`\lambda(t,x)`$ 随 $`t`$ 非增，且随 $`x`$ 递增。$`\mathcal P(t,m)/m`$ 随 $`t`$ 非减，随 $`m`$ 非增，后者因为 $`\mathcal P(t,\cdot)`$ 凹且在零点为零。固定 $`T`$ 时 $`z`$ 随 $`q`$ 递减，$`m=z/(1-t+tz)`$ 随 $`z,t`$ 递增。故在 (17) 中取下界时，可以分别采用以下各端点。

- 第一项取 $`q`$ 下端和 $`t`$ 上端，括号总是非负。
- 第二项取 $`1-t`$ 的上端，$`\lambda`$ 内取 $`t`$ 上端和 $`z`$ 下端。
- 最后一项取 $`t`$ 下端和 $`m`$ 上端。

取上界则反向。程序的 `side` 函数按此计算。

式 (8) 还表明 $`F_0,D,E_2`$ 随 $`B`$ 递减、随 $`d`$ 递增，$`C`$ 随 $`B`$ 递减。故只需对两个角点使用对数公式，包括 $`d=0`$ 的连续延拓。程序用 (15) 算出 $`X,W_2`$，并利用式 (14) 左侧分式随 $`X>0`$ 增大、随 $`W_2\ge0`$ 减小的性质。

### 8.2　无穷积分的余项

记 $`c_0=e_0=1`$，对于 $`j\ge1`$ 令
```math
c_j=\frac{m(1+(j-1)t)}j c_{j-1},\qquad
e_j=\frac{m(1+jt)}j e_{j-1},\qquad
\mathsf H_j=\sum_{i=1}^j\frac1i .
```
将 $`g_u^{-k},g_u^{-k-1}`$ 按 $`1-e^{-u}`$ 展开，在 $`[0,1]`$ 上逐项积分可得
```math
\begin{aligned}
J_*/\pi&=\sum_{j\ge0}\frac{c_j}{j+1},\\
I_*/\pi&=\frac mT\sum_{j\ge0}\frac{e_j}{j+2},\\
Q_*/\pi&=\frac m{aLT}\sum_{j\ge0}
 e_j\left(\frac{\mathsf H_{j+1}}{j+1}-\frac1{j+2}\right).
\end{aligned}
```
三条和式均非负，保留 $`j=0,\dots,15`$。核验时先要求 $`m\le1/2`$，因此 $`j\ge16`$ 时两条系数的后继比都小于 $`1/2`$，每条和式省去的部分均在 $`[0,2e_{16}]`$ 内。最后从 $`\pi=F_0/[(J_*-I_*)/\pi]`$ 得到 $`\pi`$ 的区间。

### 8.3　复核代码

仅用 Python 标准库。在正常启用断言的解释器下运行。`decimal` 的加、乘、除、自然对数和指数取最近值后都再向外放宽一格。线性运算中的精确零点直接保留，开启下溢异常，区间取负保持精度。闭区间的二分直接共享同一个十进制中点，因此即使中点并非精确平均也覆盖全部输入。`proposal` 中的近似函数只猜测试探值。核验成功必须由 `side` 的区间符号及 `good` 的各项严格不等式共同保证。

```python
from decimal import Decimal as D, getcontext, Underflow
from math import exp, log, log1p, expm1
getcontext().prec = 38
getcontext().traps[Underflow] = True

class I:
    def __init__(self,l,h=None):
        self.l, self.h = D(l), D(l if h is None else h)
        assert self.l <= self.h
    def __neg__(x): return I(-x.h,-x.l)
    def __add__(x,y):
        y = box(y)
        return wide(x.l+y.l,x.h+y.h)
    __radd__ = __add__
    def __sub__(x,y): return x+(-box(y))
    def __rsub__(x,y): return (-x)+y
    def __mul__(x,y):
        y = box(y)
        if x.l>=0 and y.l>=0: return wide(x.l*y.l,x.h*y.h)
        v = (x.l*y.l,x.l*y.h,x.h*y.l,x.h*y.h)
        return wide(min(v),max(v))
    __rmul__ = __mul__
    def inv(x):
        assert x.l>0
        return wide(1/x.h,1/x.l)
    def __truediv__(x,y): return x*box(y).inv()
    def __rtruediv__(x,y): return y*x.inv()
    def ln(x):
        assert x.l>0
        return wide(x.l.ln(),x.h.ln())
    def exp(x): return wide(x.l.exp(),x.h.exp())

def box(x): return x if isinstance(x,I) else I(x)
def wide(l,h): return I(l.next_minus() if l else 0, h.next_plus() if h else 0)
def ell(t,x): return (1+t*x).ln()/t if t.l else x

def proposal(q,t,low):
    a,b = (float(t.h),float(t.l)) if low else (float(t.l),float(t.h))
    i,j = (float(q.l),float(q.h)) if low else (float(q.h),float(q.l))
    def l(a,x): return log1p(a*x)/a if a else x
    x,y = .01,4.
    for _ in range(33):
        u = (x+y)/2
        z,w = exp(-j*log1p(u)),exp(-i*log1p(u))
        m = w/(1-a*(1-w))
        v = i*(l(a,u)-log1p(u))+(1-b)*l(a,z-1)+log(-expm1(l(b,-m))/m)
        if v>0: y=u
        else: x=u
    return D(str(y+1e-8 if low else x-1e-8))

def side(q,t,x,low):
    a,b = (I(t.h),I(t.l)) if low else (I(t.l),I(t.h))
    i,j = (I(q.l),I(q.h)) if low else (I(q.h),I(q.l))
    u = (1+x).ln()
    z,w = (-j*u).exp(),(-i*u).exp()
    m = w/(1-a*(1-w))
    s = i*(ell(a,x)-u)+(1-b)*ell(a,z-1)+((1-ell(b,-m).exp())/m).ln()
    return s.l>0 if low else s.h<0

def shape(B,d):
    x,y = (1+B).ln(),(1-d).ln()
    f = ((1+B)*x/B-((d-1)*y/d if d.l else 1))/(B+d)
    u = (((-d-y)/(d*d) if d.l else I(1)/2)-f)/(B+d)
    v = ((B-x)/(B*B)-f+u*(B+d))/((B+d)*(B+d))
    c = ((1+B)-1/(1+B)-2*x)/(2*B*B*B)
    return f,u,v,c

def series(m,t):
    J=H=Y=Z=I(0)
    c=e=I(1)
    for j in range(1,17):
        H = H+I(1)/j
        J,Y,Z = J+c/j,Y+e/(j+1),Z+e*(H/j-I(1)/(j+1))
        c,e = c*m*(1+(j-1)*t)/j,e*m*(1+j*t)/j
    err = I(0,(2*e).h)
    return J+err,Y+err,Z+err

def good(q,t):
    x,y = proposal(q,t,False),proposal(q,t,True)
    if x<=D('.01') or y>=4 or x>=y: return False
    T = I(x,y)
    R = 1+T
    z = (-q*R.ln()).exp()
    g = 1-t*(1-z)
    m = z/g
    if m.h>D('.5'): return False
    a = 1/(1+t*T)
    d = 1-a
    L = T*a
    B = (1-t)*L
    d = I(max(0,d.l),d.h)
    fl,dl,e,c = shape(I(B.h),I(d.l))
    fh,dh,_,_ = shape(I(B.l),I(d.h))
    F = I(fl.l,fh.h)
    U = I(dl.l,dh.h)
    J,Y,Z = series(m,t)
    Y,Z = m/T*Y,m/T/a/L*Z
    if F.l<=0 or (J-Y).l<=0: return False
    pi = F/(J-Y)
    if (U-pi*Y/a).l<=0 or (e-pi*Z).l<=0: return False
    h = m/a/T/(1-t*m)
    if ((1+2*t)*h).h>=1: return False
    K = min(1,((1+m+m*m/2)*(1-(1+t)*h)).l)
    beta = U-pi*Y/a+a*pi*Z
    xi = (1-m/(1+B))/2/(q+2)/(F+pi/B)
    N = q*T*T*(R+z)-2*R*T*(1-z)
    if N.l<=0: return False
    u,v,w = R-(1+(q+1)*T)*z,(q*T+z-1)*R*z,(q+1)*q*T*T*z
    b = (1-t)*T/g/N
    X = b*(u+v/4-w/2)
    W = b*b*(2*u*u+2*v*v/27+w*w/3+u*v/2-3*u*w/2-5*v*w/18)
    if X.l<=0 or W.h<=0 or c.l<=0 or xi.l<=0 or K<=0: return False
    X = I(X.l)
    gap = pi*K*X*X/(W.h+X/(1+(1-t)*X/2))+c*xi-d*beta
    if gap.l<=0: return False
    return side(q,t,I(x),False) and side(q,t,I(y),True)

def count(q,t,n=0):
    assert n<40
    if good(q,t): return 1
    if q.h-q.l>=(q.h+q.l)*(t.h-t.l):
        u = (q.l+q.h)/2
        return count(I(q.l,u),t,n+1)+count(I(u,q.h),t,n+1)
    u = (t.l+t.h)/2
    return count(q,I(t.l,u),n+1)+count(q,I(u,t.h),n+1)

for k in range(3,17):
    t = I(1)/k
    if k==16: t=I(0,t.h)
    print(k,count(I(3 if k<6 else 1,64),t),flush=True)
```

按 $`k=3,\dots,15`$ 顺序，通过核验的叶矩形数分别为
```math
76,\ 46,\ 39,\ 250,\ 158,\ 128,\ 109,\ 100,\ 90,\ 83,\ 77,\ 71,\ 68 .
```
$`0\le t\le1/16`$ 的最后一行通过 $`2853`$ 个叶矩形，完成 (16) 的证明。
