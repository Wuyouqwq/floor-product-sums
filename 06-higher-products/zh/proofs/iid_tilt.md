# 有限个独立同分布变量的反向倾斜与三阶矩界

[交点归约与记号](iid_small.md) · [无穷可分极限的倾斜方法](id_single.md)

本稿给出有限 $`n`$ 的显式三阶矩约束。它控制任意支撑，不要求最优分布是离散的。系数只用基本运算、整数次幂和平方根。关键是把倾斜后的导数写成两个独立样本之间的差，再控制较小样本的分布。第 7 节另给出一个普适的二点降维定理，能将其中一个系数改进到最优值。

**最短阅读顺序。** 要验证交点处的两种可能，可以按以下次序阅读。

1. 大取值分支先读本稿第 1 节、第 7 节和第 2.1 节的恒等式 (5)，再读第 2.4 节及第 3 至 5 节。全程用 $`K_{\rm opt}`$。由第 7.3 节的一元比值在 $`u=1`$ 的值及 $`u(2-b-u)\le1`$，直接有 $`B/(1+T)\le K_{\rm opt}\le1/T<1`$，可略过第 4、5 节对原系数 $`K`$ 上下界的计算。然后接[大取值分支](iid_high.md)第 1 至 3 节、第 5 节开头的系数公式及第 6 节。
2. 小取值分支只需[小取值稿](iid_low.md)第 2 至 3 节、[交点范围](iid_high.md)第 6.1 节，再读本稿第 8 至 11 节。后者对 $`n\ge3`$ 使用同一条直线分开两个积分。两支恰在 $`A=0.4+1.4c`$ 处衔接。

## 1　结论

取 $`n\ge2`$，令 $`X_i`$ 独立同分布，公共分布为 $`\mu`$，满足 $`\mathbb E X_i=0`$、$`\mathbb E X_i^2=c=C/n>0`$。置
```math
 S_j=\sum_{i=1}^j X_i,\qquad p=\Pr(S_n\ge C),\qquad D(x)=x(2+x).
```
记 $`T>0`$ 满足 $`C=T^2/(1+T-1/n)`$，再置
```math
 b=\frac cT,\quad B=1-b,\quad g=T+b,\quad
 r=\frac b{T+b}=\frac1{n(1+T)},\quad
 p_*=1-(1-r)^n,\quad h_*=\frac{1-p_*}{p_*[D(T)-c]} .
```
正跳候选的两个取值为 $`T,-b`$，概率为 $`r,1-r`$。因为 $`T-(n-1)b=C`$，它在至少一次取到 $`T`$ 时恰好通过，所以通过率为 $`p_*`$。

以下假设 $`\mu`$ 支撑在 $`[-1,T]`$，且对某个 $`h>0`$ 有
```math
 F(x):=\Pr(S_{n-1}\ge C-x)
   =p[1+h(D(x)-c)]\qquad(\mu\text{ 几乎处处}).
 \tag{1}
```
[交点归约稿](iid_small.md)给出最优分布的这些性质在相应区间的证明。本稿只用支撑上的等式。设 $`p>0`$，定义
```math
 \tau=\frac{\mathbb E X_i^3}{c},\qquad
 \Delta=T-b-\tau
   =\frac1c\mathbb E[(T-X_i)(X_i+b)^2]\ge0 .
```
$`\Delta=0`$ 恰好对应正跳候选。

在 $`x>y`$ 上引入概率测度
```math
 d\nu(x,y)=\frac{(x-y)^2}{c}\,d\mu(x)d\mu(y),
 \qquad \langle f\rangle=\int f(x,y)\,d\nu(x,y).
```
由对称性，$`\langle1\rangle=1`$，$`\langle x+y\rangle=\tau`$，$`\langle xy\rangle=-c`$。

**定理一。** 设 $`T\ge9/5`$。定义
```math
 \begin{aligned}
 P&=2B/g,\qquad L=1+\sqrt{1+P},\\
 \eta&=\frac{B+\sqrt{B^2+L(2Bb+bgL)}}L,\qquad K=\frac{P(b+\eta)}L,\\
 L_0&=\frac{(T+2-b)^2/4-B^2}{g},\qquad
 M_0=\frac{C(1-r)^{-n}}{Tg^2},\\
 J&=\frac{nT}{n-1}\big[(1-r)^{1-n}-1\big],\qquad
 Z=J-(1-J)K-\frac12 bL_0 M_0 .
 \end{aligned}
 \tag{2}
```
则 $`Z>0`$，而且
```math
 \boxed{\quad
 \langle D(y)\rangle\ge D(-b)-K\Delta,\qquad
 \frac1h\le\frac1{h_*}-Z\Delta .
 \quad}
 \tag{3}
```
特别地 $`h\ge h_*`$，等号恰在正跳候选上成立。记 $`\theta=1-h_*/h`$，则
```math
 \boxed{\displaystyle \Delta\le K_\theta\theta,\qquad
 K_\theta=\frac1{h_*Z}.}
 \tag{4}
```
式 (3) 的第一个不等式只需矩条件和支撑条件。

## 2　较小样本的二次函数

### 2.1　把误差改写成割线斜率

以下 $`X`$ 表示单个样本。令
```math
 G(u)=\mathbb E(X-u)_+^2,\qquad
 H(u)=\frac{2+u-b}{T-u}G(u)\qquad (-1\le u<T),
```
且 $`H(T)=0`$。对 $`\mu`$ 积分时，$`T`$ 处的商总是与 $`T-u`$ 相乘。直接由 $`\nu`$ 的定义，
```math
 \begin{aligned}
 c[\langle D(y)\rangle-D(-b)]
 &=\mathbb E[(X+b)(T-X)H(X)]\\
 &=\mathbb E\left[(X+b)^2(T-X)
       \frac{H(X)-H(-b)}{X+b}\right].
 \end{aligned}
 \tag{5}
```
这里 $`\mathbb E[(X+b)(T-X)]=0`$，在 $`X=-b`$ 处的贡献按零计。只须证明每个割线斜率至少为 $`-K`$。

### 2.2　一个二次上界

令 $`d=-b-u\in(-g,B]`$，略去 $`d=0`$。记 $`P_d=(2B-d)/(g+d)`$，则 $`P_0=P`$。令 $`Y=X+b`$，有 $`\mathbb E Y=b,\ \mathbb E Y^2=bg`$。所需控制的负斜率为
```math
 \frac{H(u)-H(-b)}d
 =\mathbb E\frac{P_d(Y+d)_+^2-PY_+^2}{d}.
```
对任意 $`v>0`$ 且 $`v\ge d`$，有逐点不等式
```math
 \frac{P_d(Y+d)_+^2-PY_+^2}{d}
 \ \le\ \frac{P(Y+v)^2}{2v-d+(1+P)v^2/(2B-d)} .
 \tag{6}
```
确实，两个正部均起作用时，左边为 $`P_d(2Y+d)-eY^2`$，其中 $`e=(1+P)/(g+d)`$ 且 $`P_d+ed=P`$。用正数 $`2v-d+ev^2/P_d`$ 同乘两侧后，右边减左边等于
```math
 \frac{[(P_d+ev)Y-P_d(v-d)]^2}{P_d}.
```
两个正部都为零时结论显然。若 $`d>0`$ 且 $`-d\le Y\le0`$，则 $`(Y+d)/(Y+v)`$ 不超过在 0 处的值。若 $`d<0`$ 且 $`0\le Y\le-d`$，则 $`Y/(Y+v)`$ 不超过在 $`-d`$ 处的值。因此只出现一个正部时也成立，分母为零的端点直接代入即可。

### 2.3　消去割线的位置

当 $`d\le\eta`$ 时，在式 (6) 中取 $`v=\eta`$。由算术几何平均，
```math
 2v-d+\frac{(1+P)v^2}{2B-d}
 \ge 2(Lv-B).
```
所以取期望后上界为
```math
 \frac{P(bg+2b\eta+\eta^2)}{2(L\eta-B)}
 =\frac{P(b+\eta)}L=K ,
```
其中用了 $`L\eta^2-2B\eta-2Bb-bgL=0`$。

当 $`d>\eta`$ 时取 $`v=d`$，式 (6) 给出的上界化为
```math
 \frac{2B-d}{g+d}\left(d+2b+\frac{bg}{d}\right).
```
此式在 $`d\ge\eta`$ 的范围内递减。事实上 $`d(2B-d)/(g+d)`$ 在 $`d\ge g(\sqrt{1+P}-1)=2B/L`$ 时递减，且 $`\eta\ge2B/L`$，其余两项也都递减。故结果不超过 $`d=\eta`$ 时的上界，已知至多为 $`K`$。式 (5) 给出 (3) 的第一个不等式。

### 2.4　再多乘一个一次因子

稍后还需
```math
 \boxed{\displaystyle
 \langle(1+y)^2(y+b)\rangle\le b L_0\Delta.}
 \tag{7}
```
与 (5) 同理，只需估计 $`H_1(u)=(1+u)^2G(u)/(T-u)`$ 对 $`-b`$ 的割线斜率上界。注意
```math
 Q(u)=\frac{G(u)}{(T-u)^2}
```
在 $`u<T`$ 上递减，因为对每个 $`X\le T`$，$`(X-u)_+/(T-u)`$ 都递减。又 $`Q(-b)\le b/g`$。写 $`H_1(u)=(1+u)^2(T-u)Q(u)`$，割线斜率至多为
```math
 Q(-b)\frac{(1+u)^2(T-u)-B^2g}{u+b}
 =Q(-b)[(T-u)(2+u-b)-B^2]\le bL_0 .
```
最后一步使用 $`(T-u)(2+u-b)\le(T+2-b)^2/4`$。这就证明了式 (7)。

## 3　将反向倾斜化为双样本积分

对 $`s\ge0`$ 写
```math
 M(s)=\mathbb E e^{-sX},\qquad
 \mathcal L(s)=e^{-Cs}M(s)^{-n},\qquad
 k_s(x,y)=\frac{e^{-sy}-e^{-sx}}{x-y},\qquad
 W_s=\langle(1+y)^2 k_s(x,y)\rangle .
```
按 $`e^{-sX}/M(s)`$ 倾斜单项分布，记新通过率为 $`p(s)`$。所有样本仍然独立同分布。由分布有界，逐项微分没有问题。记 $`F_s(x)=\Pr_s(S_{n-1}\ge C-x)`$，对一个坐标的协方差作对称化，得
```math
 -p'(s)=n\int_{x>y}(x-y)[F_s(x)-F_s(y)]\,
             \frac{e^{-s(x+y)}}{M(s)^2}d\mu(x)d\mu(y).
```
在 $`C-x\le S_{n-1}<C-y`$ 上有 $`S_{n-1}+x+y\ge C+y`$。把其余 $`n-1`$ 项还原到原测度，再用 (1)，得到
```math
 -p'(s)\le ph C\,\frac{\mathcal L(s)}{M(s)}
                      \langle(2+x+y)e^{-sy}\rangle .
 \tag{8}
```

接下来只用四个双点恒等式。记 $`\ell_s=e^{-sy}+y k_s`$，则
```math
 \begin{aligned}
 \langle\ell_s\rangle&=M(s),&
 \langle(2+x+y)\ell_s\rangle&=(2+\tau)M(s),\\
 \langle k_s\rangle&=M'(s)/c,&
 \langle xy k_s\rangle&=-c\langle k_s\rangle .
 \end{aligned}
 \tag{9}
```
例如 $`\ell_s=(x e^{-sy}-y e^{-sx})/(x-y)`$，故乘以 $`(x+y)(x-y)^2`$ 并对称积分后，结果为 $`\mathbb E X^3\cdot M(s)-\mathbb E X\cdot\mathbb E[X^2e^{-sX}]`$，恰为 $`c\tau M(s)`$。最后一式同样把分母消去后用 $`\mathbb E X=0`$。于是
```math
 \begin{aligned}
 \langle(2+x+y)e^{-sy}\rangle
  &=(2+\tau)M(s)+(1+c)\langle k_s\rangle-W_s,\\
 -\mathcal L'(s)&=C\mathcal L(s)(1+\langle k_s\rangle/M(s)).
 \end{aligned}
```
$`\mathcal L(0)=1`$，因 $`M(s)\ge1`$，有 $`\mathcal L(\infty)=0`$。又 $`p(s)\le\mathcal L(s)`$，所以积分式 (8)，消去全导数项，得到
```math
 \boxed{\displaystyle
 \frac1h\le1+c+C\int_0^\infty
       \mathcal L(s)\left(U-\frac{W_s}{M(s)}\right)ds,\qquad
 U=1+\tau-c.}
 \tag{10}
```
这里 $`U\ge0`$，因为 $`cU=\mathbb E[(1+X)(X-c)^2]`$。即使支撑有无穷多个点，上述积分也收敛，因为 $`0\le W_s\le(1+T)^2\langle k_s\rangle`$。

## 4　与正跳候选逐点比较

给正跳候选对应的量加下标 $`*`$。若 $`z=e^{-gs}`$，则
```math
 M_*=e^{bs}(1-r+rz),\qquad
 \mathcal L_*=\frac z{(1-r+rz)^n},\qquad
 k_*=k_s(T,-b)=e^{bs}\frac{1-z}g .
```
特别地 $`d_*=k_*/M_*\le(1-z)/T\le1/T`$，且
```math
 U_*=(1+T)B,\qquad U=U_*-\Delta .
```

**矩母函数的方向。** 对 $`s\ge0`$，有 $`M(s)\ge M_*(s)`$。具体地，取一个二次多项式，使它与 $`e^{-su}`$ 在 $`u=-b`$ 处函数值及导数相同，并在 $`u=T`$ 处函数值相同。三阶插值余项为 $`(u+b)^2(u-T)`$ 乘上三阶导数在某个中间点的值再除以 6，故在 $`u\le T`$ 时非负。两个分布的前两阶矩相同，比较期望即可。

**核的方向。** 对 $`s>0`$ 令
```math
 \alpha_s=\frac{\int_0^s(s-t)e^{-gt}dt}{\int_0^s e^{-gt}dt},
 \qquad (1-z)\alpha_s=s-\frac{1-z}g,
```
并令 $`\alpha_0=0`$。由于 $`x\le T`$，
```math
 k_s(x,y)=\int_0^s e^{-t x-(s-t)y}dt
 \ \ge\ e^{bs}\int_0^s e^{-gt}[1-(s-t)(y+b)]dt .
```
乘 $`(1+y)^2`$ 并取期望，用 (3) 第一式及 (7)，得到
```math
 W_s\ge k_* Q_s,\qquad
 Q_s=B^2-(K+\alpha_s b L_0)\Delta.
 \tag{11}
```

**处理额外的分母。** 先说明 $`K\ge B/(1+T)`$。因为 $`\eta\ge2B/L`$，写 $`v=L-1=\sqrt{1+P}`$，只需
```math
 2(1+T)(b+2B/L)\ge gL .
```
代入 $`2(1+T)=g(1+v^2)`$，左边减右边恰为 $`g(v-1)[v-1+b(1+v^2)]/(1+v)>0`$。故 $`Q_s\le B^2 U/U_*`$。令 $`w=M/M_*\ge1`$。由式 (11)，
```math
 \mathcal L\left(U-\frac{W_s}{M}\right)
 \le\mathcal L_*\,w^{-n}\left(U-\frac{Q_s d_*}w\right)
 \le\mathcal L_*(U-Q_s d_*).
 \tag{12}
```
最后一步对 $`w`$ 求导即可。$`Q_s\le0`$ 时直接成立，而 $`Q_s>0`$ 时，
```math
 (1+1/n)Q_s d_*\le\frac{(1+1/n)B}{T(1+T)}U\le U .
```
这一步保留了有限 $`n`$ 的归一化因子。

## 5　三次矩的系数

用 $`z=e^{-gs}`$ 代换，
```math
 C\int_0^\infty\mathcal L_*\,ds
  =\frac Cg\int_0^1(1-r+rz)^{-n}dz=J,\qquad
 C\int_0^\infty\mathcal L_*d_*\,ds=1-J,
```
第二式由 $`-\mathcal L_*'=C\mathcal L_*(1+d_*)`$ 得到。又由 $`d_*\le(1-z)/T`$，
```math
 \begin{aligned}
 C\int_0^\infty\mathcal L_*d_*\alpha_s\,ds
 &\le\frac{C(1-r)^{-n}}T
    \int_0^\infty e^{-gs}\left(s-\frac{1-e^{-gs}}g\right)ds
 =M_0/2 .
 \end{aligned}
```
把式 (12) 代回 (10) 后逐项积分，得
```math
 \frac1h\le1+c+JU_*-(1-J)B^2-Z\Delta .
```
这里的常数项正好是
```math
 (2+T-b)(b+JB)
  =(2+T-b)T[(1-r)^{-n}-1]=\frac1{h_*},
```
其中用了 $`nB/(n-1)=1/(1-r)`$。这就得到式 (3)。

最后验证 $`Z>0`$。由于 $`T\ge9/5`$、$`b<1/n\le1/2`$，有
```math
 \eta\le2B/L+\sqrt{2Bb/L+bg}\le B+\sqrt{b(1+T)} .
```
从而
```math
 K\le \frac{B}{g}\big(1+\sqrt{b(1+T)}\big)
 \le\frac{1+2\sqrt{1+T}/(3\sqrt3)}{T}<1 .
```
最后一步用 $`(1-b)\sqrt b\le2/(3\sqrt3)`$。又 $`J\ge nTr=T/(1+T)`$，所以 $`J-(1-J)K\ge(T-1)/(T+1)\ge2/7`$。由于 $`(1-r)^n\ge1-nr=T/(1+T)`$，$`C\le T`$，$`L_0\le(T+2)^2/(4T)`$，
```math
 b L_0 M_0/2
 \le\frac{(1+T)(T+2)^2}{16T^4}<\frac14 .
```
右端的有理函数在 $`T\ge9/5`$ 上递减。故 $`Z>0`$，式 (4) 及定理一得证。

## 6　与交点常数的衔接

式 (2) 不需要求积分。在两条二点曲线的交点 $`C=C_n`$，可按[交点归约稿](iid_small.md)的式 (2) 确定 $`T`$，从而直接代入。下表仅作数值定位，证明可用原式作有理区间运算。

| $`n`$ | $`K`$ | $`K_\theta`$ |
|---:|---:|---:|
| 3 | 0.43542 | 4.70877 |
| 4 | 0.43779 | 4.65428 |
| 5 | 0.43333 | 4.60811 |
| 6 | 0.42770 | 4.57163 |
| 8 | 0.41741 | 4.51945 |
| 10 | 0.40932 | 4.48452 |
| 20 | 0.38815 | 4.40594 |
| 100 | 0.36531 | 4.33367 |

当 $`n\to\infty`$ 且 $`T`$ 保持在正的紧区间，$`b\to0`$、$`K\to 2(1+T-\sqrt{T(T+2)})`$（若 $`T`$ 也变化，此处理解为差趋于零），$`J`$ 与 $`T(e^{1/(1+T)}-1)`$ 的差也趋于零，式 (3) 连到[无穷可分情形的三阶矩估计](id_tilt.md)。

## 7　一个精确的二点降维定理

式 (3) 里的第一个系数可以改成最优值。下面的方法也适用于其他函数，并说明为什么只看二点分布就够了。这里不使用接触式。

**定理二。** 给定 $`T>0,\ 0<c\le T`$，令 $`\mu`$ 遍历 $`[-1,T]`$ 上均值 0、方差 $`c`$ 的概率分布。照第 1 节取 $`\nu,\tau`$。设 $`f`$ 在该区间三次连续可微，且
```math
 f'\ge0,\qquad f''\ge0,\qquad f'''\le0.
```
则对任意实数 $`\lambda`$，
```math
 \boxed{\displaystyle
 \min_\mu\{\langle f(y)\rangle+\lambda\tau\}
 =\min_{c/T\le u\le1}\{f(-u)+\lambda(c/u-u)\}.}
 \tag{13}
```
若 $`f'`$ 与 $`f''`$ 在开区间内严格为正，每个最小点都是一个二点分布。

### 7.1　先减到三个点

对 $`j=0,1,2`$ 写
```math
 R_j(s)=\int_{x>s}(x-s)^j\,d\mu(x).
```
逐层积分 $`f(y)=f(-1)+\int_{-1}^y f'(s)ds`$，得到
```math
 c\langle f(y)\rangle=
 cf(-1)+\int_{-1}^T f'(s)[R_0(s)R_2(s)-R_1(s)^2]\,ds .
```
这里括号内恰为 $`x>y>s`$ 区域上 $`(x-y)^2`$ 对乘积测度的积分。利用几乎处处成立的 $`R_1'=-R_0,\ R_2'=-2R_1`$，作两次分部积分，
```math
 \begin{aligned}
 c\langle f(y)\rangle
 &=cf(-1)+f'(-1)(1+c)+\tfrac14 f''(-1)(1+c)^2\\
 &\quad+\int_{-1}^T
   \left[\tfrac14 f'''(s)R_2(s)^2-3 f'(s)R_1(s)^2\right]ds .
 \end{aligned}
 \tag{14}
```
因 $`R_1,R_2`$ 对分布线性，故这是 $`\mu`$ 的凹泛函。若 $`f'>0`$ 在内部成立，则严格凹，因为连续函数 $`R_1`$ 的右导数给出尾概率的负值，唯一确定整个分布。

先设 $`f',f''`$ 在开区间内严格为正。式 (13) 左侧的最小点存在，因为支撑紧，矩约束闭，泛函连续。若最小点的支撑至少四点，取四个两两不交、质量为正的小邻域。可取这四处限制测度的一个非平凡线性组合，使它的第 0、1、2 阶矩全为零。在原分布上加减这个组合的充分小倍数，得到两个不同的可行分布，而其平均为原分布。这违背严格凹性。因此每个最小点至多三点。

### 7.2　移动中间点

若支撑有三个点，记为 $`-u<t<v`$，其中 $`u,v>0`$。三个概率由前两矩唯一确定。对 $`(X+u)(v-X)`$ 取期望可知 $`uv>c`$。保持 $`u,v`$ 固定，中间点的可行范围是 $`[-c/v,c/u]`$，因为三个概率分别为
```math
 \frac{c+tv}{(u+t)(u+v)},\qquad
 \frac{uv-c}{(u+t)(v-t)},\qquad
 \frac{c-ut}{(u+v)(v-t)} .
```
记 $`q=(uv-c)/c>0`$。只有样本对 $`(v,t)`$ 的较小者不为 $`-u`$，故
```math
 \langle f(y)\rangle
 =f(-u)+\frac{q(c-ut)}{u+v}\,
       \frac{f(t)-f(-u)}{t+u},\qquad
 \tau=v-u-qt .
 \tag{15}
```
后式也可对 $`(X+u)(X-t)(X-v)=0`$ 取期望得到。由
```math
 \frac{f(t)-f(-u)}{t+u}=\int_0^1 f'(-u+w(t+u))\,dw
```
知这个割线斜率关于 $`t`$ 严格递增且凹。乘上非负递减的一次函数 $`c-ut`$ 就得到严格凹函数。加上关于 $`t`$ 的一次项 $`\lambda\tau`$ 后仍然严格凹，所以最小点不能在内部。两端都退化成二点分布，恰为 $`-u',c/u'`$ 的形式，证毕。对非严格的导数条件，先给 $`f`$ 加上 $`\epsilon(2+s)^2`$，再令 $`\epsilon\downarrow0`$ 即得一般式 (13)。

### 7.3　式 (3) 的最优系数

回到第 1 节的参数，取 $`f=D`$。如果只要求矩条件与支撑条件，那么
```math
 \boxed{\displaystyle
 \langle D(y)\rangle\ge D(-b)-K_{\rm opt}\Delta,\qquad
 K_{\rm opt}=(\sqrt{T+2-b}-\sqrt T)^2 .}
 \tag{16}
```
确实，对右端移项后用式 (13) 取 $`\lambda=-K_{\rm opt}`$，只须检验 $`-u,c/u`$ 的二点分布。若 $`u=b`$，则 $`\Delta=0`$。其余情况，
```math
 \frac{D(-b)-D(-u)}{T-b-c/u+u}
  =\frac{u(2-b-u)}{T+u}\qquad (b<u\le1).
```
在 $`T\ge9/5`$、$`b<1/2`$ 时，唯一最大点
$`u_0=\sqrt{T(T+2-b)}-T`$ 严格介于 $`b`$ 与 1 之间。其函数值即为 $`K_{\rm opt}`$，故系数不能再小。式 (16) 只在 $`u=b`$ 或 $`u=u_0`$ 对应的这两个分布取等。

在定理一式 (2) 至 (4) 中可以同时用 $`K_{\rm opt}`$ 代替 $`K`$，其余参数原样保留。因在 $`u=1`$ 处的比值为 $`B/(1+T)`$，故第 4 节所需的下界仍然成立。又 $`K_{\rm opt}\le K`$，从而 $`Z`$ 只会提高。这个替换给出一条不依赖第 2.1 至 2.3 节的证明。在 $`n=3,4,5`$ 的交点处，相应的 $`K_\theta`$ 分别约为 $`4.48886,4.45902,4.43637`$。

## 8　小取值分支的解析证明

接下来给出和[大取值分支第 6 节](iid_high.md)配对的证明。它只使用[小取值稿](iid_low.md)第 2 至 3 节的恒等式与凸性归约，后面的区间积分和程序证书都可以省去。这里符号 $`B`$ 改用小取值稿的含义，即平移后单项的给定上界。

**定理三。** 取 $`n\ge3`$，$`C=C_n`$ 为[交点稿](iid_small.md)式 (2) 确定的交点，$`c=C/n`$。假设有第 1 节的支撑等式 (1)，$`p\ge (1+c)^{-n}`$，且
```math
 \operatorname{supp}\mu\subset[-1,\,0.4+1.4c].
```
那么
```math
 \boxed{\qquad\mu=\frac{c}{1+c}\delta_{-1}+\frac1{1+c}\delta_c .\qquad}
 \tag{17}
```

### 8.1　积分归约

令
```math
 q=(1+c)^{-1},\quad a=cq,\quad R=(1+c)^n-1,\quad
 Y=q(X-c),\quad B=2/5,\quad M(s)=\mathbb E e^{sY}.
```
此时 $`Y\in[-1,B]`$，$`\mathbb E Y=-a`$，$`\mathbb E Y^2=a`$。对 $`s\ge0`$ 记
```math
 v=e^{-s},\quad\beta=(1+cv)^{n-1},\quad
 G=s-1+v,\quad f=\frac{e^{Bs}-1-Bs}{B^2},\quad
 g=\frac{Bf+G}{1+B}.
```
取随 $`s`$ 变化的切点 $`d\ge0`$，置
```math
 \begin{aligned}
 E&=(e^{ds}-1)/d,\qquad Q=s e^{ds}-E,\\
 K_0&=E-\left(1+\frac{d}{1+B}\right)Q,\\
 K_1&=\left(1+\frac{q}{1+B}\right)E
       +\left(1+\frac{d}{1+B}\right)\left(\frac qd-1\right)Q.
 \end{aligned}
```
$`d=0`$ 时连续延拓得到 $`K_0=s`$、$`K_1=(1+5q/7)s+qs^2/2`$。写
```math
 \begin{aligned}
 h_0(s)&=1+qK_0-q\frac{\beta-1}{v}[1-(1+s)v]-a\beta G,\\
 h_1(s)&=1+qK_1-q\frac{\beta-1}{v}g-a\beta f .
 \end{aligned}
```
这两个函数乘上 $`v`$，恰为小取值稿式 (10) 的 $`H_0,H_1`$。该稿第 2 至 3 节只用到了支撑上的接触等式、$`h>0`$、通过率下界与给定的支撑区间。因此由该稿式 (7) 至 (11)，这里只须证明
```math
 \boxed{\quad
 \int_0^\infty v h_i(s)M(s)^{-n-1}\,ds
     >R\int_0^\infty M(-s)^{-n}\,ds \quad (i=0,1).
 \quad} \tag{18}
```
切点的选取先于该稿中标量 $`Z`$ 的端点比较，故可依赖于 $`s`$。下文在 $`s\le5/2`$ 取 $`d=0`$，其余取 $`d=1/5`$。

### 8.2　参数范围

令 $`z=1/n`$，$`l=1.8785748`$，$`u_0=1.8785749`$。由[交点的统一估计](iid_high.md)第 6.1 节式 (12)，
```math
 l+0.30z<T<u_0+0.3225z .
```
这条估计只用交点方程。以下用到
```math
 \begin{gathered}
 c<1/2,\quad C+c<2,\quad C-c<1.226,\quad R<2.408-0.1c,\\
 C_0:=1.225+0.51c<C<\bar C:=1.226+0.6c .
 \end{gathered}                                                \tag{19}
```
先由 $`T<1.987`$ 和 $`C=T^2/(1+T-z)`$ 得 $`C<1.5`$，故 $`c<1/2`$、$`C+c<2`$。由同一公式验证第二行，只须
```math
 \begin{aligned}
 (1-0.51z)(l+0.30z)^2-1.225(1+l-0.70z)&>0,\\
 (1-0.6z)(u_0+0.35z)^2-1.226(1+u_0-0.65z)&<0.
 \end{aligned}
```
第一式左端是凹函数，在 $`0,1/3`$ 两端为正。第二式左端的四个系数全负。于是也有 $`C-c<1.226`$。

在交点处 $`1+1/R=(1-zm)^{-1/z}`$，其中 $`m=1/(1+T)`$。令 $`m_0=1/(1+u_0)`$。由 $`m_0-m\le0.3225z m m_0`$、$`m>1/3`$，
```math
 \begin{aligned}
 \log(1+1/R)
 &\ge m_0+zm(m/2-0.3225m_0)+z^2m^3/3\\
 &>m_0+0.0182z+z^2/81>m_0+0.013c .
 \end{aligned}
```
末步用 $`c<z(1.226+0.9z)`$。因 $`e^{m_0}>1.41535`$，在 $`c=0,1/2`$ 检验凹二次式
$`(2.408-0.1c)[1.41535(1+0.013c)-1]>1`$ 即得所需的 $`R`$ 界。下文有限个指数常数的上下界，均可用 $`0\le x\le5`$ 时 $`e^x`$ 的 30 次泰勒和加减两倍首个遗漏项核对，负指数取倒数。

## 9　统一的正向权函数

置
```math
 \ell=\frac52,\qquad \theta=0.52-0.4c,\quad
 \alpha=q\theta,\quad W(s)=e^{-s}(1+\alpha s).
```
本节证明两条界
```math
 \begin{aligned}
 &v h_i(s)\ge W(s) &&(0\le s\le\ell),\\
 &\int_\ell^\infty v h_i(s)M(s)^{-n-1}\,ds\ge0 &&(i=0,1).
 \end{aligned}                                                   \tag{20}
```

### 9.1　短区间的第一个函数

写 $`D=\bar C/2-c=0.613-0.7c`$。按二项式展开 $`\beta`$，从一次项起相邻项之比至多为 $`(C/2-c)v`$，故
```math
 \frac{\beta-1}v\le\frac{\bar C-c}{1-Dv},\qquad
 \beta\le\frac{1+\bar C v/2}{1-Dv}.                          \tag{21}
```
对 $`h_0`$ 代入式 (21)，将 $`h_0-1-\alpha s`$ 乘以 $`(1-Dv)/q`$，所得下界为
```math
 (1-c-\theta)s+
 \left[(1-c)\bar C/2+\theta D\right]sv
   -(\bar C-2c-c\bar C v/2)(1-v).
```
再乘 $`e^s`$，其中 $`c^2`$ 的系数是 $`-0.02s+0.30(1-v)\ge0`$，因为 $`1-v\ge s/(1+s)`$。舍去二次项，只须核对 $`c=0,1/2`$。

在 $`c=0`$ 时，下界为
```math
 0.48se^s+0.93176s-1.226(e^s-1)
 \ \ge\ s(0.18576-0.133s+0.214s^2/6)\ge0 .
```
在 $`c=1/2`$ 时，舍去二次项后的下界为
```math
 0.18se^s+0.47066s-0.526(e^s-1)+0.3065(1-v).
```
它按 $`s^j/j!`$ 展开的前四个非常数系数为
$`0.43116,-0.4725,0.3205,-0.1125`$，之后均非负。用 $`s\le2.5`$，得到下界
```math
 s\left[0.43116-0.23625s+
   (0.3205/6-0.1125\cdot2.5/24)s^2\right]\ge0 .
```
两处二次式的判别式都为负。

### 9.2　短区间的第二个函数

对 $`0<s\le\ell`$，由式 (21) 知 $`(h_1-1-\alpha s)(1-Dv)/(qs)`$ 的下界为
```math
 P=L(1-Dv)-(\bar C-c)\frac57\frac Gs
   -\left[(\bar C-c)\frac27+c(1+\bar C v/2)\right]\frac fs,\qquad
 L=0.48+0.4c+q(5/7+s/2).
```
若 $`s\le1`$，有 $`G\le f\le0.576s^2`$，且 $`L\ge1.14+s/3`$。故
```math
 \frac Ps\ge(1.14/s+1/3)(1-0.613v)-1.526\cdot1.25\cdot0.576>0 .
```
第一项随 $`s`$ 递减，因为 $`0.613v(1+s+0.30s^2)<1`$，在 $`s=1`$ 仍大于 $`1.14`$。

若 $`1\le s\le\ell`$，则 $`P`$ 关于 $`c`$ 递减。确实，
$`\partial_c L\le0.4-(5/7+1/2)/2.25<-0.139`$，且 $`L\le1.215+s/2`$。代入导数，用 $`G\le f`$ 和 $`f/s\ge1/2`$ 得
```math
 \partial_cP\le-0.107+0.7v(1.215+s/2)
                  -(0.6+0.613v)/2<0 .
```
最后的含 $`v`$ 部分在 $`s=1`$ 取最大值。因此只须代入 $`c=1/2`$。此时
```math
 P=(L_0+s/3)(1-0.263v)-K G/s-(L_1+0.3815v) f/s ,
```
其中 $`L_0=0.68+10/21`$，$`K=1.026\cdot5/7`$，$`L_1=0.5+1.026\cdot2/7`$。第一项的导数至多 $`1/3+0.263L_0/e<0.448`$。又
```math
 (G/s)'=\int_0^1 t e^{-st}\,dt>0.114,\qquad
 (f/s)'=\int_0^1 t e^{0.4st}\,dt
 \ge1/2+0.4s/3+0.02s^2>0.653 .
```
用 $`f/s\le0.719s`$ 及 $`v(0.719s-0.653)<0.107`$，两个减项之和的导数至少为
$`0.114K+0.653 L_1-0.3815\cdot0.107>0.56`$。故 $`P`$ 递减，在 $`s=5/2`$ 仍大于 $`0.002`$。

### 9.3　长区间只用一次变号

在 $`s\ge\ell`$ 时，$`\beta\le e^{1.226v}`$，故 $`\beta<1.12`$，$`(\beta-1)/v<1.315`$。取 $`d=1/5`$。由 $`q\ge2/3`$、$`G\le s-0.9`$、$`f>1`$ 得
```math
 \begin{aligned}
 h_0/q&\ge J_0:=E-\tfrac87 Q+0.68-0.56s,\\
 h_1/q&\ge J_1:=1.475E+\tfrac83 Q+1.5-1.315g-0.56f.
 \end{aligned}
```
两式中 $`1/q=1+c`$ 和相应的末项合并后都在 $`c=1/2`$ 得到所用下界。两个 $`J_i`$ 都严格凹。对 $`J_0`$ 直接求导即知，对 $`J_1`$ 用
```math
 J_1''\le0.2e^{0.2s}\left[1.475+\tfrac83(1+0.2s)\right]
       -(0.56+1.315\cdot2/7)e^{0.4s}<0 .
```
最后的不等式除以 $`e^{0.2s}`$ 后，在 $`s=\ell`$ 比较函数值及导数即可。代入两端的初等积分，得
```math
 1<J_i(\ell)<3,\qquad J_i'(\ell)<0.15,\qquad
 \int_\ell^\infty vJ_0\,ds>0.102,\quad
 \int_\ell^\infty vJ_1\,ds>0.077 .
```
这里只需将 $`e^{-ws}`$、$`se^{-ws}`$ 的积分分别换成 $`e^{-w\ell}/w`$、$`(\ell+1/w)e^{-w\ell}/w`$。由凹函数的切线界，
```math
 \int_\ell^\infty ve^{-2v}J_i\,ds
 \ge \int_\ell^\infty vJ_i\,ds
       -2\int_\ell^\infty v^2[3+0.15(s-\ell)]\,ds>0 ,
```
因为扣除项小于 $`0.021`$。$`J_i`$ 从正开始，至多变号一次。因此再乘一个非负递减函数，积分仍然非负。

取这个递减函数为 $`M(s)^{-n-1}e^{2v}`$。为证单调性，注意
```math
 M'(s)+av
 =\mathbb E\left[Y(1+Y)\frac{e^{sY}-v}{1+Y}\right]\ge0 .
```
分式是递增的割线斜率，减去它在 $`Y=0`$ 的值不改变期望，且使被积函数非负。积分即得 $`M(s)\ge q+av`$。于是
```math
 \frac{d}{ds}\log\left(M(s)^{-n-1}e^{2v}\right)
 \le[(n+1)a/q-2]v=(C+c-2)v<0 .
```
这就证明了式 (20)。

## 10　用同一二点分布控制两个方向

令
```math
 x=\frac B{1+B}=\frac27,\qquad u=\frac c{x+c},\qquad
 \pi=\frac{u-a}{B+u},\qquad
 M_B(s)=\pi e^{Bs}+(1-\pi)e^{-us}.
```
这是均值 $`-a`$、二阶矩 $`a`$、上端点 $`B`$ 的二点分布的矩母函数。对 $`s\ge0`$，
```math
 M(s)\le M_B(s),\qquad M(-s)\ge M_B(-s).
```
确实，用在 $`-u`$ 处取值和一阶导数、在 $`B`$ 处取值的二次多项式插值。余项的符号由 $`(y+u)^2(y-B)`$ 和三阶导数决定，而两边对二次多项式的期望完全相同。因此由式 (20)，要验证 (18) 只须证明
```math
 I_+:=\int_0^{5/2} W(s)M_B(s)^{-n-1}\,ds
    >R I_-,\qquad I_-:=\int_0^\infty M_B(-s)^{-n}\,ds .
                                                               \tag{22}
```

### 10.1　负向积分的级数

将 $`M_B(-s)^{-n}`$ 写成
```math
 e^{-nus}[1-\pi(1-e^{-(B+u)s})]^{-n}
```
后按括号内的减项展开，逐项积分，记各项为 $`t_0,t_1,\ldots`$。代换 $`z=e^{-(B+u)s}`$ 并分部积分一次即得
```math
 t_0=\frac{x+c}C,\qquad
 \frac{t_j}{t_{j-1}}
 =\frac{(n+j-1)\pi(B+u)}{nu+j(B+u)}
 =\frac{U_j}{V_j},\qquad
 \begin{cases}
 U_j=(C+(j-1)c)(1-x),\\
 V_j=(C+j[Bx+(1+B)c])(1+c).
 \end{cases}
```
先固定 $`c`$，将 $`C`$ 减至 $`C_0`$。因 $`M_B(-s)\ge e^{as}`$，此举使 $`I_-`$ 增大。上述展开对实数 $`n_0=C_0/c>2.96`$ 仍然成立，积分和求和可由非负性交换。以下在 $`U_j,V_j`$ 中都取 $`C=C_0`$。由于 $`u\le7/11<(n_0-1)B`$，各比值随 $`j`$ 递减，第一次已经小于 1。用第三个比值控制其后各项，得到
```math
 \begin{aligned}
 V&=V_1V_2(V_3-U_3),\\
 N&=V+U_1V_2(V_3-U_3)+U_1U_2V_3,\\
 R I_-&<(2.408-0.1c)\frac{(x+c)N}{C_0V}.
 \end{aligned}                                                     \tag{23}
```

### 10.2　正向积分的两个矩

定义
```math
 U=\int_0^\ell W(s)\,ds,\qquad
 J=\frac1a\int_0^\ell W(s)(1-M_B(s))\,ds,\qquad
 \kappa=\frac{\pi B^2}{a}=\frac1{1+12.25c}.
```
有
```math
 \begin{aligned}
 U&>U_0:=0.9179+0.7127\alpha,\\
 J&>J_0:=0.2565+0.1851\alpha-\kappa(0.1175+0.2141\alpha)
        +(1-\kappa)c(0.2198+0.3828\alpha)>0.
 \end{aligned}                                                     \tag{24}
```
事实上，用 $`e^{-us}`$ 在零点的四次泰勒上界，得
```math
 \frac{1-M_B(s)}a
 \ge s-\frac{s^2}2-\kappa\left(f-\frac{s^2}2\right)
       +(1-\kappa)u\left(\frac{s^3}6-u\frac{s^4}{24}\right).
```
最后的括号非负。由 $`14c/11\le u\le7/11<0.64`$，末项可换成
$`(1-\kappa)(14c/11)(s^3/6-0.64s^4/24)`$。乘 $`W`$ 后逐项积分即得式 (24)。这里仅需
```math
 \int_0^\ell s^j e^{-ts}ds
 =\frac{j!}{t^{j+1}}\left[1-e^{-t\ell}
        \sum_{k=0}^j\frac{(t\ell)^k}{k!}\right],\qquad
 t=1,\;1-B .
```

### 10.3　沿参数移动的切线

一次 Jensen 不等式足以利用这两个矩。由 $`0<aJ/U<1`$，
```math
 I_+\ge U(1-aJ/U)^{-n-1}.
```
令 $`d_0=0.38`$、$`H=(C_0+c)/(1+c)`$。由 $`-\log(1-y)\ge y+y^2/2`$ 对 $`0\le y<1`$ 成立，先把 $`(n+1)a`$ 换成更小的 $`H`$，再用 $`(J/U)^2\ge2d_0J/U-d_0^2`$，得
```math
 I_+\ge U\exp\left[H\left((1+d_0a)\frac JU-\frac{d_0^2a}2\right)\right].
```
在 $`t=0.12+0.8c`$ 对指数函数取切线，置 $`E_4(t)=\sum_{j=0}^4 t^j/j!`$，于是
```math
 I_+>
 E_4(t)\left[
 \left(1-t-\frac{d_0^2aH}2\right)U_0+H(1+d_0a)J_0
 \right]=:\mathcal A(c).                                    \tag{25}
```
确实，$`t\le0.52`$、$`a\le1/3`$、$`H<2`$，故 $`U`$ 的系数为正，式 (24) 两个下界可同时代入。

## 11　同一条直线分开两侧

令 $`S(c)=1.44+0.735c`$。以下两个多项式在 $`0\le c<1/2`$ 上均为正，
```math
 \begin{aligned}
 P(c)&=(1+c)^3(1+12.25c)\,[\mathcal A(c)-S(c)],\\
 Q(c)&=C_0V S(c)-(2.408-0.1c)(x+c)N.
 \end{aligned}
```
下面给出可直接手算的系数核验。对次数至多为 $`m`$ 的多项式 $`F`$，作代换
```math
 \widetilde F(w)=(1+w)^m F\left(\frac{w}{2(1+w)}\right).
```
取 $`P`$ 的 $`m=9`$，$`Q`$ 的 $`m=8`$。依次从常数项开始，两列系数分别逐项大于
```math
 \begin{array}{c|rrrrrrrrrr}
 &0&1&2&3&4&5&6&7&8&9\\ \hline
 \widetilde P&0.009&1.40&11&37&72&83&58&23&4.2&0.14\\
 \widetilde Q&0.019&0.59&4.2&13&23&21&10&2.2&0.41& \\
 \end{array}
```
复核时可用 $`[w^i]\widetilde F=\sum_{j=0}^i2^{-j}\binom{m-j}{i-j}[c^j]F`$。所有输入都是有理数。因 $`w=2c/(1-2c)\ge0`$，两式严格为正。结合式 (23)、(25) 即得
```math
 I_+>S(c)>RI_- .
```
这就证明了式 (22) 和定理三。与[大取值分支式 (8)](iid_high.md)合用，交点处 $`n\ge3`$ 的全部支撑都已覆盖。
