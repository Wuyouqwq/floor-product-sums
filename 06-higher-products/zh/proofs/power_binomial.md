# 幂矩预算下的二点分布，所有幂次都只选团或星

[平方预算与二项尾](iid_binomial.md) · [两次抽样的任意分布](power_pair.md) · [漏项问题的来源](star_fixed.md)

## 1　结论

设 $`n\ge2`$，$`W_1,\ldots,W_n`$ 是非负随机变量 $`W`$ 的独立副本。假定 $`W`$ 至多取两个值。给定 $`1\le p<\infty`$ 和 $`0<v<1`$，求
```math
 P_{n,p}(v)=\max_{\mathbb E W^p\le v}\Pr(W_1+\cdots+W_n\ge n).
```
本文的样本量 $`n`$ 对应漏项问题中的 $`k`$。写 $`\alpha=1/(p-1)`$，在 $`p=1`$ 处约定 $`\alpha=\infty`$。

**定理一。** 对 $`p>1`$，取 $`s\in(0,1/n)`$ 为下式的唯一解
```math
 v^{-\alpha}
 =\frac1n\left(\frac1{ns}\right)^\alpha+
 \left(1-\frac1n\right)\left(\frac{1-1/n}{1-s}\right)^\alpha .
 \tag{1}
```
令 $`H=(v/(ns))^\alpha`$，$`L=[v(1-1/n)/(1-s)]^\alpha`$。在 $`p=1`$ 处直接取 $`s=v/n,\ H=n,\ L=0`$。则
```math
 \boxed{\displaystyle P_{n,p}(v)=\max\{v^n,\ 1-(1-s)^n\}.}
 \tag{2}
```

| 形状 | 分布 | 通过条件 |
|---|---|---|
| 团 | $`(1-v)\delta_0+v\delta_1`$ | 全部命中 1 |
| 星 | $`(1-s)\delta_L+s\delta_H`$ | 至少命中一次 $`H`$ |

取等者恰是表中取得最大值的分布。星满足 $`H+(n-1)L=n`$。所有要求命中 $`2,\ldots,n-1`$ 次的方案都严格落后。

两支有唯一交点 $`v_*=v_*(n,p)`$。$`v<v_*`$ 时星胜，$`v>v_*`$ 时团胜。固定 $`n`$，$`v_*`$ 随 $`p`$ 严格下降到 0。以下同时使用交点的三个坐标
```math
 y_n=v_*^n,\qquad h_n=-\log y_n,\qquad C_n=n(v_*^{-1}-1)=n(e^{h_n/n}-1).
 \tag{3}
```
当 $`p=2`$，令 $`m=ns`$，则 $`C=n(v^{-1}-1)=(1-m)^2/[m(1-m/n)]`$，恢复[平方预算](iid_binomial.md)的坐标。

**交点随样本量的变化。** 平方情形有 $`C_n`$ 严格递减。这个结论推广到其他幂次会遇到真正的转折。

* $`p=31/30`$ 时 $`C_2>0.517,\ C_{12}<0.517,\ C_{20}>0.517`$。直接看交点概率也会出现非单调，$`p=7/3`$ 时 $`y_2<0.2453,\ y_3>0.2453,\ y_4<0.2453`$。
* $`p=1`$ 时 $`C_n`$ 严格递减。对所有充分靠近 1 的 $`p>1`$，$`C_n`$ 先严格下降，经过最小值后严格上升，允许相邻两项同为最小值。任一最小点满足 $`n_{\min}\sim 0.17595783\ldots/(p-1)`$。第 7 节给出精确常数和转折附近的整条曲线。
* 对所有充分大的 $`p`$，$`C_n`$ 又严格递减。第 8 节的统一展开解释了固定 $`v`$ 时 $`p`$ 与 $`n^2`$ 同阶的切换。
* 第 9 节确定了所有固定幂次的最终方向。$`1<p<p_0`$ 时 $`C_n`$ 最终上升，$`p\ge p_0`$ 时最终下降，唯一临界值 $`p_0=1.06064844\ldots`$。

二点限制用于把通过条件写成整数命中数。若要放开支撑，$`n=2,\ p>1`$ 可见[两次抽样](power_pair.md)。下文关于一般 $`n`$ 的论证只在二点域内使用。

## 2　把幂次与二项尾分开

### 2.1　每个命中数只需一条曲线

若高值 $`H`$ 的概率为 $`s`$，低值为 $`L`$，且至少要命中 $`j`$ 次才通过，写 $`x=j/n`$。由 $`\mathbb EW\le v^{1/p}<1`$ 和 $`xH+(1-x)L\ge1`$ 得 $`s<x`$。没有通过机会的分布不可能最优。

给定 $`s<x`$，在这条线性约束下最小的幂矩为
```math
 V_{n,j}(s)=
 \left[x(x/s)^\alpha+(1-x)((1-x)/(1-s))^\alpha\right]^{-1/\alpha}.
 \tag{4}
```
这是 Hölder 不等式，等号唯一要求 $`H=(V_{n,j}x/s)^\alpha`$，$`L=(V_{n,j}(1-x)/(1-s))^\alpha`$。$`p=1`$ 时因 $`s<x`$，省矩的唯一选择为 $`H=1/x,\ L=0`$，成本 $`s/x`$。$`j=n`$ 时一直是 $`V_{n,n}(s)=s`$。这些等号方案都恰好需要 $`j`$ 次命中。

$`V_{n,j}`$ 在 $`0<s<x`$ 上从 0 严格增到 1，可直接对 (4) 求导。二项尾
```math
 T_{n,j}(s)=\Pr(\operatorname{Bin}(n,s)\ge j)
```
也严格增加。于是给定 $`h=-n\log v>0`$，记 $`U_{n,j}(h)=T_{n,j}(s)`$，其中 $`V_{n,j}(s)=e^{-h/n}`$，问题化为比较 $`n`$ 个 $`U_{n,j}`$。团的曲线总是 $`e^{-h}`$。

### 2.2　每一支与团只交一次

先固定 $`j<n`$，省去下标。把 $`s`$ 换成相对于 $`x`$ 的对数赔率差
```math
 s=\frac{xe^{-t}}{1-x+xe^{-t}},\qquad t>0.
```
令
```math
 \begin{aligned}
 I(t)&=n[\log(1-x+xe^{-t})+xt],\\
 K(t)&=n[\log(1-x+xe^t)-xt],\\
 J(t)&=K(\alpha t)/\alpha,\qquad h=I(t)+J(t).
 \end{aligned}
 \tag{5}
```
末式正是 (4)，$`\alpha=\infty`$ 时 $`J(t)=(n-j)t`$。$`I,J`$ 都严格增加。$`I`$ 是二项分布在恰好 $`j`$ 次命中处损失的对数概率。写
```math
 M=\binom nj x^j(1-x)^{n-j},
```
则该处概率为 $`Me^{-I}`$，逐项求导得
```math
 -\frac{dU}{dt}=j(1-s)Me^{-I},\qquad
 f(h):=-e^h\frac{dU}{dh}
 =Me^J\,\frac{x+(1-x)e^{-\alpha t}}{1-e^{-(1+\alpha)t}}.
 \tag{6}
```
有限 $`\alpha`$ 下，$`\log f`$ 对 $`t`$ 的导数为
```math
 J'(t)-\frac{\alpha(1-x)e^{-\alpha t}}{x+(1-x)e^{-\alpha t}}
 -\frac{1+\alpha}{e^{(1+\alpha)t}-1}.
```
它从 $`-\infty`$ 严格增到 $`n-j`$，故 $`f`$ 先减后增，最后趋于无穷。$`\alpha=\infty`$ 时 $`f=Mxe^J`$ 直接递增。

差 $`U-e^{-h}`$ 在 $`h=0`$ 处为负，充分大的 $`h`$ 处为正，因为差等于 $`\int_h^\infty e^{-z}(f(z)-1)\,dz`$。差的导数为 $`e^{-h}(1-f(h))`$，正导数区间只有一个。故两支恰交一次，交点处差的导数严格为正。

### 2.3　反过来给定目标概率

给定 $`0<y<1`$，设 $`s_j=T_{n,j}^{-1}(y)`$，记
```math
 Z_{n,j}(y,\alpha)=
 \begin{cases}
 -n\log V_{n,j}(s_j),&s_j<x,\\
 0,&s_j\ge x.
 \end{cases}
 \tag{7}
```
于是 $`U_{n,j}(h)>y`$ 等价于 $`Z_{n,j}>h`$。记 $`H_y=-\log y`$。团的情形 $`j=n`$ 恒有 $`Z_{n,n}=H_y`$。对 $`j<n`$，第 2.2 节说明 $`Z_{n,j}>H_y`$ 恰在从 0 起的一段区间内成立，过了交点即严格反向。特别地 $`j=1`$ 的右端正是 (3) 的 $`y_n`$。

当 $`j<n`$ 且 $`s_j<x`$ 时，$`Z_{n,j}/n`$ 就是两数 $`x/s_j,\ (1-x)/(1-s_j)`$ 在权重 $`x,1-x`$ 下的 $`\alpha`$ 阶幂平均的对数。因此它随 $`\alpha`$ 严格增加直至取最大数的对数。这已说明星、团交点随 $`p`$ 的严格单调性。

## 3　不依赖幂次的两个比较

下面在同一 $`h`$ 下比较不同的 $`(n,j)`$，允许样本量不同。令 $`\ell=n-j`$。证明以下两条严格不等式。

1. 固定 $`\ell\ge1`$，$`U_{j+\ell,j}(h)`$ 随 $`j`$ 严格下降。
2. 固定 $`n`$，$`j\ge2`$ 且 $`\ell\ge4`$ 时，$`U_{n,j}(h)<U_{n,1}(h)`$。

由此所有可能威胁两个端点的中间项，按 $`\ell=1,2,3`$ 分组后，分别由 $`(3,2),(4,2),(5,2)`$ 控制。

### 3.1　先固定 $`I`$

把要比较的两组按 $`x_1<x_2`$ 编号，写 $`b=nx(1-x)`$，$`r=1-e^{-t}`$。由 (5) 和 (6)
```math
 \frac{dI}{dr}=\frac{b r}{(1-r)(1-xr)},\qquad
 -\frac{dU}{dI}=\frac{Me^{-I}}r .
 \tag{8}
```
两种比较都有
```math
 b_2>b_1,\qquad c_0=\sqrt{b_1/b_2},\qquad c_0(1+x_2)\le1+x_1.
 \tag{9}
```
固定 $`\ell`$ 时用 $`b=\ell x`$ 和 $`\sqrt x/(1+x)`$ 递增。固定 $`n`$ 时 $`x_1=1/n`$，$`2/n\le x_2\le1-4/n`$。函数 $`x(1-x)/(1+x)^2`$ 在 $`1/3`$ 处取峰值，且在 $`1-4/n`$ 处不小于在 $`1/n`$ 处的值，通分后即 $`3n(n-5)\ge0`$。

在相同 $`I>0`$ 处，$`r_2/r_1`$ 从 $`c_0`$ 严格增到 1。确实，(8) 先给出 $`r_2<r_1`$。对 $`c_0\le c<1`$，$`I_2(cr)-I_1(r)`$ 的导数符号由下式决定
```math
 c^2\frac{b_2}{b_1}(1-r)(1-x_1 r)-(1-cr)(1-x_2 cr).
```
这个二次式在 1 处为负。$`c=c_0`$ 时常数项为 0，一次项非正，故在 $`(0,1)`$ 上严格为负。$`c>c_0`$ 时常数项为正，故恰从正变负一次。积分后，后一种情形的差从 0 先增后减到 $`-\infty`$，在区间内恰交零一次。这就证明比值的结论。

现在 $`(-dU_2/dI)/(-dU_1/dI)=(M_2/M_1)r_1/r_2`$ 严格下降。因此 $`U_2-U_1`$ 对 $`I`$ 的导数至多从负变正一次。无穷远时两者同趋于 0，只要 $`U_2(0)\le U_1(0)`$，便有一切 $`I>0`$ 上 $`U_2(I)<U_1(I)`$。

### 3.2　比较二项分布在均值处的尾

固定 $`\ell`$ 时 $`U(0)=\Pr(\operatorname{Bin}(n,\ell/n)\le\ell)`$ 随 $`n`$ 下降。固定 $`j`$ 时 $`U(0)=\Pr(\operatorname{Bin}(n,j/n)\ge j)`$ 也随 $`n`$ 下降。两句可同时验证。对 $`0\le w\le d/(n+1)`$，令 $`z=(d-w)/n`$，考察独立和 $`\operatorname{Bin}(n,z)+\operatorname{Bernoulli}(w)`$ 不超过 $`a`$ 的概率。它对 $`w`$ 的导数为
```math
 (z-w)\left[\Pr(\operatorname{Bin}(n-1,z)=a)
           -\Pr(\operatorname{Bin}(n-1,z)=a-1)\right].
```
括号的符号由 $`nz-a`$ 给出。取 $`d=a=\ell`$，或取 $`d=j,\ a=j-1`$ 再用补集即可。

固定 $`n`$ 的比较中，若 $`\ell\ge7`$，先固定 $`\ell`$ 降到 $`j=2`$，再固定 $`j`$ 降到 $`n=9`$，得
```math
 U_{n,j}(0)\le T_{9,2}(2/9)<0.632<1-e^{-1}<U_{n,1}(0).
```
若 $`4\le\ell\le6`$ 且 $`n\ge12`$，固定 $`\ell`$ 降到 $`n=12`$，所得三值也均小于 $`0.632`$。剩下 $`6\le n\le11`$ 的直接有理数核验在第 5 节。

### 3.3　再把 $`J`$ 放回去

写 $`u=t\sqrt b`$，$`\psi(t)=t/(e^t-1)`$。则
```math
 \frac{dI}{du}=\frac{u}{\psi(t)+(1-x)t},\qquad
 \frac{dK}{du}=\frac{u}{\psi(t)+xt}.
```
有 $`-1/2<\psi'(t)<0`$，下界可由 $`\psi(t)+t/2=(t/2)\coth(t/2)`$ 递增得到。在相同 $`u>0`$ 下，随 $`x`$ 增加，第一分母严格下降，第二分母严格增加。具体地，两个分母对 $`x`$ 的导数再除以 $`t`$ 分别为
```math
 \begin{array}{c|cc}
 & I & K\\ \hline
 \ell\text{ 固定}&-(1+x+\psi')/(2x)&(x-\psi')/(2x)\\[2pt]
 n\text{ 固定}&[-(1-x)-(1-2x)\psi']/[2x(1-x)]&
                 [x-(1-2x)\psi']/[2x(1-x)] .
 \end{array}
```
故相同 $`u`$ 下 $`I_2>I_1,\ K_2<K_1`$。相同 $`I`$ 下便有 $`u_2<u_1`$，以及 $`J_2\le J_1`$，因为计算 $`J`$ 只需将 $`u`$ 放大 $`\alpha`$ 倍计算 $`K`$ 再除以 $`\alpha`$，最后也可取 $`\alpha\to\infty`$。

从相同 $`I`$ 转到相同 $`h=I+J`$，第二组的 $`I`$ 只会更大，$`U`$ 只会更小。结合第 3.1、3.2 节，两条比较证毕。

## 4　最后三种命中数

令 $`\ell\in\{1,2,3\}`$，$`j=n-\ell\ge2`$。第 3 节第一条用反函数写成
```math
 Z_{n,j}(y,\alpha)\le Z_{\ell+2,2}(y,\alpha).
 \tag{10}
```
以下说明如何用有限个有理数不等式同时覆盖所有 $`\alpha,n,y`$。

### 4.1　足以在一个幂次处隔开

在 $`y\ge3/5`$ 时，三个右端在 $`\alpha=\infty`$ 下都严格小于 $`H_y`$。只须在 $`y=3/5`$ 验算 $`T_{n,2}((2/n)y^{1/n})<y`$，$`n=3,4,5`$，再用第 2.2 节。由幂平均的单调性，所有 $`\alpha`$ 都成立。

对 $`0<y\le3/5`$，我们将找出一个 $`\alpha_0>0`$ 使
```math
 \boxed{\quad Z_{n,1}(y,\alpha_0)>H_y>
 Z_{\ell+2,2}(y,\alpha_0)\qquad(n\ge3,\ 1\le\ell\le3).\quad}
 \tag{11}
```
这样 $`\alpha\le\alpha_0`$ 时团严格胜过中间项。$`\alpha>\alpha_0`$ 时，须证明星严格胜过中间项。此时回到相同样本量 $`n`$，用 (10) 已知在 $`\alpha_0`$ 处星胜。若 $`s_j\ge j/n`$，所比中间项根本达不到 $`y`$。否则写
```math
 x_i=i/n,\qquad R_i=x_i/s_i>1,\qquad B_i=(1-x_i)/(1-s_i)<1
 \qquad(i=1,j).
```
必有 $`R_1>R_j`$。否则，按权重 $`x_i,1-x_i`$ 分布在 $`1/R_i,1/B_i`$ 的两组随机变量均值都是 1，且第一组的区间包含在第二组内，因为
```math
 1/B_i=1+\frac{x_i}{1-x_i}(1-1/R_i).
```
对凸函数 $`z^{-\alpha_0}`$ 用第二组的弦作上界，就与星胜矛盾。

考察
```math
 F(a)=x_1R_1^a+(1-x_1)B_1^a-x_jR_j^a-(1-x_j)B_j^a .
```
它在 $`a=-1,0`$ 处为零，在 $`\alpha_0`$ 和一切充分大的 $`a`$ 处为正。至多四项的非零指数和在实线上至多有三个零点，计重数，这由逐次除以一项指数再用 Rolle 定理得到。因此 $`\alpha_0`$ 右边不能再有零点。$`a=\infty`$ 的比较直接用 $`R_1>R_j`$。

现在取 $`y=U_{n,j}(h)`$，则 $`Z_{n,j}(y,\alpha)=h`$。以上比较给出 $`H_y>h`$ 或 $`Z_{n,1}(y,\alpha)>h`$，正是所需的严格排除。

### 4.2　星的统一下界

置 $`\lambda=-\log(1-y)`$。$`0<y\le3/5`$ 时 $`\lambda<1`$。对 $`j=1`$ 有
```math
 t=-\log[(n-1)(e^{\lambda/n}-1)]\ge-\log\lambda=:t_\infty,\qquad
 I=n\log(1-1/n)+\lambda+t\ge \lambda-1-\log\lambda.
 \tag{12}
```
第一式用 $`e^z\le(1-z)^{-1}`$。第二式两边之差在 $`\lambda=1`$ 非负，对 $`\lambda`$ 的导数为 $`1/\lambda-1/[n(1-e^{-\lambda/n})]<0`$。对固定 $`w>0`$，$`K(w)=n\log(1+(e^w-1)/n)-w`$ 随 $`n`$ 增加。故对 $`n\ge N\ge2`$
```math
 Z_{n,1}(y,\alpha)\ge
 \lambda-1+\frac N\alpha\log\left(\frac{N-1+\lambda^{-\alpha}}N\right).
 \tag{13}
```
右边减去 $`H_y`$ 后对 $`\lambda`$ 的导数为
```math
 \frac1y-\frac{N}{\lambda(1+(N-1)\lambda^\alpha)} .
```
因 $`\lambda/y`$ 严格增加，导数至多从负转正一次，而在 $`\lambda=1`$ 处函数值为负。故在某个右端点验出 (13) 的右边大于 $`H_y`$，就覆盖该点左边的全部 $`y`$。

### 4.3　极小的目标概率

若 $`y\le10^{-7}`$，写 $`h=H_y\ge16`$，取 $`\alpha_0=3.2/h^2`$。由 (12) 有 $`I\ge h-1`$、$`h-10^{-6}\le t_\infty\le h`$。星的 $`J`$ 用 $`n=3`$ 和 $`t_\infty`$ 作下界。此时 $`K''(w)=6e^w/(2+e^w)^2\ge2/3`$ 对 $`0\le w\le\log4`$ 成立，于是
```math
 J\ge\alpha_0 t_\infty^2/3>1.
```

对 $`j=2,\ n=3,4,5`$，有 $`s^2\le y\le\binom n2s^2`$，因此
```math
 t\le h/2+\log\left(\frac{2\sqrt{\binom n2}}{n-2}\right)<h/2+1.25 .
```
由 $`b\le1.2`$ 和 $`K''(w)\le b e^w`$ 得
```math
 J\le \frac{b\alpha_0 t^2}{2}e^{\alpha_0t}
 \le 1.92(1/2+1.25/16)^2 e^{(3.2/16)(1/2+1.25/16)}<0.73 .
```
另一方面，$`M\le4/9`$ 且 $`s<0.001`$，所以
```math
 ye^I\le M(1-s)^{-(n-2)}<0.45,\qquad h-I>0.79 .
```
两边合起来即 (11)。

## 5　有理数核验

在 $`[10^{-7},3/5]`$ 中取以下 35 个连续区间。列表中每一个 $`\alpha_0`$ 对应一个右端点。左端点验三个 $`j=2`$ 严格在团下，右端点验 $`3\le n\le9`$ 的星严格在团上，再验 (13) 的 $`N=10`$ 下界。第 2.2、4.2 节保证整个区间的严格符号。这样完成 (11) 和定理一。

以下 Python 只用整数与有理数。函数 `power` 用整数二分给 $`r^{A/B}`$ 作网格宽 $`2^{-72}`$ 的上下界。`check` 先把二项尾反函数夹住，利用 (4) 的单调性选外侧端点，再比较
```math
 [x(x/s)^\alpha+(1-x)((1-x)/(1-s))^\alpha]^n
 \quad\text{与}\quad y^{-\alpha}.
```
`upper=True` 验左式严格较小，`False` 验严格较大。对 (13) 以 $`\lambda`$ 的级数余项上界和 $`e<2.71829`$ 验算。最后两组额外断言核验第 1 节的两个非单调例子。注意给定 $`C`$ 时，若星在团上，则 $`C>C_n`$。

```python
from fractions import Fraction as F
from math import comb

def tail(n, j, s):
    return sum(comb(n,i)*s**i*(1-s)**(n-i) for i in range(j,n+1))

for n in range(6,12):
    for j in range(2,n-3):
        assert tail(n,j,F(j,n)) < tail(n,1,F(1,n))
for n,j in [(9,2),(12,6),(12,7),(12,8)]:
    assert tail(n,j,F(j,n)) < F(632,1000)

T = 1 << 72
def power(r,a,up):
    A,B = a.numerator,a.denominator
    N = T**B * r**A // 1
    l,h = 0,1 << ((N.bit_length()+B-1)//B)
    while h-l>1:
        z = (l+h)//2
        if z**B <= N: l = z
        else: h = z
    return F(l+int(up),T)

def check(n,j,y,a,upper):
    l,h = 0,T
    while h-l>1:
        z = (l+h)//2
        if tail(n,j,F(z,T)) < y: l = z
        else: h = z
    s,x = F(l if upper else h,T),F(j,n)
    if upper and s>=x: return
    assert 0<s<x
    z = x*power(x/s,a,upper)+(1-x)*power((1-x)/(1-s),a,upper)
    b = power(1/y,a,not upper)
    assert (z**n < b if upper else z**n > b)

aa = "1/50 1/28 1/16 1/9 1/5 1/3 1/2 3/4 1 4/3 7/4 11/5 8/3 3 10/3 15/4 21/5 14/3 5 11/2 6 20/3 22/3 8 9 10 11 12 14 16 19 24 32 48 100".split()
yy = "0.0000157 0.000279 0.00247 0.0135 0.0442 0.0923 0.152 0.21 0.261 0.31 0.352 0.385 0.407 0.422 0.436 0.45 0.462 0.471 0.48 0.488 0.496 0.505 0.512 0.519 0.526 0.532 0.537 0.543 0.55 0.556 0.563 0.571 0.578 0.587 0.6".split()
assert len(aa)==len(yy)
y = F(1,10**7)
for ar,yr in zip(aa,yy):
    a,r = F(ar),F(yr)
    assert y<r
    for n in (3,4,5): check(n,2,y,a,True)
    for n in range(3,10): check(n,1,r,a,False)
    M = sum(r**i/i for i in range(1,101))+r**101/(101*(1-r))
    m = F(M*T//1+1,T)
    assert m<1
    assert ((9+power(1/m,a,False))/10)**10 > power(F(271829,100000)*(1-r)/r,a,True)
    y = r
assert y==F(3,5)
for n in (3,4,5):
    assert tail(n,2,F(2,n)*power(y,F(1,n),True)) < y

for n in (2,3,4):
    check(n,1,F(2453,10000),F(3,4),n!=3)
for n in (2,12,20):
    check(n,1,(1+F(517,1000*n))**(-n),F(30),n!=12)
print(len(aa),"intervals and both reversals OK")
```

## 6　固定幂次，让样本量增大

对 $`p>1`$ 令
```math
 g_\alpha(m)=m-1+\frac{m^{-\alpha}-1}{\alpha},\qquad
 H_0(m)=-\log(1-e^{-m}).
```
$`g_\alpha`$ 从 $`+\infty`$ 严格降到 0，定义域为 $`0<m\le1`$。设 $`m_*`$ 为 $`g_\alpha(m_*)=H_0(m_*)`$ 的解，则
```math
 y_n\longrightarrow 1-e^{-m_*},\qquad h_n,\ C_n\longrightarrow C_\infty=H_0(m_*).
 \tag{14}
```
解存在且唯一。差 $`G=g_\alpha-H_0`$ 在 0 附近为正，在 1 处为负，且
```math
 G'(m)=\frac1{1-e^{-m}}-m^{-1-\alpha}
```
仅从负变正一次，因为 $`m^{1+\alpha}/(1-e^{-m})`$ 严格增加。因此 $`G'(m_*)<0`$。

具体地，固定 $`m=ns\in(0,1)`$，(4) 给 $`-n\log V_{n,1}(m/n)\to g_\alpha(m)`$。给定 $`-n\log v\to h\in(0,\infty)`$，由单调性便有
```math
 P_{n,p}(v)\longrightarrow\max\{e^{-h},\ 1-e^{-g_\alpha^{-1}(h)}\}.
 \tag{15}
```
在交点两侧夹逼得到 (14)。若改成固定 $`v\in(0,1)`$，则 (1) 的第二项趋于 1，故
```math
 P_{n,p}(v)\sim ns\sim n^{-1/\alpha}(v^{-\alpha}-1)^{-1/\alpha},
 \qquad L\to v^\alpha,\qquad H/n\to1-v^\alpha.
```
$`p=1`$ 时星概率为 $`1-(1-v/n)^n`$，固定 $`v`$ 时趋于 $`1-e^{-v}`$，在 (15) 的尺度下趋于 $`1-e^{-1}`$。此时
```math
 C_\infty=h_\circ:=-\log(1-e^{-1})=0.4586751453\ldots .
```

**交点的一阶修正。** 固定有限 $`\alpha>0`$，置
```math
 A(m)=\tfrac12\left[m^{1-\alpha}+1-2m+\alpha(1-m)^2-\alpha g_\alpha(m)^2\right].
```
则
```math
 C_n=C_\infty+
 \frac1n\left[\frac{C_\infty^2}2+
 \frac{A(m_*)}{(e^{m_*}-1)G'(m_*)}\right]+O(n^{-2}).
 \tag{16}
```
验证时以 $`y=1-e^{-\lambda}`$ 为自变量，$`s=1-e^{-\lambda/n}`$。写 $`q=1/n`$，则
```math
 Z_{n,1}=\frac1{\alpha q}\log\left[
 q\left(\frac{1-e^{-q\lambda}}q\right)^{-\alpha}
 +(1-q)^{1+\alpha}e^{\alpha q\lambda}\right]
 =g_\alpha(\lambda)+q A(\lambda)+O(q^2).
```
交点处 $`\lambda=m_*-qA(m_*)/G'(m_*)+O(q^2)`$，代入 (3) 即得 (16)。$`\alpha=1`$ 恢复平方情形的 $`C_\infty=1.22596900235\ldots`$ 和修正系数 $`0.69521913171\ldots`$。

## 7　幂次靠近 1 时，交点为何先降后升

### 7.1　恰在 $`p=1`$

令 $`\Delta_n(c)=(1+c/n)^n-(1-(1-c)/n)^n`$。此时 $`C_n`$ 是 $`\Delta_n(c)=1`$ 的唯一正解，$`C_2=1/2`$。对 $`h_\circ\le c\le1/2`$，$`\Delta_n(c)`$ 随实数 $`n\ge3`$ 严格增大。事实上 $`(1+z/n)^n`$ 对 $`n`$ 的导数是
```math
 (1+z/n)^n\int_0^{z/n}\frac{u}{(1+u)^2}\,du.
```
取 $`z=c`$ 和 $`z=c-1`$，两导数之比至少为
```math
 \left(\frac c{1-c}\right)^2\left(1+\frac1{n+c-1}\right)^{n-2}
 \ge\left(\frac c{1-c}\right)^2\frac{3+c}{2+c}>1.
```
末步用 $`c>0.458`$。因 $`\Delta_3(1/2)>1`$ 且 $`\Delta_n(h_\circ)\to1`$，所以 $`C_n`$ 从 $`1/2`$ 严格下降到 $`h_\circ`$。

### 7.2　从上方趋近 1

令 $`\alpha\to\infty`$，尺度变量为 $`x=\alpha/n`$。定义
```math
 F(w)=\int_0^1 e^{wu}\,du=\frac{e^w-1}w,\quad F(0)=1,\qquad
 D(x)=\frac{h_\circ^2}2x+
 \frac{\log F(xh_\circ)-x/2}{e-1}.
 \tag{17}
```

**定理二。** 当 $`n,\alpha`$ 同时趋于无穷时，无论两者的相对速度如何，
```math
 \boxed{\displaystyle n(C_n-C_\infty)=D(x)/x+o(1).}
 \tag{18}
```
在 $`x=0`$ 处按连续性取值。$`D`$ 严格凸，$`D(0)=0`$，且
```math
 D'(0)=\frac{h_\circ^2}2+\frac{h_\circ-1}{2(e-1)}<0,\qquad
 D'(+\infty)=\frac{h_\circ^2}2+\frac{h_\circ-1/2}{e-1}>0.
```
因此 $`D`$ 有唯一最小点 $`x_*=5.6831798\ldots`$，以及唯一正零点 $`x_0=12.6104188\ldots`$。

对所有充分大的有限 $`\alpha`$，序列 $`C_n`$ 先严格下降，再严格上升，最低处允许相邻两项打平。任一最小点满足
```math
 \frac{n_{\min}}{\alpha}\longrightarrow\frac1{x_*}=0.17595783\ldots,\qquad
 \min_{n\ge2}C_n=C_\infty+\frac{D(x_*)}{\alpha}+o(1/\alpha),
 \quad D(x_*)=-0.14105146\ldots .
 \tag{19}
```
按 (18)，经过 $`n\sim\alpha/x_0`$ 时曲线穿过大样本极限，继续下降到 $`n\sim\alpha/x_*`$ 后才回升。

### 7.3　用连续样本量求导

写 $`q=1/n`$，令 $`m=ns`$ 表示星的期望命中数。把下式在 $`q=0`$ 处按极限延拓
```math
 H(q,m)=-\log[1-(1-qm)^{1/q}],\qquad
 b(q,m)=\frac1q\log\frac{1-qm}{1-q},\qquad B=H+b .
```
这里 $`H(0,m)=H_0(m)`$，$`b(0,m)=1-m`$。从此节起 $`H(q,m)`$ 表示负对数概率。星团相等时 $`v=e^{-qH}`$，故 (1) 正好是
```math
 q m^{-\alpha}+(1-q)e^{-xb}=e^{xH},\qquad x=\alpha q.
```
等价地
```math
 -\log m=\frac{\mathcal L}{\alpha},\qquad
 \mathcal L=-xb+\log[1+\alpha B F(xB)].
 \tag{20}
```
在 $`q=0`$ 处 (20) 仍给出第 6 节的 $`m_*`$。设 $`m=m(q)`$ 解 (20)，记
```math
 C(q)=\frac{\exp(qH(q,m(q)))-1}q .
```
则 $`C(1/n)=C_n,\ C(0)=C_\infty`$。

下面在 $`q`$ 充分小、$`\alpha`$ 充分大时建立一条连续光滑的解曲线，并证明
```math
 C'(q)=D'(\alpha q)+o(1)\qquad(q\to0,\ \alpha\to\infty)
 \tag{21}
```
对所有相对速度成立。先限 $`9/10\le m\le1`$，其上 $`H,b`$ 及所需各阶偏导有界，$`B`$ 有正下界。因 $`1\le F(w)\le e^w`$ 对 $`w\ge0`$ 成立，(20) 右边为 $`O(q+\log\alpha/\alpha)`$，且在 $`m=1`$ 处为正。写
```math
 T(w)=F'(w)/F(w),\qquad \pi=\frac{\alpha B F(xB)}{1+\alpha B F(xB)}.
```
$`T`$ 是密度正比于 $`e^{wu}`$ 的 $`[0,1]`$ 上随机变量的均值，$`T'`$ 是严格正的方差，故 $`T`$ 从 $`1/2`$ 严格增加到 1。这也证明了 $`D`$ 的严格凸性和两端斜率。

以 $`q,m`$ 为独立自变量，直接求得
```math
 \begin{aligned}
 \mathcal L_m/\alpha&=-q b_m+
  \pi\left[\frac{B_m}{\alpha B}+qT(xB)B_m\right]=O(q+1/\alpha),\\
 \mathcal L_q/\alpha&=-b-qb_q+
  \pi\left[\frac{B_q}{\alpha B}+T(xB)(B+qB_q)\right].
 \end{aligned}
```
故 (20) 在该区间有唯一解，并且 $`m\to1`$。当 $`q=1/n`$ 时它就是原交点，因为 $`m<1`$ 且交点唯一。沿解曲线 $`B\to h_\circ`$，$`\pi\to1`$，$`T(xB)-T(xh_\circ)\to0`$，最后一步在 $`x`$ 无界时用 $`T(+\infty)=1`$。于是
```math
 m'(q)=-\frac{\mathcal L_q/\alpha}{1/m+\mathcal L_m/\alpha}
       =-h_\circ T(xh_\circ)+o(1).
```
在 $`(0,1)`$ 处 $`H_q=-1/[2(e-1)]`$，$`H_m=-1/(e-1)`$，代入 $`C'(q)`$ 就给 (21)。从 0 积分到 $`q`$ 得 (18)。

### 7.4　排除转折附近的小振荡

仅靠 (21) 还不能排除紧邻 $`x_*`$ 的多个小极值。令 $`\epsilon=1/\alpha,\ \eta=\epsilon\log\alpha,\ q=\epsilon x`$。用 (20) 写成
```math
 -\log m=\eta+\epsilon[-xb+\log(\epsilon+B F(xB))].
```
在任意固定的 $`x`$ 紧区间上，右边在 $`\epsilon=\eta=0,\ m=1`$ 附近解析。把 $`\epsilon,\eta`$ 暂视为独立参数，对 $`m`$ 用隐函数定理。因零阶方程为 $`-\log m=0`$，得到可对 $`x`$ 连续求两次导数的统一展开
```math
 C(\epsilon x)=h_\circ+\frac{\eta}{e-1}
 +\epsilon\left[\frac{\log h_\circ}{e-1}+D(x)\right]
 +O((|\epsilon|+|\eta|)^2).
```
代回 $`\eta`$ 后余项及前两阶 $`x`$ 导数均为 $`o(\epsilon)`$。故在 $`x_*`$ 的固定小邻域上 $`C(\epsilon x)`$ 严格凸。邻域之外，(21) 和两端严格斜率固定导数符号。这里可统一取某个 $`q_0>0`$ 和充分大的 $`\alpha`$，使 $`0\le q\le q_0`$ 全部满足上述结论。

对 $`q=1/n>q_0`$ 的有限多对相邻项，包括跨过 $`q_0`$ 的一对，由第 7.1 节和幂平均趋于最大值，交点连续延续原来的严格下降。由此得到离散样本量的单次转向。连续最小点满足 $`x\to x_*`$，两侧相邻整数样本量也有同一极限。再用 (18) 完成 (19)。

## 8　大幂次下的统一展开

令 $`q=1/n`$，$`\kappa(q)=-\log(1-q)/q`$，$`\kappa(0)=1`$。

**定理三。** 当 $`p\to\infty`$，对所有 $`n\ge2`$ 一致地有
```math
 \boxed{\displaystyle
 h_n=\sqrt{2\kappa(q)(p-1)}-\frac{(1+q)\kappa(q)}3
       +O((p-1)^{-1/2}).}
 \tag{22}
```
在 $`q=0`$ 处同式给出 $`C_\infty`$。充分大的每个固定 $`p`$ 下，$`h_n`$ 和 $`C_n`$ 均随 $`n`$ 严格递减。特别地，对固定 $`n`$，$`v_*=\exp(-h_n/n)\to0`$。

**证明。** 给定 $`y=e^{-h}`$，令 $`\lambda=-\log(1-y)`$，$`c(q)=q\kappa(q)`$。由 (12)
```math
 t=h+c(q)+O(e^{-h}),\qquad I=h-(1-q)\kappa(q)+O(e^{-h}).
```
误差项关于 $`q,y`$ 在 $`0\le q\le1/2,\ y=0`$ 附近光滑，直接写成
$`t-h-c(q)=-\log(\lambda/y)-\log[(e^{q\lambda}-1)/(q\lambda)]`$ 即可看出。又有
```math
 K(w)=\frac{\log[1+q(e^w-1)]}q-w
 =(1-q)\left(\frac{w^2}2+\frac{1-2q}6w^3\right)+O(w^4).
```
置 $`\epsilon=\sqrt\alpha`$，$`z=\epsilon h`$。在 $`z`$ 位于任意正紧区间时，代入 $`J=K(\alpha t)/\alpha`$ 得
```math
 \frac{I+J-h}{1-q}
 =\frac{z^2}2-\kappa(q)+
 \epsilon\left[zc(q)+\frac{1-2q}6z^3\right]+O(\epsilon^2).
```
左边在 $`\epsilon=0`$ 可光滑延拓，只须把 $`e^{-z/\epsilon}`$ 在 $`\epsilon\le0`$ 取 0，并约去 $`K`$ 的二阶零点。零阶方程的正根 $`\sqrt{2\kappa(q)}`$ 一致非退化。隐函数定理给出 (22)，且误差对 $`q`$ 的一阶导数也有同一上界。因 $`\kappa'(q)\ge1/2`$，小 $`\epsilon`$ 时 $`h`$ 对 $`q`$ 严格增加。由 $`C=(e^{qh}-1)/q`$ 对正 $`h,q`$ 都严格增加，结论成立。

### 8.1　固定预算，什么时候换形

固定 $`v=e^{-a}\in(0,1)`$。对充分大的 $`n`$，在 $`p=1`$ 时星胜，随 $`p`$ 增大，恰有一个换形幂次 $`p^\dagger_n(v)`$，由 $`h_n=na`$ 决定。它趋于无穷，由 (22)
```math
 p^\dagger_n(v)=\frac{a^2}2 n^2+
 \left(\frac a3-\frac{a^2}4\right)n+O(1).
 \tag{23}
```
这里也可直接描述概率。若 $`(p-1)/n^2\to d\in(0,\infty)`$，则
```math
 \boxed{\displaystyle
 \frac{P_{n,p}(v)}{v^n}\longrightarrow
 \max\{1,\exp(a^2/(2d)-1)\}.}
 \tag{24}
```
若进一步 $`p-1=a^2n^2/2+bn+o(n)`$，则有更细的一层
```math
 n\left(\frac{P_{n,p}(v)}{v^n}-1\right)
 \longrightarrow
 \max\left\{0,\ -\frac12+\frac{2}{3a}-\frac{2b}{a^2}\right\}.
 \tag{25}
```

为证 (24)，在星的反函数里试 $`y=e^{-na-z}`$，固定 $`z`$。用本节的 $`I,K`$ 展开得
```math
 Z_{n,1}(y,\alpha)-na=z-1+a^2/(2d)+o(1).
```
在右边极限的零点两侧夹逼即得星概率相对于团的比值。证 (25) 时改试 $`y=e^{-na-z/n}`$。此时
```math
 \begin{aligned}
 I&=na-1+(z+1/2)/n+O(n^{-2}),\\
 J&=1+\left(-1-2b/a^2+2/(3a)\right)/n+o(n^{-1}).
 \end{aligned}
```
同样夹逼后取两支较大者，得到 (25)。这也从概率一侧给出了 (23) 中线性修正的符号。

## 9　所有固定幂次下，交点最终从哪一侧靠近极限

**定理四。** 存在唯一的
```math
 1.06064844<p_0<1.06064845
```
使 $`1<p<p_0`$ 时 $`C_n`$ 最终严格递增到 $`C_\infty`$，$`p\ge p_0`$ 时 $`C_n`$ 最终严格递减到 $`C_\infty`$。恰在 $`p=p_0`$ 时 (16) 的一阶系数为零，且
```math
 C_n=C_\infty+E_0 n^{-2}+O(n^{-3}),\qquad 0.028<E_0<0.029.
```
$`p=1`$ 的严格递减已在第 7.1 节单列。这里“最终”允许起始样本量依赖 $`p`$。

### 9.1　消去幂次的隐式方程

以下把 (16) 中 $`1/n`$ 的系数记为 $`B_1(p)`$。以 $`m=m_*`$ 作参数，写
```math
 u=1-m,\quad h=H_0(m),\quad d=\frac m{e^m-1},\quad
 s=u+h,\quad t=-\log m,\quad \beta=p-1.
```
交点方程为 $`e^{\alpha t}=1+\alpha s`$，即 $`\beta\log(1+s/\beta)=t`$。因 $`g_\alpha(m)`$ 对 $`\alpha`$ 的偏导严格为正，$`G'(m_*)<0`$，$`m_*`$ 随 $`\alpha`$ 严格增加且导数为正。其两端极限为 0 和 1，分别用 $`m-1-\log m<H_0(m)`$ 和 $`g_\alpha(m)\to\infty`$ 对固定 $`0<m<1`$ 即见。

把 $`m^{-\alpha}=1+\alpha s`$ 代入 (16)，得
```math
 2(-mG'(m))B_1=\alpha g-f,\qquad
 f=(d-u)h^2+du,\qquad
 g=u(h^2-d)+h(h^2-md)+dh^2 .
 \tag{26}
```
因 $`d>u`$，有 $`f>0`$。记 $`\rho=g/f`$。$`\rho\le0`$ 时 $`B_1<0`$，$`\rho>0`$ 时 $`B_1`$ 与
```math
 Q(m)=\rho\log(1+s/\rho)-t
```
同号，因为 $`z\log(1+s/z)`$ 随 $`z>0`$ 严格增加且导数严格为正。

当 $`m\le1/20`$ 时，$`t>2.99,\ t<h<t+m`$，故 $`s-t>0.95`$。由指数级数 $`e^{1/t}<1+1/t+0.6/t^2`$，再用 $`(e^{\alpha t}-1)/\alpha`$ 严格增加，得 $`\alpha>1/t^2`$。此时 $`g\ge h(h^2-1)`$，而
```math
 f\le1+m(t+m)^2<1.5,\qquad \alpha g>t-1/t>2.6.
```
第一式用 $`m(t+m)^2`$ 在这段递增。因此 $`B_1>0`$。

下面只需三个粗界和两次精细定位。第 9.3 节给出纯整数核验。
```math
 \begin{array}{c|l}
 0.05\le m\le0.83& g>0,\quad 2g(s-t)>fst\\
 0.83\le m\le1& \rho<0.17,\quad \rho'<-5/2 .
 \end{array}
 \tag{27}
```
第一段由 $`\log(1+w)\ge2w/(2+w)`$ 得 $`Q>0`$。第二段的 $`\rho>0`$ 部分有 $`s/\rho>5/2`$。用 $`s'<0`$ 和 $`\log(7/2)>5/4`$ 得
```math
 Q'=\rho'\left[\log(1+s/\rho)-\frac{s}{\rho+s}\right]
      +\frac{\rho s'}{\rho+s}+\frac1m
 < -\frac52\left(\frac54-\frac57\right)+\frac{100}{83}<0.
```
因此 $`Q`$ 至多变号一次。它在 $`0.85826704076`$ 处严格为正，在 $`0.85826704077`$ 处严格为负。以这个唯一零点 $`m_0`$ 定义 $`p_0=1+\rho(m_0)`$。这也给出 $`B_1'(p_0)>0`$，因为在零点 $`Q`$ 与 $`\rho-\beta`$ 之比可光滑延拓为正数，且 $`dm_*/dp<0`$。

### 9.2　恰在一阶修正消失处

为区分两侧在等号处的行为，需要再算一阶。在第 6 节的反函数展开中，三次项来自对数内部。以下都在 $`m=m_0`$ 处求值，记
```math
 R=1+\alpha s,\quad J=1+\alpha u,\quad d_0=d/m,\quad
 V=\frac{R\alpha(3\alpha-1)m^2}{24}
   -\frac{1+\alpha}{3}+\frac{J(1+\alpha)}2-\frac{J^3}6 .
```
这是第 6 节对数内部 $`q^3`$ 的系数。故 $`Z_{n,1}`$ 中 $`q^2`$ 的系数为 $`B_2=V/\alpha-\alpha h A-\alpha^2h^3/6`$。令交点处
$`\lambda=m+yq+zq^2+O(q^3)`$，则
```math
 \begin{aligned}
 y&=\frac{A}{-G'},&
 z&=\frac{G''y^2/2+A'y+B_2}{-G'},\\
 -G'&=R/m-1-d_0,&
 G''&=(1+\alpha)R/m^2-d_0(1+d_0),\\
 A&=[(1+\alpha)u-\alpha h(h-m)]/2,&
 A'&=[(1-\alpha)R-2-2\alpha u-2\alpha h(1-R/m)]/2 .
 \end{aligned}
```
这里 $`A'`$ 必须在第 6 节原式上求导，再代入交点关系。最后将 $`H_0(\lambda)`$ 代入 (3) 便有
```math
 E_0=-d_0z+d_0(1+d_0)y^2/2-hd_0 y+h^3/6>0 .
```
因为第 6 节的隐函数在 $`q=0`$ 附近解析，非零首项也决定了对 $`q`$ 求导后的符号。这样得到定理四。

这还给出另一种转折尺度。设 $`p`$ 从下方趋于 $`p_0`$，只看所有充分大的样本量，即固定一个充分大的 $`N`$，限制 $`n\ge N`$。则在此范围内存在唯一一次由降转升，最低处仍可能有相邻两个整数。任一最低点满足
```math
 (p_0-p)n_{\min}\ \longrightarrow\ \frac{2E_0}{B_1'(p_0)} .
```
确实，关于 $`(q,p)`$ 的解析展开使 $`C(q,p)`$ 在 $`0\le q\le1/N`$ 上对 $`q`$ 严格凸，而导数的零点满足 $`q\sim B_1'(p_0)(p_0-p)/(2E_0)`$。

### 9.3　符号的整数区间证书

区间端点用 $`10^{-20}`$ 为单位，乘除分别向外取整。指数 $`e^m`$ 用 20 次 Taylor 多项式和 $`[1,3]m^{21}/21!`$ 余项。对数 $`\log u`$ 取 $`z=(u-1)/(u+1)`$，将 $`2z\sum_{i\ge0}z^{2i}/(2i+1)`$ 从 $`i=100`$ 起的部分夹在 0 与 $`2z^{201}/[201(1-z^2)]`$ 之间。网格分段使用闭区间，最后在整个零点包围区间上验 $`p_0,E_0`$。

```python
T=10**20
class I:
    def __init__(self,l,r=None): self.l,self.r=l,l if r is None else r
    def __neg__(a): return I(-a.r,-a.l)
    def __add__(a,b):
        b=toI(b)
        return I(a.l+b.l,a.r+b.r)
    __radd__=__add__
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return b+(-a)
    def __mul__(a,b):
        b=toI(b)
        z=(a.l*b.l,a.l*b.r,a.r*b.l,a.r*b.r)
        return I(min(z)//T,-(-max(z)//T))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=toI(b)
        assert b.l>0
        return a*I(T*T//b.r,-(-T*T//b.l))
    def __rtruediv__(a,b): return toI(b)/a

def toI(a): return a if type(a)==I else I(a*T)
def L(u):
    z=(u-1)/(u+1)
    assert 0<=z.l<=z.r<T
    w=z*z
    y=I(0,T)/201/(1-w)
    for i in range(99,-1,-1): y=toI(1)/(2*i+1)+w*y
    return 2*z*y
def data(m):
    E=I(T,3*T)
    for k in range(21,0,-1): E=1+E*m/k
    d=m/(E-1)
    h=L(1+1/(E-1))
    t=L(1/m)
    u=1-m
    s=u+h
    f=(d-u)*h*h+d*u
    g=u*(h*h-d)+h*(h*h-m*d)+d*h*h
    assert f.l>0
    return u,d,h,t,s,f,g

N=1000
for i in range(N//20,N):
    m=I(i*T//N,(i+1)*T//N)
    u,d,h,t,s,f,g=data(m)
    if i*100<83*N:
        assert (2*g*(s-t)-f*s*t).l>0 and g.l>0,(i,'left')
    else:
        p=d*(u-d)/m
        z=-d/m
        fp=(p+1)*h*h+2*(d-u)*h*z+p*u-d
        gp=d-h*h+u*(2*h*z-p)+z*(h*h-m*d)+h*(2*h*z-d-m*p)+p*h*h+2*d*h*z
        assert (2*(gp*f-g*fp)+5*f*f).r<0,(i,'der')
        assert (100*g-17*f).r<0,(i,'rho')

l=85826704076*T//10**11
r=l+T//10**11
for z in (l,r):
    u,d,h,t,s,f,g=data(I(z))
    rho=g/f
    p=rho*L(1+s/rho)-t
    assert p.l>0 if z==l else p.r<0
m=I(l,r)
u,d,h,t,s,f,g=data(m)
a=f/g
assert (10**8*g/f).l>6064844*T and (10**8*g/f).r<6064845*T
d=d/m
R=1+a*s
J=1+a*u
A=((1+a)*u-a*h*(h-m))/2
G=R/m-1-d
Gp=(1+a)*R/(m*m)-d*(1+d)
Ap=((1-a)*R-2-2*a*u-2*a*h*(1-R/m))/2
V=R*a*(3*a-1)*m*m/24-(1+a)/3+J*(1+a)/2-J*J*J/6
B=V/a-a*h*A-a*a*h*h*h/6
y=A/G
z=(Gp*y*y/2+Ap*y+B)/G
E=-d*z+d*(1+d)*y*y/2-h*d*y+h*h*h/6
assert E.l>28*T//1000 and E.r<29*T//1000
print("asymptotic signs OK")
```
