# 固定样本数时，两种二点分布的局部二次稳定性

[两个候选与交点](iid_small.md) · [两项情形](iid_pair.md)

## 1　结论

固定整数 $`n\ge3`$。令 $`Z_1,\ldots,Z_n`$ 独立同分布，公共分布 $`\mu`$ 均值为零、方差为 1。写
```math
 p_C(\mu)=\Pr\left(\sum_{i=1}^n Z_i\ge\sqrt{nC}\right),\qquad
 c=\frac Cn,\qquad X=\sqrt c\,Z_1 .
```
按[交点稿式 (1)](iid_small.md)记
```math
 p_-(C)=(1+c)^{-n},\qquad p_+(C)=1-(1-r)^n,\qquad
 C=\frac{T^2}{1+T-1/n},\quad r=\frac1{n(1+T)}.
```
令 $`\mu_-(C),\mu_+(C)`$ 为相应的两个**标准化**二点分布。具体说，负跳分支在 $`X`$ 坐标取 $`-1,c`$，正跳分支取 $`-c/T,T`$，两者都由均值零确定概率。$`W_2`$ 表示二阶 Wasserstein 距离。

**定理。** 固定分支 $`j\in\{-,+\}`$，设 $`C_0>0`$ 满足 $`p_j(C_0)\ge p_{-j}(C_0)`$，这里 $`-j`$ 表示另一分支。则有 $`\epsilon,\kappa>0`$，使得对所有 $`|C-C_0|<\epsilon`$ 及 $`W_2(\mu,\mu_j(C))<\epsilon`$，
```math
 \boxed{\displaystyle
 p_C(\mu)\le p_j(C)-\kappa W_2(\mu,\mu_j(C))^2.}                        \tag{1}
```
常数可以在固定正紧区间内对满足上述条件的 $`C_0`$ 和分支统一选取。特别地，若 $`C_0`$ 是交点，则无论从哪一侧趋近，两个分支各自的邻域内都与该分支在**当前参数** $`C`$ 的通过率比较。

证明只用两条候选的参数及交点常数，不依赖全局极值的分类。若 $`C\to C_0`$，且 $`\mu`$ 弱收敛到 $`\mu_j(C_0)`$，则因二阶矩恒为 1，自动满足定理的邻域条件。也可用同一个均匀变量作分位耦合，分位数几乎处处收敛，且平方积分收敛，因而在 $`L^2`$ 中收敛。

## 2　两个候选的同一套坐标

记 $`B_w`$ 为参数 $`w`$ 的伯努利变量，取值为 0 和 1。分别作如下仿射变换。

| 分支 | 单项 $`U`$ | $`w`$ | 通过条件 $`\sum_i U_i\ge k`$ 中的 $`k`$ |
|---|---|---|---|
| 负跳 | $`(1+X)/(1+c)`$ | $`1/(1+c)`$ | $`n`$ |
| 正跳 | $`(X+c/T)/(T+c/T)`$ | $`r`$ | $`1`$ |

两个变换都满足
```math
 \mathbb E U=\mathbb E U^2=w,\qquad
 U\sim B_w\quad\Longleftrightarrow\quad \mu=\mu_j(C).
```
通过条件直接来自 $`C=nc`$ 和 $`T-(n-1)c/T=C`$。仿射变换对距离 $`W_2`$ 的倍率在 $`C_0`$ 的小邻域内有正的上下界。下文只须在 $`U`$ 的坐标证明 (1)。

令 $`S`$ 为 $`n-1`$ 份 $`B_w`$ 的和，记
```math
 F_w(u)=\Pr(S\ge k-u),\qquad g=F_w(1)-F_w(0)>0 .
```
引入能同时匹配两个支撑点的二次函数
```math
 \begin{aligned}
 P_w(u)&=F_w(0)+g[\ell u+(1-\ell)u^2],\\
 \ell&=\begin{cases}
 0,&k=n,\\
 2z/(1+z),\quad z=(n-1)w/(1-w),&k=1 .
 \end{cases}
 \end{aligned}                                                       \tag{2}
```
选择 $`\ell`$ 还有一个作用。取 $`b=(2-\ell)w/k`$，则
```math
 \ell(1-w)=(n-k)b,\qquad (2-\ell)w=kb .                               \tag{3}
```
这让两处的一阶偏移正好拼成临界样本的平均偏移。

**支撑外严格不等式。** 在 $`C=C_0`$ 时 $`0\le\ell<1`$，且
```math
            P_w(u)>F_w(u)\qquad(u\ne0,1).                             \tag{4}
```

若 $`k=n`$，则 $`P_w(u)=w^{n-1}u^2`$。在 $`u<1`$ 时 $`F_w(u)=0`$，在 $`1\le u<2`$ 时 $`F_w(u)=w^{n-1}`$。在 $`u\ge2`$ 时由 $`C_0\le C_n`$ 及[交点稿式 (14)](iid_small.md)，
```math
  P_w(u)\ge4w^{n-1}\ge4w^n\ge4(1+C_n/n)^{-n}>1.
```

若 $`k=1`$，则 $`g=(1-w)^{n-1}`$。因 $`C_0\ge C_n`$，有 $`T\ge T_n>1.8785`$，所以
```math
       0<z=\frac{n-1}{n(1+T)-1}<\frac1{1+T}<\frac12 .
```
在 $`0\le u<1`$ 时 $`F_w(u)=F_w(0)`$，在 $`u\ge1`$ 时 $`F_w(u)=1`$。在 $`u<0`$ 时，$`S=1`$ 已不足以通过，故 $`F_w(u)\le F_w(0)-gz`$。另一方面
```math
  \ell u+(1-\ell)u^2\ge-\frac{\ell^2}{4(1-\ell)}
          =-\frac{z^2}{1-z^2}>-z .
```
这就核完了两条分支。上述证明也表明，负跳分支只需 $`4w^{n-1}>1`$，正跳分支只需 $`z^2+z<1`$，不必精确定位交点。

## 3　截出两个小邻域

令 $`C\to C_0`$，让 $`U`$ 的分布 $`\lambda`$ 满足 $`W_2(\lambda,\mathcal L(B_w))\to0`$。下文所有 $`o(1)`$ 都指此极限。固定一个稍后选定的 $`0<\eta<1/(2n)`$，写
```math
 E_i=\{|U-i|\le\eta\}\quad (i=0,1),\qquad E_*=(E_0\cup E_1)^c,
 \qquad
 s_i=\Pr(E_i),\quad s_*=\Pr(E_*).
```
于是 $`s_1=w+o(1)`$、$`s_0=1-w+o(1)`$。定义
```math
 \begin{aligned}
 u_i&=\mathbb E[U-i\mid E_i],\qquad
 D=k u_1+(n-k)u_0,\\
 Q&=\sum_{i=0}^1 \mathbb E[(U-i)^2\mathbf1_{E_i}],\qquad
 V=\mathbb E[(1+U^2)\mathbf1_{E_*}].
 \end{aligned}
```
有 $`Q+V=o(1)`$，因为 $`Q`$ 和 $`V`$ 都不超过常数倍的 $`\mathbb E\operatorname{dist}(U,\{0,1\})^2`$，后者至多为二点耦合的均方代价。特别地 $`u_i=o(1)`$。

令 $`\widetilde F_\lambda(u)`$ 表示给定一项等于 $`u`$ 时其余 $`n-1`$ 项以分布 $`\lambda`$ 独立抽样的通过率。由 (4)，固定 $`\eta`$ 后存在 $`e_\eta>0`$，使得在上述极限中最终有
```math
 P_w(u)-\widetilde F_\lambda(u)\ge e_\eta(1+u^2)
         \qquad\big(\operatorname{dist}(u,\{0,1\})\ge\eta\big).          \tag{5}
```
确实，当 $`|u|\to\infty`$ 时，用二次项系数 $`g(1-\ell)`$ 的正下界和 $`\widetilde F_\lambda\le1`$ 即可。若 $`u`$ 有界，取子列使 $`u\to u_*`$。闭半轴概率的上半连续性给出
$`\limsup\widetilde F_\lambda(u)\le F_{w(C_0)}(u_*)`$。再用 (4) 和 $`P_w`$ 的连续性即得。这一步允许其余项在门槛上有正概率质量。

由于 $`\mathbb E[\ell U+(1-\ell)U^2]=w`$，把它按三个区域分开，再用 (3)，得到
```math
 \begin{aligned}
  w-s_1
   &=\ell s_0u_0+(2-\ell)s_1u_1+(1-\ell)Q
           +\mathbb E[(\ell U+(1-\ell)U^2)\mathbf1_{E_*}]\\
   &=bD+(1-\ell)Q+\mathbb E[(\ell U+(1-\ell)U^2)\mathbf1_{E_*}]
           +o(1)(|w-s_1|+V).
 \end{aligned}                                                       \tag{6}
```
最后一个误差由 $`|s_0-(1-w)|\le |w-s_1|+s_*`$ 和 $`u_i=o(1)`$ 得到。将误差中的 $`|w-s_1|`$ 吸收到左边即得
```math
              |w-s_1|=O(|D|+Q+V).                                    \tag{7}
```

## 4　单独计入临界样本

令 $`\delta`$ 为条件失败概率。这里条件为恰好 $`k`$ 项在 $`E_1`$，另 $`n-k`$ 项在 $`E_0`$。在该条件下，和减去 $`k`$ 的平均值恰是 $`D`$，且最小值至少为 $`-n\eta`$，所以
```math
                         D\ge -n\eta\delta.                           \tag{8}
```
这个条件的概率为
```math
 L=\binom nk s_1^k s_0^{n-k}\longrightarrow
 L_*=\binom nk w(C_0)^k(1-w(C_0))^{n-k}>0 .
```
在没有 $`E_*`$ 项时，若高取值的项数不同于 $`k`$，由于 $`n\eta<1`$，仅凭项数就能判断是否通过。对含有 $`E_*`$ 项的通过事件用一次并集上界。因此令
```math
 G(x_0,x_1)=\sum_{j=k}^n\binom nj x_1^j x_0^{n-j},
```
便有
```math
 p_C(\mu)\le G(s_0,s_1)-L\delta
                    +n\mathbb E[\widetilde F_\lambda(U)\mathbf1_{E_*}].
```
在 $`(1-w,w)`$ 处，$`G`$ 的值是 $`p_j(C)`$，两个偏导数分别为 $`nF_w(0)`$ 和 $`nF_w(1)`$。于是
```math
 p_j(C)-G(s_0,s_1)
   =ng(w-s_1)+nF_w(0)s_*+O((|w-s_1|+V)^2).
```
代入 (6)、(7)，再用 (5)，得到
```math
 \begin{aligned}
 p_j(C)-p_C(\mu)
 \ \ge\ &ngbD+ng(1-\ell)Q+n e_\eta V+L\delta\\
        &-o(1)(|D|+Q+V).
 \end{aligned}                                                       \tag{9}
```
式 (9) 中 $`D`$ 的符号由 (8) 控制。具体地，$`D\ge |D|-2n\eta\delta`$。先将 $`\eta`$ 固定到足够小，使 $`2n\eta\cdot ngb<L_*/4`$ 在 $`C_0`$ 附近成立。此选择只用候选参数。再按此 $`\eta`$ 取 (5) 中的常数，最后让分布充分靠近目标。因为 $`ngb`$、$`ng(1-\ell)`$ 都有正下界，故对某个 $`c_1>0`$，
```math
                   p_j(C)-p_C(\mu)\ge c_1(|D|+Q+V+\delta).
```
将 $`U`$ 在 $`E_1`$ 上改成 1，其他位置改成零，均方代价至多为 $`Q+V`$。把所得伯努利概率 $`s_1`$ 改为 $`w`$ 的最小均方代价是 $`|w-s_1|`$。由三角不等式和 (7)，
```math
 W_2(\lambda,\mathcal L(B_w))^2
   \le 2(Q+V)+2|w-s_1|=O(|D|+Q+V).
```
换回标准化坐标即得 (1)。若定理中的邻域和常数不存在，依次取半径与常数都小于 $`1/j`$ 的反例就与此序列论证矛盾。对每条分支，满足该分支不低于另一分支的 $`C_0`$ 在给定紧区间内成闭集。取有限子覆盖并缩小半径即可得到统一常数。证毕。
